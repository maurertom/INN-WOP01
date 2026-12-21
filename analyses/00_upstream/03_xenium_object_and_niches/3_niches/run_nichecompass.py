#!/usr/bin/env python
"""NicheCompass on all Xenium cells (about 2.4 million) on a GPU node; `--test` runs two samples for two epochs."""

# no OmniPath network calls; must be set before nichecompass is imported
import os
os.environ["OMNIPATH_AUTOLOAD"] = "false"

import argparse
import warnings
from datetime import datetime
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.preprocessing import MinMaxScaler
from nichecompass.models import NicheCompass
from nichecompass.utils import (
    extract_gp_dict_from_nichenet_lrt_interactions,
    extract_gp_dict_from_omnipath_lr_interactions,
    filter_and_combine_gp_dict_gps_v2,
    add_gps_from_gp_dict_to_adata
)

DATA_DIR = os.environ["INNWOP_DATA_DIR"]

warnings.filterwarnings("ignore")

parser = argparse.ArgumentParser()
parser.add_argument("--test", action="store_true", help="Run 2-sample, 2-epoch validation.")
args = parser.parse_args()

def log(msg):
    """Print with a time stamp and flush, so the Slurm log is live."""
    print(f"[{datetime.now().strftime('%H:%M:%S')}] {msg}", flush=True)

ADATA_PATH = DATA_DIR + "/INNWOP_Xenium/results/adata_cellcharter_all.h5ad"
GP_DIR     = DATA_DIR + "/INNWOP_Xenium/nichecompass_aux/gene_programs"
BASE_ROOT  = DATA_DIR + "/INNWOP_Xenium/results"

SAMPLE_KEY         = "sample_id"
CELL_TYPE_KEY      = "cell_type"
LATENT_CLUSTER_KEY = "nichecompass_leiden_0.5"

if args.test:
    log("Running in test mode (2 samples, 2 epochs)")
    OUT_ROOT = os.path.join(BASE_ROOT, "nichecompass_validation")
    N_EPOCHS = 2
    N_EPOCHS_ALL = 1
    N_EPOCHS_NO_EDGE = 0
    BATCH_SIZE = 256
    LR = 1e-3
    LAMBDA_EDGE = 500000.
else:
    log("Running in production mode (all data, 50 epochs)")
    OUT_ROOT = os.path.join(BASE_ROOT, "nichecompass_production")
    N_EPOCHS = 50
    N_EPOCHS_ALL = 10
    N_EPOCHS_NO_EDGE = 5       # 5 epochs of warm-up before edge reconstruction
    BATCH_SIZE = 4096
    LR = 1e-4                  # 10x lower than in test mode
    LAMBDA_EDGE = 50000.       # 10x lower, scaled for 2.4 million cells

ts = datetime.now().strftime("%Y%m%d_%H%M%S")
MODEL_DIR = os.path.join(OUT_ROOT, ts, "model")
FIG_DIR   = os.path.join(OUT_ROOT, ts, "figures")
os.makedirs(MODEL_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
sc.settings.figdir = FIG_DIR

log("Loading AnnData...")
adata = sc.read_h5ad(ADATA_PATH)

if args.test:
    log("Subsetting to 2 samples for validation...")
    target_samples = adata.obs[SAMPLE_KEY].unique().tolist()[:2]
    adata = adata[adata.obs[SAMPLE_KEY].isin(target_samples)].copy()
    import gc; gc.collect()

if 'counts' not in adata.layers:
    adata.layers['counts'] = adata.X.copy()

adata.var_names = [g.upper() for g in adata.var_names]
adata.var_names_make_unique()

log("Validating pre-computed spatial graph...")
adj_matrix = adata.obsp['spatial_connectivities']
adj_matrix = adj_matrix.maximum(adj_matrix.T).astype(np.float32)
adata.obsp['spatial_connectivities'] = adj_matrix

log(f"Data ready: {adata.shape[0]:,} cells, {adata.shape[1]:,} genes.")

# gene programs from NicheNet and OmniPath
log("Building Gene Programs...")
NICHENET_LR = os.path.join(GP_DIR, "nichenet_lr_network_v2_human.csv")
NICHENET_LT = os.path.join(GP_DIR, "nichenet_ligand_target_matrix_v2_human.csv")
OMNIPATH_LR = os.path.join(GP_DIR, "omnipath_lr_network.csv")

if os.path.exists(OMNIPATH_LR):
    df_op = pd.read_csv(OMNIPATH_LR)
    df_op = df_op.dropna(subset=["genesymbol_intercell_source", "genesymbol_intercell_target"])
    df_op.to_csv(OMNIPATH_LR, index=False)

nn_dict = extract_gp_dict_from_nichenet_lrt_interactions(
    species="human", version="v2", load_from_disk=True,
    lr_network_file_path=NICHENET_LR,
    ligand_target_matrix_file_path=NICHENET_LT
)
op_dict = extract_gp_dict_from_omnipath_lr_interactions(
    species="human", load_from_disk=True,
    lr_network_file_path=OMNIPATH_LR
)
combined_gp = filter_and_combine_gp_dict_gps_v2([nn_dict, op_dict], verbose=False)

add_gps_from_gp_dict_to_adata(
    gp_dict=combined_gp, adata=adata, genes_uppercase=True,
    gp_targets_mask_key="nichecompass_gp_targets",
    gp_sources_mask_key="nichecompass_gp_sources",
    gp_names_key="nichecompass_gp_names"
)

n_samples = adata.obs[SAMPLE_KEY].nunique()
log(f"Detected {n_samples} unique samples for batch correction.")
log(f"Training params: lr={LR}, lambda_edge_recon={LAMBDA_EDGE}, "
    f"edge_batch_size={BATCH_SIZE}, n_epochs_no_edge_recon={N_EPOCHS_NO_EDGE}")

log("Initializing Model...")
model = NicheCompass(
    adata,
    counts_key='counts',
    adj_key='spatial_connectivities',
    cat_covariates_keys=[SAMPLE_KEY],
    cat_covariates_no_edges=[True],
    cat_covariates_embeds_nums=[n_samples],
    cat_covariates_embeds_injection=["gene_expr_decoder"],
    gp_names_key="nichecompass_gp_names",
    active_gp_names_key="nichecompass_active_gp_names",
    gp_targets_mask_key="nichecompass_gp_targets",
    gp_sources_mask_key="nichecompass_gp_sources",
    conv_layer_encoder="gcnconv",
    encoder_use_bn=True,
    active_gp_thresh_ratio=0.01,
    seed=0
)

log("Training Model...")
model.train(
    n_epochs=N_EPOCHS,
    n_epochs_all_gps=N_EPOCHS_ALL,
    n_epochs_no_edge_recon=N_EPOCHS_NO_EDGE,
    lr=LR,
    lambda_edge_recon=LAMBDA_EDGE,
    lambda_gene_expr_recon=300.,
    lambda_l1_masked=0.,
    lambda_l1_addon=30.,
    edge_batch_size=BATCH_SIZE,
    n_sampled_neighbors=4,
    latent_dtype=np.float64,
    use_cuda_if_available=True,
    verbose=True,
)

log("Computing latent neighbors, UMAP, and Niches...")
sc.pp.neighbors(model.adata, use_rep="nichecompass_latent", key_added="nichecompass_latent")
sc.tl.umap(model.adata, neighbors_key="nichecompass_latent")
sc.tl.leiden(model.adata, resolution=0.5, neighbors_key="nichecompass_latent", key_added=LATENT_CLUSTER_KEY)

log("Generating Visualizations...")
sc.pl.umap(
    model.adata, color=[LATENT_CLUSTER_KEY, SAMPLE_KEY],
    title=["NicheCompass Niches", "Sample Integration"],
    save="_niches_and_samples.pdf", show=False
)

df_counts = model.adata.obs.groupby([LATENT_CLUSTER_KEY, SAMPLE_KEY]).size().unstack()
df_counts.plot(kind="bar", stacked=True, figsize=(12, 8), cmap="tab20")
plt.title("Sample Composition of Niches")
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "niche_composition_samples.pdf"))
plt.close()

log("Running Differential GP Tests...")
enriched_gps = model.run_differential_gp_tests(
    cat_key=LATENT_CLUSTER_KEY,
    selected_cats=None,
    comparison_cats="rest",
    log_bayes_factor_thresh=2.3
)

if len(enriched_gps) > 0:
    df_gp = model.adata.obs[[LATENT_CLUSTER_KEY] + enriched_gps].groupby(LATENT_CLUSTER_KEY).mean()
    normalized_df = pd.DataFrame(
        MinMaxScaler().fit_transform(df_gp),
        columns=df_gp.columns, index=df_gp.index
    )
    plt.figure(figsize=(16, 8))
    sns.heatmap(normalized_df, cmap='viridis', annot=False, linewidths=0)
    plt.xticks(rotation=45, ha="right", fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "enriched_gps_heatmap.pdf"))
    plt.close()

    model.get_gp_summary()[
        model.get_gp_summary()["gp_name"].isin(enriched_gps)
    ].to_csv(os.path.join(FIG_DIR, "enriched_gps_summary.csv"), index=False)

log(f"Saving Model and AnnData to {MODEL_DIR}...")
model.save(dir_path=MODEL_DIR, overwrite=True, save_adata=True, adata_file_name="adata.h5ad")

log("ALL TASKS COMPLETE. Model successfully exported.")