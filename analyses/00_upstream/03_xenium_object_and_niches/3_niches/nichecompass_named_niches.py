"""NicheCompass niches named, their gene programs, mean program activity per niche, niche-to-niche communication."""
import gc
import os

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.sparse import diags
from scipy.special import erfc
from nichecompass.models import NicheCompass
from nichecompass.utils import aggregate_obsp_matrix_per_cell_type

DATA_DIR = os.environ["INNWOP_DATA_DIR"]
RUN = "<run folder>"                        # the time-stamped folder written by run_nichecompass.py
OUT_DIR = "."

MODEL_DIR = DATA_DIR + "/INNWOP_Xenium/results/nichecompass_production/" + RUN + "/model"
NICHE_KEY = "nichecompass_leiden_0.5"
NICHE_NAMED_KEY = "niche_named"
LOG_BF_THRESH = 2.3
N_NEIGHBORS_COMM = 6

model = NicheCompass.load(dir_path=MODEL_DIR, adata=None, adata_file_name="adata_leiden.h5ad",
                          gp_names_key="nichecompass_gp_names")
adata = model.adata
adata.obs[NICHE_KEY] = adata.obs[NICHE_KEY].astype("category")

# latent means and SDs of the active programs, computed once
active_gps = list(model.get_active_gps())
MU, STD = model.get_latent_representation(
    adata=adata, counts_key=model.counts_key_, adj_key=model.adj_key_,
    cat_covariates_keys=model.cat_covariates_keys_, only_active_gps=True, return_mu_std=True,
    node_batch_size=128, dtype=np.float32)


def diff_gp_test_cached(cat_key, selected_cats=None, comparison_cats="rest",
                        n_sample=10000, thresh=LOG_BF_THRESH, seed=0):
    """Differential gene-program tests (log Bayes factor) on the latent means and SDs computed once."""
    np.random.seed(seed)
    cat_values = adata.obs[cat_key].astype(object)
    cat_values = cat_values.where(adata.obs[cat_key].notna(), "NaN").reset_index(drop=True)
    cats = cat_values.unique()
    if selected_cats is None:
        selected_cats = list(cats)
    elif isinstance(selected_cats, str):
        selected_cats = [selected_cats]
    if comparison_cats != "rest" and isinstance(comparison_cats, str):
        comparison_cats = [comparison_cats]
    missing = [c for c in selected_cats if (cat_values == c).sum() == 0]
    if missing:
        raise ValueError(f"category/categories {missing} not found in "
                         f"adata.obs['{cat_key}']. Available: {sorted(map(str, cats))}")
    rows = []
    for cat in selected_cats:
        if comparison_cats != "rest" and cat in comparison_cats:
            continue
        cat_mask = (cat_values == cat).values
        comp_mask = ~cat_mask if comparison_cats == "rest" else \
                    cat_values.isin(comparison_cats).values
        c_all, r_all = np.flatnonzero(cat_mask), np.flatnonzero(comp_mask)
        ci = c_all[np.random.choice(c_all.size, n_sample)]
        ri = r_all[np.random.choice(r_all.size, n_sample)]
        mu_c, std_c = MU[ci], STD[ci]
        mu_r, std_r = MU[ri], STD[ri]
        p_h0 = np.mean(0.5 * erfc(-(mu_c - mu_r) /
                       np.sqrt(2 * (std_c**2 + std_r**2))), axis=0)
        p_h1 = 1.0 - p_h0
        lbf = np.log(p_h0 + 1e-12) - np.log(p_h1 + 1e-12)
        zeros = (np.abs(mu_c).sum(0) == 0) | (np.abs(mu_r).sum(0) == 0)
        p_h0[zeros] = 0; p_h1[zeros] = 0; lbf[zeros] = 0
        rows += [{"category": cat, "gene_program": gp,
                  "p_h0": float(a), "p_h1": float(b), "log_bayes_factor": float(c)}
                 for gp, a, b, c in zip(active_gps, p_h0, p_h1, lbf)]
    res = pd.DataFrame(rows)
    res["abs"] = res["log_bayes_factor"].abs()
    res = (res[res["abs"] > thresh].sort_values("abs", ascending=False)
           .reset_index(drop=True).drop(columns="abs"))
    return res


# Leiden clusters named from their cell-type make-up; the near-pure epithelial clusters are one niche
niche_names = {
    "0": "Stromal niche", "1": "Lymphoid/TLS niche", "2": "Normal alveolar niche", "3": "Plasma cell niche",
    "5": "Myeloid niche", "6": "Vascular niche", "4": "Tumour-stroma niche", "7": "Tumour-neutrophil niche",
    "9": "Tumour-myeloid niche", "10": "Neutrophil niche", "14": "Airway/ciliated niche",
    **{str(k): "Tumour" for k in (8, 11, 12, 13, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24)},
}
NICHE_ORDER = ["Lymphoid/TLS niche", "Plasma cell niche", "Myeloid niche", "Neutrophil niche", "Stromal niche",
               "Vascular niche", "Normal alveolar niche", "Airway/ciliated niche", "Tumour-stroma niche",
               "Tumour-neutrophil niche", "Tumour-myeloid niche", "Tumour"]
adata.obs[NICHE_NAMED_KEY] = adata.obs[NICHE_KEY].astype(str).map(niche_names)
present = [n for n in NICHE_ORDER if n in set(adata.obs[NICHE_NAMED_KEY])]
adata.obs[NICHE_NAMED_KEY] = pd.Categorical(adata.obs[NICHE_NAMED_KEY], categories=present, ordered=True)

# each named niche against all other cells
res_named = diff_gp_test_cached(cat_key=NICHE_NAMED_KEY, comparison_cats="rest")
res_named["niche"] = res_named["category"]
res_named.to_csv(os.path.join(OUT_DIR, "enriched_gps_per_named_niche.csv"), index=False)

# mean activity per niche of the enriched programs, scaled 0-1 per program, ordered by the niche of the peak
enr = res_named["gene_program"].unique().tolist()
idx = [active_gps.index(g) for g in enr]
M = pd.DataFrame(MU[:, idx], columns=enr, index=adata.obs.index).groupby(
    adata.obs[NICHE_NAMED_KEY], observed=True).mean().reindex(present)
Msc = (M - M.min()) / (M.max() - M.min() + 1e-9)
peak = Msc.idxmax(axis=0)
gp_order = sorted(enr, key=lambda g: (present.index(peak[g]), -Msc[g].max()))


# niche-to-niche communication on the edges of the 6-nearest-neighbor graph only: diag(source) @ A @ diag(target)
def compute_communication_gp_network_lowmem(gp_list, model, group_key,
                                            n_neighbors=6, filter_key=None, filter_cat=None):
    a = model.adata
    recompute = not ("spatial_cci" in a.uns
                     and a.uns["spatial_cci"]["params"]["n_neighbors"] == n_neighbors
                     and "spatial_cci_connectivities" in a.obsp)
    if recompute:
        sc.pp.neighbors(a, n_neighbors=n_neighbors, use_rep="spatial", key_added="spatial_cci")

    gp_summary_df = model.get_gp_summary()
    dfs = []
    for gp in gp_list:
        gp_idx = a.uns[model.gp_names_key_].tolist().index(gp)
        active_gp_idx = a.uns[model.active_gp_names_key_].tolist().index(gp)
        gp_scores = a.obsm[model.latent_key_][:, active_gp_idx]
        src_cats = a.varm[model.gp_sources_categories_mask_key_][:, gp_idx]
        tgt_cats = a.varm[model.gp_targets_categories_mask_key_][:, gp_idx]
        src_enc = a.uns[model.sources_categories_label_encoder_key_]
        tgt_enc = a.uns[model.targets_categories_label_encoder_key_]
        src_gene_idx = np.concatenate([np.where(src_cats == l)[0] for l in src_enc.values()]) \
            if len(src_enc) else np.array([], dtype=int)
        tgt_gene_idx = np.concatenate([np.where(tgt_cats == l)[0] for l in tgt_enc.values()]) \
            if len(tgt_enc) else np.array([], dtype=int)
        if len(src_gene_idx) == 0 or len(tgt_gene_idx) == 0:
            print(f"  {gp}: no source or target genes, skipping"); continue

        row = gp_summary_df[gp_summary_df["gp_name"] == gp].iloc[0]
        src_genes, src_w = list(row["gp_source_genes"]), row["gp_source_genes_weights"]
        tgt_genes, tgt_w = list(row["gp_target_genes"]), row["gp_target_genes_weights"]

        def potential(gene_idx, genes, weights):
            out = np.zeros((a.n_obs, len(gene_idx)), dtype="float32")
            for k, gi in enumerate(gene_idx):
                g = a.var_names[gi]
                x = np.asarray(a[:, g].X.todense()).ravel().astype("float32")
                m = x.max()
                out[:, k] = (x / m if m > 0 else x) * weights[genes.index(g)] * gp_scores
            return out

        s = potential(src_gene_idx, src_genes, src_w).mean(1).astype("float32")
        t = potential(tgt_gene_idx, tgt_genes, tgt_w).mean(1).astype("float32")
        s[s < 0] = 0.; t[t < 0] = 0.
        a.obs[f"{gp}_source_score"] = s
        a.obs[f"{gp}_target_score"] = t

        A = (a.obsp["spatial_cci_connectivities"] > 0).astype("float32").tocsr()
        a.obsp[f"{gp}_connectivities"] = (diags(s) @ A @ diags(t)).tocsr()
        del A

        piv = aggregate_obsp_matrix_per_cell_type(
            adata=a, obsp_key=f"{gp}_connectivities",
            cell_type_key=group_key, group_key=filter_key, agg_rows=True)
        if filter_key is not None:
            piv = piv.loc[filter_cat, :]
        df = piv.melt(var_name="source", value_name="gp_score", ignore_index=False).reset_index()
        df.columns = ["source", "target", "strength"]
        df = df.sort_values("strength", ascending=False)
        mn, mx = df["strength"].min(), df["strength"].max()
        df["strength_unscaled"] = df["strength"]
        df["strength"] = np.round((df["strength"] - mn) / (mx - mn + 1e-12), 2)
        df = df[df["strength"] > 0]
        df["edge_type"] = gp
        dfs.append(df)
        del a.obsp[f"{gp}_connectivities"]
        for c in (f"{gp}_source_score", f"{gp}_target_score"):
            if c in a.obs: del a.obs[c]
        gc.collect()
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()


combined = [g for g in enr if g.endswith("_combined_GP")]
all_nets = []
for gp in combined:
    ndf = compute_communication_gp_network_lowmem(
        gp_list=[gp], model=model, group_key=NICHE_NAMED_KEY, n_neighbors=N_NEIGHBORS_COMM)
    if not ndf.empty:
        all_nets.append(ndf)
pd.concat(all_nets, ignore_index=True).to_csv(os.path.join(OUT_DIR, "gp_networks_all_combined.csv"), index=False)
