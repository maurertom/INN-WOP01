"""Leiden clustering of the NicheCompass latent graph on the GPU (rapids-singlecell), at resolutions 0.1 and 0.2."""
import time
import os
import scanpy as sc
import rapids_singlecell as rsc

DATA_DIR = os.environ["INNWOP_DATA_DIR"]

RUN = "<run folder>"                        # the time-stamped folder written by run_nichecompass.py
ADATA_PATH = DATA_DIR + "/INNWOP_Xenium/results/nichecompass_production/" + RUN + "/model/adata.h5ad"
OUT_PATH   = os.path.join(os.path.dirname(ADATA_PATH), "adata_leiden.h5ad")

RESOLUTIONS      = [0.1, 0.2]
NEIGHBORS_KEY    = "nichecompass_latent"

print(f"Loading: {ADATA_PATH}")
t0 = time.time()
adata = sc.read_h5ad(ADATA_PATH)
print(f"Loaded {adata.n_obs:,} cells in {time.time()-t0:.1f}s")
print(f"Obs columns: {list(adata.obs.columns)}")
print(f"Obsp keys:   {list(adata.obsp.keys())}")
print(f"Uns keys:    {list(adata.uns.keys())}")

timings = {}
for res in RESOLUTIONS:
    key = f"nichecompass_leiden_{res}"
    print(f"Running Leiden  resolution={res}  ->  key='{key}'")
    t_start = time.time()

    rsc.tl.leiden(
        adata,
        resolution=res,
        neighbors_key=NEIGHBORS_KEY,
        key_added=key,
    )

    elapsed = time.time() - t_start
    timings[res] = elapsed
    n_clusters = adata.obs[key].nunique()
    print(f"  {n_clusters} clusters found  ({elapsed:.1f}s)")

print("Timing summary:")
for res, t in timings.items():
    print(f"  resolution {res}:  {t:.1f}s  ({t/60:.2f} min)")

print(f"\nSaving to: {OUT_PATH}")
t_save = time.time()
adata.write_h5ad(OUT_PATH)
print(f"Saved in {time.time()-t_save:.1f}s")
print(f"\nTotal runtime: {(time.time()-t0)/60:.1f} min")
