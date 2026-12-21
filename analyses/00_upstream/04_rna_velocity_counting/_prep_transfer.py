#!/usr/bin/env python
"""Transfer spliced, unspliced, Ms, Mu and velocity layers onto the neutrophil object `adata_n` by cell name (tumor; `NAN high MT` dropped)."""
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

warnings.filterwarnings("ignore")

# Inputs: adata_n.h5ad (made by 02_scrna_annotation/20_Make_Neutrophil_Object) and the velocity object.
# Output: neutrophil_velocity/adata_neu_velocity_TU.h5ad and prep_summary.json.
DATA_DIR = os.environ["INNWOP_DATA_DIR"]
DATA = Path(DATA_DIR) / "INNWOP"
REPO = Path(DATA_DIR)
# The velocity object is read from INNWOP/, where paga_velocity_by_condition_allTissue writes it.
VELO = DATA / "adata_neutrophils_velocity_all_samples.h5ad"
OUT  = REPO / "neutrophil_velocity"
OUT.mkdir(parents=True, exist_ok=True)

TISSUE, DROP = "TU", "NAN high MT"
STATES = ["Neutrophil Progenitors", "NAN Classical", "NAN Mature", "NAN Interferon",
          "TAN Interferon", "TAN 1", "TAN Angiogenic"]

print("1. main object (source of truth for obs, obsm, colors)")
n = sc.read_h5ad(DATA / "adata_n.h5ad", backed="r")
keep = ((n.obs.tissue_type.astype(str) == TISSUE)
        & (n.obs.cell_type_fine.astype(str) != DROP)).values
names_main = pd.Index(n.obs_names[keep])
print(f"    adata_n {TISSUE}, {DROP!r} dropped : {len(names_main):,} cells")
PAL = dict(zip(list(n.obs.cell_type_fine.cat.categories), list(n.uns["cell_type_fine_colors"])))
obs_main = n.obs.loc[names_main].copy()
obsm_main = {k: np.asarray(n.obsm[k])[keep] for k in n.obsm}   # np.asarray: a backed ArrayView turns into NaN in pandas
n.file.close()

print("2. velocity object (layers only)")
v = sc.read_h5ad(VELO, backed="r")
assert v.uns["velocity_params"]["mode"] == "stochastic"
shared = names_main.intersection(pd.Index(v.obs_names))
print(f"    {v.n_obs:,} cells x {v.n_vars:,} genes | mode=stochastic")
print(f"    shared with the main frame : {len(shared):,} "
      f"({100*len(shared)/len(names_main):.1f} % of it)")
lost = len(names_main) - len(shared)
print(f"    ! {lost:,} main-frame cells have NO velocity and are dropped "
      f"({100*lost/len(names_main):.1f} %)")

sub = v[shared].to_memory()
v.file.close()

print("3. rebuild on the main annotation")
sub = sub[shared].copy()
sub.obs = obs_main.loc[shared].copy()
for k, arr in obsm_main.items():
    sub.obsm[k] = pd.DataFrame(arr, index=names_main).loc[shared].to_numpy()
sub.obs["state"] = pd.Categorical(sub.obs.cell_type_fine.astype(str),
                                  categories=STATES, ordered=True)
sub.obs["grp"] = pd.Categorical(
    np.where(sub.obs.treatment_status == "naive", "not treated",
             sub.obs.response_coarse.astype(str)),
    categories=["not treated", "nonMPR", "MPR"], ordered=True)
sub.obs["pat"] = sub.obs.batch.astype(str)

# colors of the seven analyzed states, in order
sub.uns["cell_type_fine_colors"] = [PAL[s] for s in STATES]
sub.uns["state_colors"] = [PAL[s] for s in STATES]
for k in ("velocity_graph", "velocity_graph_neg", "neighbors", "paga"):
    sub.uns.pop(k, None)
for k in list(sub.obsp.keys()):
    del sub.obsp[k]
for L in list(sub.layers.keys()):
    if L not in ("spliced", "unspliced", "Ms", "Mu", "velocity"):
        del sub.layers[L]

assert DROP not in set(sub.obs.state.astype(str))
assert set(sub.obs.state.astype(str)) <= set(STATES)
print(f"    final: {sub.n_obs:,} cells x {sub.n_vars:,} genes")
print("    layers:", sorted(sub.layers.keys()))
print("    states:")
for s in STATES:
    print(f"      {s:<24} {int((sub.obs.state.astype(str)==s).sum()):>6,}  {PAL[s]}")
print("    groups:", sub.obs.grp.value_counts()[["not treated","nonMPR","MPR"]].to_dict())
print("    patients:", sub.obs.pat.nunique())

dst = OUT / "adata_neu_velocity_TU.h5ad"
sub.write_h5ad(dst, compression="gzip")
print(f"\nwrote {dst}  ({dst.stat().st_size/1e9:.2f} GB)")
json.dump(dict(n_cells=int(sub.n_obs), n_genes=int(sub.n_vars),
               n_dropped_no_velocity=int(lost),
               groups={k:int(x) for k,x in sub.obs.grp.value_counts().items()},
               states={s:int((sub.obs.state.astype(str)==s).sum()) for s in STATES},
               n_patients=int(sub.obs.pat.nunique()), palette=PAL),
          open(OUT / "prep_summary.json","w"), indent=2)
