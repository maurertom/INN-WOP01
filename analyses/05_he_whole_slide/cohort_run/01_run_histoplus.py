#!/usr/bin/env python
"""Run HistoPLUS on one H&E slide with the settings of `hp_lib.py`: `python 01_run_histoplus.py --slide ID --whole-slide`."""
import argparse, json, sys, time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hp_lib as hp
hp.guard_environment()                     # before numpy and torch are imported

import numpy as np                          # noqa: E402
import pandas as pd                         # noqa: E402
import torch                                # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--slide", required=True)
    ap.add_argument("--model", default=hp.MODEL)
    ap.add_argument("--fraction", type=float, default=0.05,
                    help="fraction of tiles, as contiguous blocks (default 0.05)")
    ap.add_argument("--whole-slide", action="store_true", help="override --fraction")
    ap.add_argument("--calibrate", type=int, default=0,
                    help="time N tiles, extrapolate, and exit without a full run")
    ap.add_argument("--block", type=int, default=8)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--device", default=None)
    ap.add_argument("--batch-size", type=int, default=8)
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--postproc-workers", type=int, default=None)
    ap.add_argument("--tile-px", type=int, default=None,
                    help="override the fixed TILE_PX (deviates from cohort config)")
    ap.add_argument("--no-save", action="store_true",
                    help="skip writing the zarr store (results then exist only "
                         "for this process)")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()

    import lazyslide as zs
    from wsidata import open_wsi
    from shapely.ops import unary_union

    slide = hp.find_slide(a.slide)
    sid = slide.stem
    dev = hp.resolve_device(a.device)
    ncpu = hp.n_cpu()
    workers = a.workers if a.workers is not None else max(1, min(8, ncpu - 2))
    ppw = a.postproc_workers if a.postproc_workers is not None else max(1, min(8, ncpu - 2))
    tile_px = a.tile_px or hp.TILE_PX
    hp.validate_tile_px(a.model, tile_px)
    if tile_px != hp.TILE_PX:
        print(f"  [!] tile_px={tile_px} OVERRIDES the fixed {hp.TILE_PX}. "
              f"This is NOT the cohort config.")
    tag = "wsi" if a.whole_slide else f"f{a.fraction:g}"
    out_json = hp.RESULTS / f"{sid}__{a.model}__{tag}.json"
    out_csv = hp.RESULTS / f"{sid}__{a.model}__{tag}_celltypes.csv"

    print(f"=== {sid} | model={a.model} | device={dev} | "
          f"batch={a.batch_size} workers={workers} postproc={ppw} ===", flush=True)

    if out_json.exists() and not a.force and not a.calibrate:
        print(f"SKIP: {out_json.name} already exists (use --force to redo)")
        return 0

    ok, msg = hp.check_model_access(a.model)
    if not ok:
        print(f"BLOCKED: {msg}")
        return 3
    print(f"  model OK: {msg}")

    wsi = open_wsi(str(slide), store=str(hp.zarr_store_for(slide)))
    slide_mpp = float(np.mean(wsi.properties.mpp))
    mpp_run = max(hp.MPP_TARGET, slide_mpp)
    if "tissues" not in wsi.shapes:
        with hp.Timer("find_tissues"):
            zs.pp.find_tissues(wsi)
    tissues = wsi["tissues"]
    tissue_mm2 = float(tissues.geometry.area.sum()) * slide_mpp ** 2 / 1e6
    print(f"  native mpp {slide_mpp:.5f} -> run {mpp_run:.5f} | "
          f"{len(tissues)} tissues | {tissue_mm2:.1f} mm2")

    TILE_KEY = "tiles_wsi_40x"
    if TILE_KEY in wsi.shapes:
        del wsi.shapes[TILE_KEY]
    with hp.Timer("tile_tissues"):
        zs.pp.tile_tissues(wsi, tile_px=tile_px, mpp=mpp_run, overlap=hp.OVERLAP,
                           background_fraction=hp.BG_FRACTION, key_added=TILE_KEY)
    n_tiles = len(wsi[TILE_KEY])
    print(f"  tiles: {n_tiles:,}")

    seg_kw = hp.seg_kwargs(a.model,
                  model=a.model, magnification=hp.MAGNIFICATION,
                  batch_size=a.batch_size, num_workers=workers, device=dev,
                  size_filter=hp.SIZE_FILTER, postprocess_workers=ppw, pbar=True)

    if a.calibrate:
        n = min(a.calibrate, n_tiles)
        sub = wsi[TILE_KEY].iloc[:n].copy()
        sub.attrs = dict(wsi[TILE_KEY].attrs)
        wsi.shapes["tiles_calib"] = sub
        hp.copy_tile_spec(wsi, TILE_KEY, "tiles_calib")
        t0 = time.time()
        zs.seg.cell_types(wsi, tile_key="tiles_calib", key_added="ct_calib", **seg_kw)
        dt = time.time() - t0
        per = dt / n
        ncell = len(wsi["ct_calib"])
        print(f"\nCALIBRATION: {n} tiles in {dt:.0f}s -> {per*1000:.0f} ms/tile")
        print("  [!] this OVERESTIMATES: a short calibration is dominated by model")
        print("      compile/warm-up; a run of a few hundred tiles is several times")
        print("      faster per tile. Treat the ETAs below as an upper bound.")
        print(f"  cells in subset      : {ncell:,}")
        print(f"  ETA whole slide      : {per*n_tiles/3600:.2f} h ({n_tiles:,} tiles)")
        for f in (0.01, 0.05, 0.10, 0.25):
            print(f"  ETA fraction {f:<5}   : {per*n_tiles*f/3600:.2f} h")
        (hp.RESULTS / f"{sid}__{a.model}__calibration.json").write_text(json.dumps(
            dict(slide=sid, model=a.model, device=dev, n_calib=n, seconds=dt,
                 ms_per_tile=per*1000, n_tiles=n_tiles, cells_in_calib=ncell,
                 eta_whole_slide_h=per*n_tiles/3600), indent=2))
        return 0

    if a.whole_slide:
        run_key, frac = TILE_KEY, 1.0
        sub = wsi[TILE_KEY]
    else:
        sub, frac = hp.block_subset(wsi, TILE_KEY, a.fraction, a.block, a.seed)
        run_key = "tiles_run"
        wsi.shapes[run_key] = sub
        hp.copy_tile_spec(wsi, TILE_KEY, run_key)
    print(f"  running on {len(sub):,}/{n_tiles:,} tiles ({100*frac:.1f}%)")

    # denominator of every density
    sampled_mm2 = float(unary_union(sub.geometry.values).area) * slide_mpp ** 2 / 1e6
    print(f"  sampled area: {sampled_mm2:.2f} mm2")

    # one zarr key per model
    CT_KEY = "cell_types" if a.model == "histoplus" else f"cells_{a.model}"
    _peers = [k for k in wsi.shapes if k.startswith(("cell_types", "cells_")) and k != CT_KEY]
    if _peers:
        print(f"  [store] keeping existing peer layer(s): {_peers}")
    t0 = time.time()
    zs.seg.cell_types(wsi, tile_key=run_key, key_added=CT_KEY, **seg_kw)
    runtime = time.time() - t0
    cells = wsi[CT_KEY]
    print(f"\nDONE: {len(cells):,} cells in {runtime/60:.1f} min "
          f"({runtime/max(len(sub),1)*1000:.0f} ms/tile)")

    if not a.no_save:
        with hp.Timer("write zarr"):
            wsi.write(str(hp.zarr_store_for(slide)), overwrite=True)

    if "class" in cells.columns:
        counts = cells["class"].value_counts()
    else:
        print(f"  [model] '{a.model}' produced no class column -- segmentation only; "
              f"reporting a single unclassified bucket")
        counts = pd.Series({"(unclassified)": len(cells)})
    df = counts.rename_axis("cell_type").reset_index(name="n")
    df["fraction"] = df["n"] / df["n"].sum()
    df["per_mm2"] = df["n"] / sampled_mm2 if sampled_mm2 else np.nan
    df.insert(0, "slide_id", sid)
    df.insert(1, "model", a.model)
    hp.RESULTS.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_csv, index=False)

    summary = dict(slide_id=sid, slide_path=str(slide), model=a.model,
                   device=dev, magnification=hp.MAGNIFICATION, tile_px=tile_px,
                   mpp_native=slide_mpp, mpp_run=mpp_run, overlap=hp.OVERLAP,
                   background_fraction=hp.BG_FRACTION, size_filter=hp.SIZE_FILTER,
                   n_tiles_total=n_tiles, n_tiles_run=len(sub),
                   tile_fraction=frac, tissue_mm2=round(tissue_mm2, 3),
                   sampled_mm2=round(sampled_mm2, 3), n_cells=int(len(cells)),
                   cells_per_mm2=round(len(cells)/sampled_mm2, 2) if sampled_mm2 else None,
                   runtime_s=round(runtime, 1),
                   ms_per_tile=round(runtime/max(len(sub),1)*1000, 1),
                   counts={str(k): int(v) for k, v in counts.items()})
    out_json.write_text(json.dumps(summary, indent=2))
    print(f"\nwrote {out_csv.name}\nwrote {out_json.name}")
    print("\ncell types:")
    print(df[["cell_type", "n", "fraction", "per_mm2"]].to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
