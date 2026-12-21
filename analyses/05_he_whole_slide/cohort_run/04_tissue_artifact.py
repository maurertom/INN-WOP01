#!/usr/bin/env python
"""Tissue by Otsu and deep-learning models, and GrandQC artifacts (512 px tiles at 1.5 µm per pixel), on one slide."""
import argparse, json, sys, time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hp_lib as hp
hp.guard_environment()

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# each model falls back to the CPU on its own
def try_devices(fn, dev):
    devs = [dev] + (["cpu"] if dev != "cpu" else [])
    last = None
    for d in devs:
        try:
            return fn(d), d, None
        except Exception as e:
            last = f"{type(e).__name__}: {str(e)[:90]}"
    return None, None, last


def area_mm2(gdf, mpp):
    return float(gdf.geometry.area.sum()) * mpp ** 2 / 1e6


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--slide", required=True)
    ap.add_argument("--device", default=None)
    ap.add_argument("--models", default="otsu,grandqc,pathprofiler,hest",
                    help="comma list of tissue models to run")
    ap.add_argument("--skip-artifact", action="store_true")
    ap.add_argument("--max-artifact-tiles", type=int, default=0,
                    help="0 = all; cap it to bound runtime on CPU")
    ap.add_argument("--tile-px", type=int, default=512)
    ap.add_argument("--artifact-mpp", type=float, default=1.5,
                    help="MUST match the model: grandqc-artifact is trained at 1.5 mpp "
                         "and raises 'Tile spec mpp X is not compatible with the model "
                         "mpp 1.5' for anything else")
    a = ap.parse_args()

    import lazyslide as zs
    from wsidata import open_wsi

    slide = hp.find_slide(a.slide)
    sid = slide.stem
    dev = hp.resolve_device(a.device)
    wsi = open_wsi(str(slide), store=str(hp.zarr_store_for(slide)))
    mpp = float(np.mean(wsi.properties.mpp))
    print(f"=== {sid} | mpp {mpp:.5f} | device {dev} ===")

    res, masks = {}, {}
    want = [m.strip() for m in a.models.split(",") if m.strip()]
    ALL = [("otsu", None), ("grandqc", dict(model="grandqc")),
           ("pathprofiler", dict(model="pathprofiler")), ("hest", dict(model="hest"))]
    for name, kwargs in [x for x in ALL if x[0] in want]:
        key = f"tissues_{name}"
        t0 = time.time()
        if kwargs is None:
            run = lambda d: zs.pp.find_tissues(wsi, key_added=key)
        else:
            run = lambda d: zs.seg.tissue(wsi, device=d, key_added=key, **kwargs)
        _, used, err = try_devices(run, dev)
        if err is not None:
            res[name] = dict(error=err)
            print(f"  {name:<13} FAILED {err}")
            continue
        g = wsi[key]
        res[name] = dict(n=len(g), area_mm2=round(area_mm2(g, mpp), 2),
                         seconds=round(time.time() - t0, 1), device=used)
        masks[name] = g
        note = "" if used == dev else f"  [fell back to {used}]"
        print(f"  {name:<13} {len(g):>3} regions  {res[name]['area_mm2']:>8.2f} mm2  "
              f"({res[name]['seconds']}s){note}")

    art_key = "tiles_artifact"
    base = "otsu" if "otsu" in masks else next(iter(masks))
    if art_key in wsi.shapes:
        del wsi.shapes[art_key]
    zs.pp.tile_tissues(wsi, tile_px=a.tile_px, mpp=a.artifact_mpp,
                       background_fraction=0.95, tissue_key=f"tissues_{base}",
                       key_added=art_key)
    if a.max_artifact_tiles and len(wsi[art_key]) > a.max_artifact_tiles:
        sub = wsi[art_key].iloc[:a.max_artifact_tiles].copy()
        sub.attrs = dict(wsi[art_key].attrs)
        wsi.shapes[art_key] = sub
        hp.copy_tile_spec(wsi, art_key, art_key)
    print(f"  artefact tiles: {len(wsi[art_key]):,} @ {a.artifact_mpp} mpp")
    if a.skip_artifact:
        print("  (artefact step skipped)")
    t0 = time.time()
    try:
        if a.skip_artifact:
            raise RuntimeError("skipped by flag")
        _, adev, aerr = try_devices(
            lambda d: zs.seg.artifact(wsi, tile_key=art_key, model="grandqc",
                                      device=d, key_added="artifacts", pbar=True), dev)
        if aerr:
            raise RuntimeError(aerr)
        art = wsi["artifacts"]
        acol = "class" if "class" in art.columns else art.columns[-1]
        res["artifacts"] = dict(n=len(art), seconds=round(time.time() - t0, 1),
                                area_mm2=round(area_mm2(art, mpp), 3),
                                classes={str(k): int(v) for k, v in
                                         art[acol].value_counts().items()})
        print(f"  grandqc-artifact: {len(art):,} regions, "
              f"{res['artifacts']['area_mm2']} mm2 -> {res['artifacts']['classes']}")
        masks["artifacts"] = art
    except Exception as e:
        res["artifacts"] = dict(error=f"{type(e).__name__}: {str(e)[:120]}")
        print(f"  grandqc-artifact FAILED: {res['artifacts']['error']}")

    if "otsu" in res and "area_mm2" in res["otsu"]:
        base_a = res["otsu"]["area_mm2"]
        print("\n  tissue area vs Otsu (the HookNet denominator):")
        for k in ("grandqc", "pathprofiler", "hest"):
            if "area_mm2" in res.get(k, {}):
                d = res[k]["area_mm2"] - base_a
                print(f"    {k:<13} {res[k]['area_mm2']:>8.2f} mm2   "
                      f"{d:+7.2f} mm2  ({100*d/base_a:+.1f} %)")

    hp.RESULTS.mkdir(parents=True, exist_ok=True)
    (hp.RESULTS / f"{sid}__tissue_artifact.json").write_text(
        json.dumps(dict(slide=sid, mpp=mpp, device=dev, results=res), indent=2))

    order = [k for k in ("otsu", "grandqc", "pathprofiler", "hest") if k in masks]
    n = len(order) + (1 if "artifacts" in masks else 0)
    thumb = wsi.get_thumbnail(size=2000, as_array=True)
    th, tw = thumb.shape[:2]
    sx = tw / wsi.properties.shape[1]; sy = th / wsi.properties.shape[0]
    fig, axes = plt.subplots(1, n, figsize=(5.2 * n, 5.6), dpi=140)
    axes = np.atleast_1d(axes)
    for ax, name in zip(axes, order):
        ax.imshow(thumb)
        for _, r in masks[name].iterrows():
            xs, ys = r.geometry.exterior.xy
            ax.plot(np.asarray(xs) * sx, np.asarray(ys) * sy, lw=1.1, color="#D6604D")
        ax.set_title(f"{name}\n{res[name]['area_mm2']:.1f} mm²", fontsize=10)
        ax.axis("off")
    if "artifacts" in masks:
        ax = axes[-1]; ax.imshow(thumb)
        for _, r in masks["artifacts"].iterrows():
            xs, ys = r.geometry.exterior.xy
            ax.plot(np.asarray(xs) * sx, np.asarray(ys) * sy, lw=1.1, color="#2E6DB4")
        ax.set_title(f"grandqc-artifact\n{res['artifacts'].get('area_mm2','?')} mm²",
                     fontsize=10)
        ax.axis("off")
    fig.suptitle(f"{sid} — tissue segmentation models + artefact detection", fontsize=12)
    fig.tight_layout()
    out = hp.RESULTS / f"{sid}__tissue_artifact.png"
    fig.savefig(out, bbox_inches="tight"); plt.close(fig)
    print(f"\nwrote {out}")
    wsi.write(str(hp.zarr_store_for(slide)), overwrite=True)


if __name__ == "__main__":
    sys.exit(main())
