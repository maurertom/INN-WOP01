#!/usr/bin/env python
"""Tumor bed (250 µm grid, cellularity and solidity, Otsu per slide) and 500 µm margin of every H&E slide."""
from __future__ import annotations
import argparse, json, os, sys, time, traceback
import numpy as np
from scipy import ndimage as ndi
from scipy.stats import spearmanr
from skimage.filters import threshold_otsu

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cohort_lib as cl

BIN_UM       = 250.0
SMOOTH_DENS  = 1.0
SMOOTH_SOLID = 2.0
TISSUE_FRAC  = 0.50
OPEN_UM      = 250.0
CLOSE_UM     = 500.0
MIN_AREA_MM2 = 1.0
BAND_UM      = 500.0

ST = ndi.generate_binary_structure(2, 2)


def _it(um):
    return ndi.iterate_structure(ST, max(1, int(round(um / BIN_UM))))


def morph(core, tissue_ok, open_um=OPEN_UM, close_um=CLOSE_UM,
          min_area_mm2=MIN_AREA_MM2, band_um=BAND_UM, bin_mm2=None):
    """Opening, closing, hole filling and a minimum area on the core; returns the bed and the margin band."""
    b = core & tissue_ok
    if open_um:
        b = ndi.binary_opening(b, _it(open_um))
    if close_um:
        b = ndi.binary_closing(b, _it(close_um))
    b = ndi.binary_fill_holes(b)
    lab, n = ndi.label(b, ST)
    if n:
        sz = ndi.sum(b, lab, range(1, n + 1)) * bin_mm2
        b = np.isin(lab, 1 + np.where(sz >= min_area_mm2)[0])
    grown = ndi.binary_dilation(b, _it(band_um))
    return b, (grown & ~b & tissue_ok)


def dice(a, b):
    """Dice overlap of two beds; None when both are empty."""
    s = a.sum() + b.sum()
    if not s:
        return None
    return float(2.0 * (a & b).sum() / s)


def run(k, out_dir, band_um=BAND_UM):
    t0 = time.time()
    W, H, mpp = cl.slide_dims(k)
    bin_px = BIN_UM / mpp
    bin_mm2 = (BIN_UM / 1000.0) ** 2
    area_scale = (mpp ** 2) / 1e6

    r_gq, g_gq, _ = cl.load_tissue(k, "tissues_grandqc")
    r_ot, g_ot, _ = cl.load_tissue(k, "tissues_otsu")
    if r_gq is None or r_ot is None:
        raise RuntimeError(f"missing tissue mask: grandqc={r_gq is not None} otsu={r_ot is not None}")
    tissue_gq_mm2 = float(g_gq.area * area_scale)
    tissue_ot_mm2 = float(g_ot.area * area_scale)

    # cellularity from the CoNIC classes
    cxy, ccls = cl.load_conic(k)
    if cxy is None:
        raise RuntimeError("missing CoNIC store")
    keep = np.isin(ccls, cl.CONIC)
    dens_raw = cl.hist2d(cxy[keep], W, H, bin_px) / bin_mm2
    dens = ndi.gaussian_filter(dens_raw, SMOOTH_DENS)

    # solidity from the two tissue masks
    tf = cl.rasterise(r_gq, W, H, bin_px)
    ot = cl.rasterise(r_ot, W, H, bin_px)
    solid_raw = np.where(tf > 0.05, ot / np.maximum(tf, 1e-6), 0.0).clip(0, 1)
    solid = ndi.gaussian_filter(solid_raw, SMOOTH_SOLID)

    g = tf >= TISSUE_FRAC
    if g.sum() < 4:
        raise RuntimeError(f"only {int(g.sum())} tissue bins at TISSUE_FRAC={TISSUE_FRAC}")

    # per-slide Otsu thresholds, density on a log scale
    thr_d = float(10 ** threshold_otsu(np.log10(dens[g] + 1)) - 1)
    thr_s = float(threshold_otsu(solid[g]))

    core = (dens >= thr_d) & (solid >= thr_s)
    bed, margin = morph(core, g, band_um=band_um, bin_mm2=bin_mm2)

    # C2: without epithelial detections
    keep_ne = keep & (ccls != "Epithelial")
    dens_ne = ndi.gaussian_filter(cl.hist2d(cxy[keep_ne], W, H, bin_px) / bin_mm2, SMOOTH_DENS)
    thr_ne = float(10 ** threshold_otsu(np.log10(dens_ne[g] + 1)) - 1)
    bed_ne, _ = morph((dens_ne >= thr_ne) & (solid >= thr_s), g, band_um=band_um, bin_mm2=bin_mm2)
    # C3: solidity alone
    bed_s, _ = morph(solid >= thr_s, g, band_um=band_um, bin_mm2=bin_mm2)

    bed_mm2 = float(bed.sum() * bin_mm2)
    rep = {
        "slide_label": k, "W": W, "H": H, "mpp": mpp, "bin_um": BIN_UM, "grid": list(tf.shape),
        "params": {"smooth_dens_bins": SMOOTH_DENS, "smooth_solid_bins": SMOOTH_SOLID,
                   "tissue_frac": TISSUE_FRAC, "open_um": OPEN_UM, "close_um": CLOSE_UM,
                   "min_area_mm2": MIN_AREA_MM2, "band_um": band_um,
                   "thr_density_cells_per_mm2": thr_d, "thr_solidity": thr_s,
                   "thr_source": "otsu-per-slide"},
        "areas_mm2": {
            "tissue_grandqc": tissue_gq_mm2, "tissue_otsu": tissue_ot_mm2,
            "tissue_grandqc_over_otsu": tissue_gq_mm2 / tissue_ot_mm2 if tissue_ot_mm2 else None,
            "bed": bed_mm2, "margin": float(margin.sum() * bin_mm2),
            "bed_pct_of_tissue": float(100 * bed_mm2 / tissue_gq_mm2) if tissue_gq_mm2 else None,
        },
        "counts": {"conic_total": int(keep.sum()),
                   "conic_all_rows": int(len(ccls)),
                   "n_bed_components": int(ndi.label(bed, ST)[1])},
        "controls": {
            "C2_tumour_cell_free_rebuild_dice": dice(bed, bed_ne),
            "C2_bed_mm2": float(bed_ne.sum() * bin_mm2),
            "C3_cell_free_rebuild_dice": dice(bed, bed_s),
            "C3_bed_mm2": float(bed_s.sum() * bin_mm2),
            "median_density_in_bed": float(np.median(dens[bed])) if bed.any() else None,
            "median_density_outside_bed": float(np.median(dens[g & ~bed])) if (g & ~bed).any() else None,
            "median_solidity_in_bed": float(np.median(solid[bed])) if bed.any() else None,
            "median_solidity_outside_bed": float(np.median(solid[g & ~bed])) if (g & ~bed).any() else None,
        },
        "seconds": round(time.time() - t0, 1),
    }
    os.makedirs(out_dir, exist_ok=True)
    np.savez_compressed(os.path.join(out_dir, f"{k}_region.npz"),
                        bed=bed, margin=margin, tissue=g, dens=dens, solid=solid,
                        bin_px=np.float64(bin_px), W=np.int64(W), H=np.int64(H),
                        mpp=np.float64(mpp))
    json.dump(rep, open(os.path.join(out_dir, f"{k}_region.json"), "w"), indent=1)
    return rep


def _f(v):
    return "  n/a" if v is None else f"{v:.3f}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--slides", default="all")
    ap.add_argument("--out", default=os.path.join(cl.COHORT, "region"))
    ap.add_argument("--band-um", type=float, default=BAND_UM)
    a = ap.parse_args()

    ks = sorted(f[:-4] for f in os.listdir(cl.SLIDES) if f.endswith(".svs")) \
        if a.slides == "all" else a.slides.split(",")
    ok, fail = [], {}
    for i, k in enumerate(ks, 1):
        try:
            r = run(k, a.out, a.band_um)
            A = r["areas_mm2"]
            print(f"[{i:2d}/{len(ks)}] {k:12s} tissue {A['tissue_grandqc']:7.1f}  "
                  f"bed {A['bed']:7.1f} ({A['bed_pct_of_tissue']:5.1f}%)  "
                  f"margin {A['margin']:6.1f}  C2 {_f(r['controls']['C2_tumour_cell_free_rebuild_dice'])} "
                  f"C3 {_f(r['controls']['C3_cell_free_rebuild_dice'])}  {r['seconds']}s", flush=True)
            ok.append(k)
        except Exception as e:
            fail[k] = f"{type(e).__name__}: {e}"
            print(f"[{i:2d}/{len(ks)}] {k:12s} FAILED  {type(e).__name__}: {e}", flush=True)
            traceback.print_exc()
    print(f"\nOK {len(ok)}  FAILED {len(fail)}")
    for k, v in fail.items():
        print(f"  ! {k}: {v}")


if __name__ == "__main__":
    main()
