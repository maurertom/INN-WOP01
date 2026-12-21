#!/usr/bin/env python
"""Per-slide read-outs in the tumor bed, its 500 µm margin and the whole GrandQC tissue (cells by centroid on a 4 µm raster)."""
from __future__ import annotations
import argparse, csv, json, os, sys, time, traceback
import numpy as np
from shapely.ops import unary_union

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cohort_lib as cl

RASTER_UM = 4.0
RASTER_TOL = 0.02
REGIONS = ["tumour_bed", "tumour_margin", "whole_tissue"]


def _r(v, n=4):
    """round() that writes None as an empty field."""
    return "" if v is None else round(v, n)


def load_mapping(path):
    rows = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            rows[r["slide_label"]] = r
    return rows


def counts_in(mask, xy, px, labels):
    if xy is None:
        return None
    sel = cl.inside(mask, xy, px)
    u, c = np.unique(labels[sel], return_counts=True)
    return dict(zip(u.tolist(), c.tolist()))


def tls_stats(polys, mask, px, area_scale):
    if polys is None:
        return None
    out = {}
    for key, tag in (("TLS", "tls"), ("GC", "gc")):
        cents, areas = [], []
        for ring in polys[key]:
            p = cl.poly_of(ring)
            if p.is_empty:
                continue
            c = p.centroid
            cents.append([c.x, c.y]); areas.append(p.area * area_scale)
        cents = np.asarray(cents, float).reshape(-1, 2)
        areas = np.asarray(areas, float)
        sel = cl.inside(mask, cents, px)
        out[tag] = (int(sel.sum()),
                    float(areas[sel].sum()) if sel.any() else 0.0,
                    float(np.median(areas[sel])) if sel.any() else 0.0)
    return {"n": out["tls"][0], "area_mm2": out["tls"][1],
            "median_area_mm2": out["tls"][2], "gc_n": out["gc"][0]}


def process(k, mapping, region_dir, raster_um, qc):
    t0 = time.time()
    meta = mapping.get(k, {})
    npz = os.path.join(region_dir, f"{k}_region.npz")
    rjs = os.path.join(region_dir, f"{k}_region.json")
    if not (os.path.exists(npz) and os.path.exists(rjs)):
        raise RuntimeError("no region for this slide")
    R = np.load(npz)
    rj = json.load(open(rjs))
    bed_g, mar_g, tis_g = R["bed"], R["margin"], R["tissue"]
    W, H, mpp = int(R["W"]), int(R["H"]), float(R["mpp"])
    bin_px = float(R["bin_px"])
    px = raster_um / mpp
    area_scale = (mpp ** 2) / 1e6
    cell_mm2 = (raster_um ** 2) / 1e6
    bin_mm2 = (rj["bin_um"] / 1000.0) ** 2

    q = {"slide_label": k, "raster_um": raster_um}

    # region masks on the 4 µm raster; bed and margin upsampled from the 250 µm grid
    ny, nx = int(np.ceil(H / px)), int(np.ceil(W / px))

    # each raster row and column takes the grid bin that contains it
    gy = np.clip((np.arange(ny) * px / bin_px).astype(np.int64), 0, None)
    gx = np.clip((np.arange(nx) * px / bin_px).astype(np.int64), 0, None)

    def upsample(m):
        return m[np.clip(gy, 0, m.shape[0] - 1)][:, np.clip(gx, 0, m.shape[1] - 1)]

    r_gq, g_gq, _ = cl.load_tissue(k, "tissues_grandqc")
    r_ot, g_ot, _ = cl.load_tissue(k, "tissues_otsu")
    tis_m = cl.rasterise_mask(r_gq, W, H, px)

    # bed and margin clipped to the tissue mask
    bed_up, mar_up = upsample(bed_g), upsample(mar_g)
    q["bed_inside_tissue_frac_preclip"] = round(
        float((bed_up & tis_m).sum()) / max(1, bed_up.sum()), 4)
    q["margin_inside_tissue_frac_preclip"] = round(
        float((mar_up & tis_m).sum()) / max(1, mar_up.sum()), 4)
    masks = {"tumour_bed": bed_up & tis_m,
             "tumour_margin": mar_up & tis_m,
             "whole_tissue": tis_m}

    # artifact share per region, not used as a filter
    art = cl.load_artifacts(k)
    art_masks = {}
    if art:
        oof = art.get("Out of Focus", [])
        other = [r for c, rr in art.items() if c != "Out of Focus" for r in rr]
        if oof:
            art_masks["oof"] = cl.rasterise_mask(oof, W, H, px)
        if other:
            art_masks["other"] = cl.rasterise_mask(other, W, H, px)
    q["artifact_classes"] = sorted(art) if art else []

    tissue_gq_mm2 = float(g_gq.area * area_scale)
    tissue_ot_mm2 = float(g_ot.area * area_scale)

    # region area = raster area; geometric area beside it
    area_mm2 = {r: float(masks[r].sum()) * cell_mm2 for r in REGIONS}
    area_ref = {"tumour_bed": float(bed_g.sum() * bin_mm2),
                "tumour_margin": float(mar_g.sum() * bin_mm2),
                "whole_tissue": tissue_gq_mm2}
    q["areas_mm2_raster_used"] = {r: round(area_mm2[r], 4) for r in REGIONS}
    q["areas_mm2_geometric_ref"] = {r: round(area_ref[r], 4) for r in REGIONS}
    q["area_rel_diff_vs_geometric_ref"] = {
        r: round(abs(area_mm2[r] - area_ref[r]) / area_ref[r], 5)
        for r in REGIONS if area_ref[r] > 0}
    assert q["area_rel_diff_vs_geometric_ref"].get("whole_tissue", 0) < RASTER_TOL, \
        f"{k}: tissue raster/polygon disagree >{RASTER_TOL:.0%}"

    q["bed_margin_overlap_frac"] = round(
        float((masks["tumour_bed"] & masks["tumour_margin"]).sum()) /
        max(1, masks["tumour_bed"].sum()), 5)
    assert q["bed_margin_overlap_frac"] < 0.02, f"{k}: bed and margin overlap"

    wj = cl.load_wsi_json(k)
    if wj.get("tissue_mm2"):
        rel = abs(wj["tissue_mm2"] - tissue_ot_mm2) / wj["tissue_mm2"]
        q["otsu_vs_histoplus_tissue_mm2"] = [round(tissue_ot_mm2, 3),
                                             round(wj["tissue_mm2"], 3), round(rel, 5)]
        assert rel < 0.02, (f"{k}: tissues_otsu {tissue_ot_mm2:.2f} != HistoPLUS "
                            f"tissue_mm2 {wj['tissue_mm2']:.2f}")
    q["tissue_grandqc_over_otsu"] = round(tissue_gq_mm2 / tissue_ot_mm2, 4)

    hp_xy, hp_cls = cl.load_histoplus(k)
    q["histoplus_n"] = int(len(hp_xy)) if hp_xy is not None else 0
    if wj.get("n_cells") and hp_xy is not None:
        assert abs(len(hp_xy) - wj["n_cells"]) <= 1, \
            f"{k}: HistoPLUS zarr {len(hp_xy)} != wsi.json n_cells {wj['n_cells']}"
    co_xy, co_cls = cl.load_conic(k)
    q["conic_n"] = int(len(co_xy)) if co_xy is not None else 0

    tls_polys, tls_scale = cl.load_tls(k, mpp)
    q["tls_scale_applied"] = tls_scale
    if tls_polys is not None:
        q["tls_n_total_slide"] = len(tls_polys["TLS"])
        q["gc_n_total_slide"] = len(tls_polys["GC"])
        # share of germinal centers with the centroid inside a TLS
        if tls_polys["TLS"] and tls_polys["GC"]:
            u = unary_union([cl.poly_of(r) for r in tls_polys["TLS"]])
            n_in = sum(1 for r in tls_polys["GC"] if u.contains(cl.poly_of(r).centroid))
            q["gc_centroid_inside_a_tls_frac"] = round(n_in / len(tls_polys["GC"]), 4)
        # share of TLS that cross the bed boundary
        strad = 0
        for r in tls_polys["TLS"]:
            p = cl.poly_of(r)
            if p.is_empty:
                continue
            xs, ys = p.exterior.xy
            v = cl.inside(masks["tumour_bed"], np.stack([np.asarray(xs), np.asarray(ys)], 1), px)
            if v.any() and not v.all():
                strad += 1
        q["tls_boundary_straddle_frac"] = round(strad / max(1, len(tls_polys["TLS"])), 4)

    base = {
        "slide_label": k,
        "patient_id": meta.get("patient_id", ""),
        "treatment_status": meta.get("treatment_status", ""),
        "response_coarse": meta.get("response_coarse", ""),
        "viable_tumor_pct": meta.get("viable_tumor_pct", ""),
        "histology": meta.get("histology", ""),
        "tissue": meta.get("tissue", ""),
        "comparable_to_resections": meta.get("comparable_to_resections", ""),
        "tissue_grandqc_mm2": round(tissue_gq_mm2, 4),
        "tissue_otsu_mm2": round(tissue_ot_mm2, 4),
        "bed_pct_of_tissue": round(100.0 * area_mm2["tumour_bed"] / area_mm2["whole_tissue"], 4),
        "thr_density_cells_per_mm2": round(rj["params"]["thr_density_cells_per_mm2"], 2),
        "thr_solidity": round(rj["params"]["thr_solidity"], 4),
        "band_um": rj["params"]["band_um"],
        "n_bed_components": rj["counts"]["n_bed_components"],
        "C2_tumour_cell_free_dice": _r(rj["controls"]["C2_tumour_cell_free_rebuild_dice"]),
        "C3_cell_free_dice": _r(rj["controls"]["C3_cell_free_rebuild_dice"]),
        "tls_boundary_straddle_frac": q.get("tls_boundary_straddle_frac", ""),
        "gc_centroid_inside_a_tls_frac": q.get("gc_centroid_inside_a_tls_frac", ""),
        "tls_source": "hooknet post_processed xml x%.1f" % (tls_scale or 0) if tls_polys is not None else "MISSING",
        "tls_assignment": "centroid-in-region; whole TLS area credited to that region",
        "whole_tissue_mask": "grandqc (air included)",
        "bed_inside_tissue_frac_preclip": q["bed_inside_tissue_frac_preclip"],
        "margin_inside_tissue_frac_preclip": q["margin_inside_tissue_frac_preclip"],
    }

    rows = []
    for region in REGIONS:
        m = masks[region]
        A = area_mm2[region]
        r = dict(base)
        r["region"] = region
        r["area_mm2"] = round(A, 4)
        r["area_mm2_geometric_ref"] = round(area_ref[region], 4)
        r["area_rel_diff_vs_geometric_ref"] = round(
            q["area_rel_diff_vs_geometric_ref"].get(region, float("nan")), 5)
        r["region_share_of_tissue"] = round(A / area_mm2["whole_tissue"], 5) \
            if area_mm2["whole_tissue"] else ""
        npx_ = int(m.sum())
        for tag, col in (("oof", "artifact_oof_pct_of_region"),
                         ("other", "artifact_other_pct_of_region")):
            if tag in art_masks and npx_:
                r[col] = round(100.0 * float((m & art_masks[tag]).sum()) / npx_, 3)
            else:
                r[col] = 0.0 if art else ""

        hp = counts_in(m, hp_xy, px, hp_cls)
        co = counts_in(m, co_xy, px, co_cls)

        if hp is None:
            for c in ("hp_total_n", "n_cells_total", "cell_density_per_mm2",
                      "lymph_n_histoplus", "lymph_density_histoplus", "lymph_frac_histoplus",
                      "hp_lymph_frac_of_all_detections", "hp_rbc_frac_of_all_detections",
        "hp_cancer_n", "hp_cancer_frac_of_nucleated",
                      "hp_cancer_n", "hp_cancer_frac_of_nucleated"):
                r[c] = ""
        else:
            tot = int(sum(hp.values()))
            nuc = int(sum(v for kk, v in hp.items() if kk in cl.HISTOPLUS_NUCLEATED))
            ly = int(hp.get(cl.HISTOPLUS_LYMPH, 0))
            rbc = int(hp.get("Red blood cell", 0))
            r["hp_total_n"] = tot
            r["n_cells_total"] = nuc                      # HistoPLUS nucleated cells
            r["cell_density_per_mm2"] = round(nuc / A, 2) if A else ""
            r["lymph_n_histoplus"] = ly
            r["lymph_density_histoplus"] = round(ly / A, 3) if A else ""
            r["lymph_frac_histoplus"] = round(ly / nuc, 5) if nuc else ""
            r["hp_lymph_frac_of_all_detections"] = round(ly / tot, 5) if tot else ""
            r["hp_rbc_frac_of_all_detections"] = round(rbc / tot, 5) if tot else ""
            ca = int(hp.get("Cancer cell", 0))
            r["hp_cancer_n"] = ca
            r["hp_cancer_frac_of_nucleated"] = round(ca / nuc, 5) if nuc else ""

        if co is None:
            for c in ("conic_total_n", "n_cells_conic", "cell_density_conic_per_mm2",
                      "lymph_n_conic", "lymph_density_conic", "lymph_frac_conic"):
                r[c] = ""
        else:
            tot = int(sum(co.values()))
            nuc = int(sum(v for kk, v in co.items() if kk in cl.CONIC))
            ly = int(co.get(cl.CONIC_LYMPH, 0))
            r["conic_total_n"] = tot
            r["n_cells_conic"] = nuc
            r["cell_density_conic_per_mm2"] = round(nuc / A, 2) if A else ""
            r["lymph_n_conic"] = ly
            r["lymph_density_conic"] = round(ly / A, 3) if A else ""
            r["lymph_frac_conic"] = round(ly / nuc, 5) if nuc else ""

        # ratio of the two detectors
        a, b = r.get("lymph_density_histoplus", ""), r.get("lymph_density_conic", "")
        r["lymph_density_hp_over_conic"] = round(a / b, 4) if (a not in ("", None) and b) else ""
        a, b = r.get("cell_density_per_mm2", ""), r.get("cell_density_conic_per_mm2", "")
        r["cell_density_hp_over_conic"] = round(a / b, 4) if (a not in ("", None) and b) else ""

        t = tls_stats(tls_polys, m, px, area_scale)
        if t is None:
            for c in ("tls_n", "tls_area_mm2", "tls_density_per_mm2",
                      "tls_area_pct_of_region", "tls_median_area_mm2", "gc_n", "gc_density_per_mm2"):
                r[c] = ""
        else:
            r["tls_n"] = t["n"]
            r["tls_area_mm2"] = round(t["area_mm2"], 5)
            r["tls_density_per_mm2"] = round(t["n"] / A, 5) if A else ""
            r["tls_area_pct_of_region"] = round(100.0 * t["area_mm2"] / A, 4) if A else ""
            r["tls_median_area_mm2"] = round(t["median_area_mm2"], 5) if t["n"] else ""
            r["gc_n"] = t["gc_n"]
            r["gc_density_per_mm2"] = round(t["gc_n"] / A, 5) if A else ""
        rows.append(r)

    q["status"] = "ok"
    q["seconds"] = round(time.time() - t0, 1)
    qc.append(q)
    return rows


COLS = ["slide_label", "patient_id", "treatment_status", "response_coarse", "viable_tumor_pct",
        "histology", "tissue", "comparable_to_resections",
        "region", "area_mm2", "area_mm2_geometric_ref", "area_rel_diff_vs_geometric_ref",
        "region_share_of_tissue",
        "tissue_grandqc_mm2", "tissue_otsu_mm2", "whole_tissue_mask",
        "bed_pct_of_tissue", "n_bed_components",
        "bed_inside_tissue_frac_preclip", "margin_inside_tissue_frac_preclip",
        "artifact_oof_pct_of_region", "artifact_other_pct_of_region",
        "n_cells_total", "cell_density_per_mm2", "hp_total_n",
        "lymph_n_histoplus", "lymph_density_histoplus", "lymph_frac_histoplus",
        "hp_lymph_frac_of_all_detections", "hp_rbc_frac_of_all_detections",
        "hp_cancer_n", "hp_cancer_frac_of_nucleated",
        "n_cells_conic", "cell_density_conic_per_mm2", "conic_total_n",
        "lymph_n_conic", "lymph_density_conic", "lymph_frac_conic",
        "lymph_density_hp_over_conic", "cell_density_hp_over_conic",
        "tls_n", "tls_area_mm2", "tls_density_per_mm2", "tls_area_pct_of_region",
        "tls_median_area_mm2", "gc_n", "gc_density_per_mm2",
        "tls_boundary_straddle_frac", "gc_centroid_inside_a_tls_frac",
        "thr_density_cells_per_mm2", "thr_solidity", "band_um",
        "C2_tumour_cell_free_dice", "C3_cell_free_dice",
        "tls_source", "tls_assignment"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--slides", default="all")
    ap.add_argument("--region-dir", default=os.path.join(cl.COHORT, "region"))
    ap.add_argument("--mapping", required=True)
    ap.add_argument("--out", default=os.path.join(cl.COHORT, "readouts"))
    ap.add_argument("--raster-um", type=float, default=RASTER_UM)
    a = ap.parse_args()

    mapping = load_mapping(a.mapping)
    ks = sorted(f[:-4] for f in os.listdir(cl.SLIDES) if f.endswith(".svs")) \
        if a.slides == "all" else a.slides.split(",")

    rows, qc, fail = [], [], {}
    for i, k in enumerate(ks, 1):
        try:
            rr = process(k, mapping, a.region_dir, a.raster_um, qc)
            rows.extend(rr)
            b = rr[0]
            print(f"[{i:2d}/{len(ks)}] {k:12s} bed {b['area_mm2']:7.1f} mm2 "
                  f"({b['bed_pct_of_tissue']:5.1f}%)  TLS bed/marg/all "
                  f"{rr[0]['tls_n']}/{rr[1]['tls_n']}/{rr[2]['tls_n']}  "
                  f"lymphHP {rr[0]['lymph_density_histoplus']}", flush=True)
        except Exception as e:
            fail[k] = f"{type(e).__name__}: {e}"
            print(f"[{i:2d}/{len(ks)}] {k:12s} FAILED {type(e).__name__}: {e}", flush=True)
            traceback.print_exc()

    os.makedirs(a.out, exist_ok=True)
    p = os.path.join(a.out, "cohort_readouts.csv")
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in COLS})
    json.dump({"slides": qc, "failures": fail},
              open(os.path.join(a.out, "cohort_readouts_qc.json"), "w"), indent=1)
    print(f"\n{p}  {len(rows)} rows, {len({r['slide_label'] for r in rows})} slides")
    print(f"FAILED {len(fail)}")
    for k, v in fail.items():
        print(f"  ! {k}: {v}")


if __name__ == "__main__":
    main()
