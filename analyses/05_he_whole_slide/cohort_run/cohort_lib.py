#!/usr/bin/env python
"""Readers and geometry helpers for the H&E cohort run; every geometry as rings `[(outer_xy, [hole_xy, ...]), ...]`."""
from __future__ import annotations
DATA_DIR = "/path/to/data"
import json, os, re, sqlite3
import numpy as np
import cv2
from shapely.geometry import Polygon, MultiPolygon
from shapely.ops import unary_union

MPP_DEFAULT = 0.26266
HOOKNET_MPP = 0.52532

COHORT = DATA_DIR + "/cohort"
ZARR   = os.path.join(COHORT, "zarr")
SLIDES = os.path.join(COHORT, "slides")
CONICD = os.path.join(COHORT, "results")
KIT    = os.path.join(COHORT, "kit", "results")
XMLD   = os.path.join(COHORT, "hooknet_xml")

# CoNIC classes that build the tumor bed
CONIC = ["Lymphocyte", "Neutrophil", "Eosinophil", "Plasma", "Epithelial", "Connective"]
CONIC_LYMPH = "Lymphocyte"

HISTOPLUS_ALL = ["Cancer cell", "Red blood cell", "Fibroblasts", "Epithelial",
                 "Lymphocytes", "Minor Stromal Cell", "Macrophages",
                 "Endothelial Cell", "Apoptotic Body", "Muscle Cell",
                 "Neutrophils", "Plasmocytes", "Eosinophils", "Mitotic Figures"]
HISTOPLUS_NOT_NUCLEATED = {"Red blood cell", "Apoptotic Body", "Mitotic Figures"}
HISTOPLUS_NUCLEATED = [c for c in HISTOPLUS_ALL if c not in HISTOPLUS_NOT_NUCLEATED]
HISTOPLUS_LYMPH = "Lymphocytes"


def shapely_to_rings(geom):
    """Any shapely (Multi)Polygon -> [(outer_xy, [hole_xy, ...]), ...]."""
    if geom is None or geom.is_empty:
        return []
    polys = [geom] if geom.geom_type == "Polygon" else \
            [g for g in geom.geoms if g.geom_type == "Polygon"]
    out = []
    for p in polys:
        if p.is_empty:
            continue
        out.append((np.asarray(p.exterior.coords, float),
                    [np.asarray(i.coords, float) for i in p.interiors]))
    return out


def rings_to_shapely(rings) -> MultiPolygon:
    polys = []
    for outer, holes in rings:
        if len(outer) < 4:
            continue
        p = Polygon(outer, [h for h in holes if len(h) >= 4])
        if not p.is_valid:
            p = p.buffer(0)
        if not p.is_empty:
            polys.append(p)
    if not polys:
        return MultiPolygon([])
    g = unary_union(polys)
    return g if g.geom_type == "MultiPolygon" else MultiPolygon([g])


def rasterise(rings, W, H, bin_px, sub=8) -> np.ndarray:
    """Fraction of each bin covered, computed `sub` times finer and averaged."""
    nx, ny = int(np.ceil(W / bin_px)), int(np.ceil(H / bin_px))
    f = bin_px / sub
    m = np.zeros((ny * sub, nx * sub), np.uint8)
    for outer, holes in rings:
        if len(outer) < 4:
            continue
        cv2.fillPoly(m, [np.round(outer / f).astype(np.int32)], 1)
        for h in holes:
            if len(h) >= 4:
                cv2.fillPoly(m, [np.round(h / f).astype(np.int32)], 0)
    return m.reshape(ny, sub, nx, sub).mean(axis=(1, 3)).astype(np.float32)


def rasterise_mask(rings, W, H, px) -> np.ndarray:
    """Boolean membership mask, one buffer per polygon, OR-ed."""
    nx, ny = int(np.ceil(W / px)), int(np.ceil(H / px))
    m = np.zeros((ny, nx), np.uint8)
    scratch = np.zeros((ny, nx), np.uint8)
    for outer, holes in rings:
        if len(outer) < 4:
            continue
        scratch[:] = 0
        cv2.fillPoly(scratch, [np.round(outer / px).astype(np.int32)], 1)
        for h in holes:
            if len(h) >= 4:
                cv2.fillPoly(scratch, [np.round(h / px).astype(np.int32)], 0)
        np.bitwise_or(m, scratch, out=m)
    return m.astype(bool)


def inside(mask, xy, px) -> np.ndarray:
    if len(xy) == 0:
        return np.zeros(0, bool)
    ny, nx = mask.shape
    ix = np.clip((xy[:, 0] / px).astype(np.int64), 0, nx - 1)
    iy = np.clip((xy[:, 1] / px).astype(np.int64), 0, ny - 1)
    return mask[iy, ix]


def hist2d(xy, W, H, bin_px) -> np.ndarray:
    nx, ny = int(np.ceil(W / bin_px)), int(np.ceil(H / bin_px))
    h = np.zeros((ny, nx), np.float32)
    if xy is not None and len(xy):
        ix = np.clip((xy[:, 0] / bin_px).astype(np.int32), 0, nx - 1)
        iy = np.clip((xy[:, 1] / bin_px).astype(np.int32), 0, ny - 1)
        np.add.at(h, (iy, ix), 1.0)
    return h


def slide_dims(k):
    import openslide
    s = openslide.OpenSlide(os.path.join(SLIDES, f"{k}.svs"))
    W, H = s.dimensions
    mpp = float(s.properties.get("openslide.mpp-x", MPP_DEFAULT))
    s.close()
    return W, H, mpp


def load_tissue(k, which):
    """which in {tissues, tissues_otsu, tissues_grandqc} -> (rings, shapely geometry, unused)."""
    import geopandas as gpd
    p = os.path.join(ZARR, f"{k}.zarr", "shapes", which, "shapes.parquet")
    if not os.path.exists(p):
        return None, None, None
    g = gpd.read_parquet(p)
    if len(g) == 0:
        return [], MultiPolygon([]), 0.0
    geom = safe_union(list(g.geometry))
    return shapely_to_rings(geom), geom, None


def safe_union(geoms):
    """Union of polygons traced from a raster mask, each repaired first, pairwise union as fallback."""
    import shapely
    fixed = []
    for g in geoms:
        if g is None or g.is_empty:
            continue
        if not g.is_valid:
            try:
                g = shapely.make_valid(g)
            except Exception:
                g = g.buffer(0)
            if not g.is_valid:
                g = g.buffer(0)
        if g.is_empty:
            continue
        # keep the areal parts of a GeometryCollection
        if g.geom_type in ("GeometryCollection",):
            parts = [x for x in g.geoms if x.geom_type in ("Polygon", "MultiPolygon")]
            if not parts:
                continue
            g = unary_union(parts) if len(parts) > 1 else parts[0]
        fixed.append(g)
    if not fixed:
        return MultiPolygon([])
    try:
        return unary_union(fixed)
    except Exception:
        acc = fixed[0]
        for g in fixed[1:]:
            try:
                acc = acc.union(g)
            except Exception:
                acc = acc.buffer(0).union(g.buffer(0))
        return acc


def load_artifacts(k):
    """GrandQC artifact polygons -> {class: rings}, per row, not unioned."""
    import geopandas as gpd
    p = os.path.join(ZARR, f"{k}.zarr", "shapes", "artifacts", "shapes.parquet")
    if not os.path.exists(p):
        return None
    g = gpd.read_parquet(p)
    out = {}
    for cls, sub in g.groupby("class"):
        rings = []
        for geom in sub.geometry:
            rings.extend(shapely_to_rings(geom))
        out[str(cls)] = rings
    return out


def load_histoplus(k):
    """-> (xy Nx2 level-0 float32, cls str array) from the zarr cell_types parquet."""
    import geopandas as gpd
    p = os.path.join(ZARR, f"{k}.zarr", "shapes", "cell_types", "shapes.parquet")
    if not os.path.exists(p):
        return None, None
    g = gpd.read_parquet(p, columns=["geometry", "class"])
    c = g.geometry.centroid
    xy = np.stack([c.x.to_numpy(), c.y.to_numpy()], 1).astype(np.float32)
    return xy, g["class"].astype(str).to_numpy()


def load_conic(k):
    """-> (xy Nx2 level-0 float32, cls str array) from the TIAToolbox annotation store, read-only."""
    p = os.path.join(CONICD, f"{k}__KongNet_CoNIC_1", f"{k}.db")
    if not os.path.exists(p):
        return None, None
    con = sqlite3.connect(f"file:{p}?mode=ro", uri=True)
    con.execute("PRAGMA query_only=ON")
    rows = con.execute("SELECT cx, cy, properties FROM annotations").fetchall()
    con.close()
    if not rows:
        return np.zeros((0, 2), np.float32), np.zeros(0, dtype="<U16")
    xy = np.asarray([(r[0], r[1]) for r in rows], np.float32)
    cls = np.asarray([json.loads(r[2]).get("type", "") for r in rows])
    return xy, cls


_ANN = re.compile(r'<Annotation\b[^>]*PartOfGroup="([^"]+)"[^>]*>(.*?)</Annotation>', re.S)
_XY = re.compile(r'X="([0-9.eE+-]+)"\s+Y="([0-9.eE+-]+)"')


def load_tls(k, mpp=MPP_DEFAULT):
    """HookNet-TLS ASAP XML (0.52532 µm per pixel) -> {'TLS': [rings], 'GC': [rings]} in level-0 pixels."""
    p = os.path.join(XMLD, f"{k}_hooknettls_post_processed.xml")
    if not os.path.exists(p):
        return None, None
    scale = HOOKNET_MPP / mpp
    txt = open(p).read()
    out = {"TLS": [], "GC": []}
    for m in _ANN.finditer(txt):
        cls = {"tls": "TLS", "gc": "GC"}.get(m.group(1).lower())
        if cls is None:
            continue
        pts = np.array([[float(x) * scale, float(y) * scale]
                        for x, y in _XY.findall(m.group(2))], float)
        if len(pts) >= 3:
            out[cls].append((pts, []))
    return out, scale


def load_wsi_json(k):
    p = os.path.join(KIT, f"{k}__histoplus__wsi.json")
    return json.load(open(p)) if os.path.exists(p) else {}


def poly_of(ring):
    p = Polygon(ring[0], [h for h in ring[1] if len(h) >= 4])
    return p.buffer(0) if not p.is_valid else p
