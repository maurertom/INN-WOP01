"""How the Xenium pictures of Figure 4B and 4C were cut."""

import numpy as np
import pandas as pd
import tifffile
import zarr
from PIL import Image, ImageDraw

Image.MAX_IMAGE_PIXELS = None
STAIN_UM_PX = 0.2125                       # um per pixel of the morphology focus images
STAIN_PCT = (2.0, 99.9)                    # each channel scaled between these percentiles of the field
STAIN_FILES = {"Nuclear": ("ch0000_dapi.ome.tif", "morphology_focus_0000.ome.tif"),
               "Boundary": ("ch0001_atp1a1_cd45_e-cadherin.ome.tif",), "Interior RNA": ("ch0002_18s.ome.tif",),
               "Interior protein": ("ch0003_alphasma_vimentin.ome.tif",)}


def he_glass(rgb):
    """Optical density of the scanned glass of an H&E picture."""
    od = -np.log((rgb.astype(np.float32) + 1.0) / 256.0)
    dark = (255 - rgb.astype(np.float32)).sum(-1)
    return np.median(od[(dark > 0) & (dark < 30)], axis=0)


def write_section_he(he_picture, section_box, object_to_picture, frame, out, size_px=1400, reduce=4):
    """The H&E of a section in the square frame of its Xenium tile, white outside the section polygon."""
    (x0, y0, side), k = frame, reduce
    res = side / size_px
    (a, b, c), (d, e, f) = object_to_picture
    coef = (a * res / k, b * res / k, (a * x0 + b * y0 + c) / k, d * res / k, e * res / k, (d * x0 + e * y0 + f) / k)
    im = Image.open(he_picture).convert("RGB")
    mask = Image.new("L", im.size, 0)
    ImageDraw.Draw(mask).polygon([tuple(p) for p in section_box], fill=255)
    tile = im.reduce(k).transform((size_px, size_px), Image.AFFINE, coef, resample=Image.BICUBIC, fillcolor=(255, 255, 255))
    inside = mask.reduce(k).transform((size_px, size_px), Image.AFFINE, coef, resample=Image.BILINEAR, fillcolor=0)
    Image.composite(tile, Image.new("RGB", tile.size, (255, 255, 255)), inside.point(lambda v: 255 if v > 127 else 0)).save(out)


def write_field_he(he_picture, object_to_picture, field, out, width_px=1200):
    """The H&E of a field (left, top, width, height in um), width_px wide; returns the optical density of the glass."""
    wx, wy, wide, high = field
    res = wide / width_px
    (a, b, c), (d, e, f) = object_to_picture
    im = Image.open(he_picture).convert("RGB")
    im.transform((width_px, int(round(high / res))), Image.AFFINE,
                 (a * res, b * res, a * wx + b * wy + c, d * res, e * res, d * wx + e * wy + f),
                 resample=Image.BICUBIC, fillcolor=(255, 255, 255)).save(out)
    return he_glass(np.asarray(im.reduce(8)))


def instrument_shift(cells, instrument_dir):
    """Shift (um) from instrument to object coordinates for the cells of one section."""
    raw = pd.read_parquet(instrument_dir / "cells.parquet", columns=["cell_id", "x_centroid", "y_centroid"]).set_index("cell_id")
    q = raw.reindex(cells["cell_id"])
    dx, dy = cells["x"].to_numpy() - q["x_centroid"].to_numpy(), cells["y"].to_numpy() - q["y_centroid"].to_numpy()
    assert np.ptp(dx) < 0.05 and np.ptp(dy) < 0.05, "not a pure shift"
    return float(np.median(dx)), float(np.median(dy))


def field_outlines(cells, instrument_dir):
    """Xenium cell outlines of the cells around a field, in object coordinates, one row per vertex."""
    sx, sy = instrument_shift(cells, instrument_dir)
    b = pd.read_parquet(instrument_dir / "cell_boundaries.parquet", columns=["cell_id", "vertex_x", "vertex_y"],
                        filters=[("cell_id", "in", sorted(set(cells["cell_id"])))])
    b["vertex"] = b.groupby("cell_id").cumcount()
    return pd.DataFrame({"cell_id": b["cell_id"], "vertex": b["vertex"], "x": (b["vertex_x"] + sx).round(2),
                         "y": (b["vertex_y"] + sy).round(2)})


def write_field_stain(cells, instrument_dir, field, colors, out, width_px=1500):
    """Multimodal segmentation stain of a field: each morphology channel scaled between two percentiles, added in its color."""
    sx, sy = instrument_shift(cells, instrument_dir)
    wx, wy, wide, high = field
    x0, y0 = int(round((wx - sx) / STAIN_UM_PX)), int(round((wy - sy) / STAIN_UM_PX))
    nx, ny = int(round(wide / STAIN_UM_PX)), int(round(high / STAIN_UM_PX))
    rgb = np.zeros((ny, nx, 3), np.float32)
    for name, files in STAIN_FILES.items():
        f = next(instrument_dir / "morphology_focus" / x for x in files if (instrument_dir / "morphology_focus" / x).exists())
        with tifffile.TiffFile(f, is_ome=False) as tif:
            a = np.asarray(zarr.open(tif.series[0].aszarr(level=0), mode="r")[y0:y0 + ny, x0:x0 + nx])
        lo, hi = (float(v) for v in np.percentile(a, STAIN_PCT))
        rgb += np.clip((a.astype(np.float32) - lo) / (hi - lo), 0, 1)[..., None] * np.asarray(
            Image.new("RGB", (1, 1), colors[name]).getpixel((0, 0)), np.float32) / 255
    Image.fromarray((np.clip(rgb, 0, 1) * 255).astype(np.uint8)).resize((width_px, int(round(width_px * ny / nx))),
                                                                        Image.LANCZOS).save(out)
