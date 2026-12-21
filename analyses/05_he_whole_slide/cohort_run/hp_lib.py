"""Settings and helpers for running HistoPLUS on the H&E slides, the same for every slide."""
from __future__ import annotations

DATA_DIR = "/path/to/data"
import os
import sys
import time
from pathlib import Path

MAGNIFICATION = "40x"      # pairs with MPP_TARGET
MPP_TARGET    = 0.25       # run at max(0.25, slide mpp)
TILE_PX       = 560        # divisible by 14 (ViT patch size)
OVERLAP       = 0.2
BG_FRACTION   = 0.95
SIZE_FILTER   = False
MODEL         = "histoplus"

HERE       = Path(__file__).resolve().parent
RESULTS    = Path(os.environ.get("HP_RESULTS", HERE / "results"))
LOGS       = HERE / "logs"
SLIDE_DIRS = ([Path(d) for d in os.environ["HP_SLIDE_DIRS"].split(":")]
              if os.environ.get("HP_SLIDE_DIRS") else
              [Path(DATA_DIR + "/Histology-HE/HE_Test"),
               Path(DATA_DIR)])
ZARR_DIR   = Path(os.environ.get("HP_ZARR_DIR",
                                 DATA_DIR + "/Histology-HE/zarr"))

GATED_REPO = "Owkin-Bioptimus/histoplus"


def guard_environment() -> None:
    """Drop user-site packages from sys.path and cap BLAS threads; call before numpy and torch are imported."""
    sys.path[:] = [p for p in sys.path if ".local/lib" not in p]
    for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
              "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ.setdefault(v, "2")
    os.environ.setdefault("PYTORCH_ENABLE_MPS_FALLBACK", "1")


def resolve_device(requested: str | None = None) -> str:
    import torch
    if requested and requested != "auto":
        return requested
    if torch.cuda.is_available():
        return "cuda"
    if torch.backends.mps.is_available():
        return "mps"
    return "cpu"


def n_cpu() -> int:
    if hasattr(os, "sched_getaffinity"):
        return len(os.sched_getaffinity(0))
    return os.cpu_count() or 4


def find_slide(name_or_path: str) -> Path:
    """Accept a bare slide id, a filename, or a full path."""
    p = Path(name_or_path)
    if p.exists():
        return p
    for d in SLIDE_DIRS:
        for cand in (d / name_or_path, d / f"{name_or_path}.svs"):
            if cand.exists():
                return cand
        hits = sorted(d.glob(f"*{name_or_path}*.svs"))
        if hits:
            return hits[0]
    raise FileNotFoundError(f"no slide matching {name_or_path!r} in {SLIDE_DIRS}")


def list_slides() -> list[Path]:
    seen, out = set(), []
    for d in SLIDE_DIRS:
        for p in sorted(d.glob("*.svs")):
            if p.name not in seen:
                seen.add(p.name); out.append(p)
    return out


def zarr_store_for(slide: Path) -> Path:
    """Zarr store of a slide, outside the slide folder."""
    ZARR_DIR.mkdir(parents=True, exist_ok=True)
    return ZARR_DIR / f"{slide.stem}.zarr"


def check_model_access(model: str = MODEL) -> tuple[bool, str]:
    """Return (usable, message); the HistoPLUS weights are gated."""
    try:
        import lazyslide_models as lm
    except Exception as e:                                   # pragma: no cover
        return False, f"lazyslide_models not importable: {e}"
    if model not in lm.MODEL_REGISTRY:
        return False, f"{model!r} not in registry ({len(lm.MODEL_REGISTRY)} models)"
    try:
        lm.MODEL_REGISTRY[model]()
        return True, f"{model}: weights available"
    except Exception as e:
        txt = f"{type(e).__name__}: {e}"
        # lazyslide_models 0.0.4 reports a missing access right as a TypeError
        if "GatedRepoError" in txt or "response" in txt or "401" in txt:
            return False, (
                f"{model} is GATED on HuggingFace ({GATED_REPO}).\n"
                "    To unblock, once:\n"
                f"      1. request access at https://huggingface.co/{GATED_REPO}\n"
                "      2. create a token at https://huggingface.co/settings/tokens\n"
                "      3. hf auth login      (or export HF_TOKEN=hf_...)\n"
                "    Then re-run. Nothing else about this kit changes."
            )
        return False, txt


def copy_tile_spec(wsi, src_key: str, dst_key: str) -> None:
    """Register the tile spec under a new key (a subset of the tile table does not carry it)."""
    wsi.attrs["tile_spec"][dst_key] = wsi.attrs["tile_spec"][src_key]
    assert wsi.tile_spec(dst_key) is not None, f"tile_spec missing for {dst_key}"


def block_subset(wsi, tile_key: str, fraction: float, block: int = 8, seed: int = 0):
    """A random subset of contiguous block x block tile blocks covering `fraction` of the tiles."""
    import numpy as np, pandas as pd
    tiles = wsi[tile_key]
    if fraction >= 1.0:
        return tiles, 1.0
    b0 = tiles.iloc[0].geometry.bounds
    stride = (b0[2] - b0[0]) * (1 - OVERLAP)
    cen = tiles.geometry.centroid
    bx = np.floor(cen.x / (stride * block)).astype(int)
    by = np.floor(cen.y / (stride * block)).astype(int)
    bid = pd.Series([f"{a}_{b}" for a, b in zip(bx, by)], index=tiles.index)
    cnt = bid.value_counts()
    whole = cnt[cnt >= block ** 2 * 0.6].index.tolist()
    if not whole:
        whole = cnt.index.tolist()
    rng = np.random.default_rng(seed)
    sel, n = [], 0
    for b in rng.permutation(whole):
        sel.append(b); n += cnt[b]
        if n >= len(tiles) * fraction:
            break
    sub = tiles[bid.isin(sel).values].copy()
    sub.attrs = dict(tiles.attrs)
    return sub, len(sub) / len(tiles)


class Timer:
    def __init__(self, label): self.label = label
    def __enter__(self): self.t0 = time.time(); return self
    def __exit__(self, *a):
        self.dt = time.time() - self.t0
        print(f"    [{self.label}] {self.dt:.1f}s", flush=True)

# which model constructors take `magnification`
MODEL_TAKES_MAGNIFICATION = {"histoplus": True, "nulite": True,
                             "instanseg": False, "cellpose": False}


def seg_kwargs(model_name: str, **kw) -> dict:
    """Drop constructor arguments the model does not take."""
    if "magnification" in kw and not MODEL_TAKES_MAGNIFICATION.get(model_name, False):
        kw.pop("magnification")
        print(f"  [model] '{model_name}' takes no magnification kwarg -- dropped; "
              f"tiles are already at {MPP_TARGET} mpp so scale is unaffected")
    return kw


TILE_RULES = {
    "histoplus": ("tile_px % 14 == 0", lambda s: s % 14 == 0),
    "nulite":    ("tile_px % 32 == 0", lambda s: s % 32 == 0),
}


def valid_tile_sizes(model: str, lo: int = 224, hi: int = 1024) -> list[int]:
    rule = TILE_RULES.get(model)
    if rule is None:
        return []
    return [s for s in range(lo, hi + 1) if rule[1](s)]


def validate_tile_px(model: str, tile_px: int) -> None:
    """Stop with the nearest valid sizes when tile_px does not suit the model."""
    rule = TILE_RULES.get(model)
    if rule is None:
        return
    desc, ok = rule
    if ok(tile_px):
        return
    near = [s for s in valid_tile_sizes(model, tile_px - 40, tile_px + 40)]
    both = [s for s in near if all(f(s) for _, f in TILE_RULES.values())]
    raise SystemExit(
        f"\nINVALID tile_px={tile_px} for model {model!r}.\n"
        f"  constraint : {desc}\n"
        f"  nearest valid: {near[:8]}\n"
        + (f"  valid for BOTH histoplus and nulite: {both[:5]}\n" if both else "")
        + "  Pass --tile-px, but note that changing it deviates from the fixed\n"
          "  cohort config and would require re-running every slide.\n"
    )
