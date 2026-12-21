"""Whole-slide TIAToolbox run (KongNet or HoVer-Net) writing an AnnotationStore; a finished slide is skipped."""
import argparse, time, warnings, logging, sys
from pathlib import Path
warnings.filterwarnings("ignore"); logging.getLogger("tiatoolbox").setLevel(logging.ERROR)
import numpy as np, torch

DATA_DIR = "/path/to/data"

ap = argparse.ArgumentParser()
ap.add_argument("--slide", required=True)
ap.add_argument("--model", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--batch", type=int, default=32)
ap.add_argument("--workers", type=int, default=8)
a = ap.parse_args()

dev = "cuda" if torch.cuda.is_available() else ("mps" if torch.backends.mps.is_available() else "cpu")
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
# resolve a bare slide name
assert a.slide, "--slide is empty (sbatch needs --export=ALL,SLIDE=...,MODEL=...)"
assert a.model, "--model is empty (sbatch needs --export=ALL,SLIDE=...,MODEL=...)"
_p = Path(a.slide)
if not _p.exists():
    _cand = Path(DATA_DIR + "/tiabench/slides") / (_p.name if _p.suffix else _p.name + ".svs")
    assert _cand.exists(), f"slide not found as {_p} nor {_cand}"
    a.slide = str(_cand)
print(f"  slide resolved -> {a.slide}", flush=True)
stem = Path(a.slide).stem
tag = out / f"{stem}__{a.model}"
if (tag).exists() and any(tag.iterdir()):
    print(f"SKIP {stem} / {a.model}: {tag} already populated"); sys.exit(0)

if a.model.lower().startswith("hovernet"):
    from tiatoolbox.models.engine.nucleus_instance_segmentor import NucleusInstanceSegmentor as E
else:
    from tiatoolbox.models.engine.nucleus_detector import NucleusDetector as E

print(f"START {stem} | {a.model} | device={dev} | batch={a.batch} workers={a.workers}", flush=True)
if dev == "cuda":
    print("  gpu:", torch.cuda.get_device_name(0), flush=True)
t0 = time.time()
eng = E(a.model, batch_size=a.batch, num_workers=a.workers, device=dev, verbose=False)
res = eng.run([a.slide], patch_mode=False, save_dir=str(tag),
              output_type="annotationstore", overwrite=True)
dt = time.time() - t0
print(f"DONE  {stem} | {a.model} | {dt/60:.1f} min | -> {res}", flush=True)
