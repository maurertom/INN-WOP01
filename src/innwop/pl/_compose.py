"""The supplementary figures as pages: the panels the topic notebooks wrote, placed and lettered as the layout says."""

from __future__ import annotations

import json
import re
import warnings
from io import BytesIO
from pathlib import Path

import pandas as pd
import yaml

from .. import io
from ..colors import INK
from ._style import FS, PAGE, PANEL, PDF_META, apply_style, mm

PT = 72 / 25.4          # points per mm
PNG_DPI = 300
TOL_MM = 0.2            # a panel whose size differs more than this from its box is scaled into it
REF = re.compile(r"\{ref:([\w./-]+)\}")


def compose_supplement(layout=None, figures=None) -> pd.DataFrame:
    """Build the supplementary figures from `figures/supplement/supplement.yaml`; returns the missing panels."""
    from pypdf import PdfReader, PdfWriter

    spec = _load(layout)["figures"]
    chosen = list(spec) if figures is None else [f"S{str(f).upper().lstrip('S')}" for f in figures]
    unknown = [f for f in chosen if f not in spec]
    if unknown:
        raise KeyError(f"not in the layout: {unknown}")
    out = io.result("figures/supplement/legends.md").parent
    apply_style()
    where = {p["id"]: (fid, str(p["letter"])) for fid, f in spec.items() for p in f["panels"]}
    records, report = {}, []

    for fid in chosen:
        f = spec[fid]
        placed = [_placement(fid, f, p, records, out / "panels", report) for p in f["panels"]]
        _write_page(out / f"Figure_{fid}", f, placed)

    if figures is None:
        _write_legends(out / "legends.md", spec, records, where, report)
        writer = PdfWriter()
        for fid in spec:
            writer.append(PdfReader(out / f"Figure_{fid}.pdf"), outline_item=f"Figure {fid}")
        writer.add_metadata({"/Producer": "innwop"})
        with open(out / "Supplementary_Figures.pdf", "wb") as fh:
            writer.write(fh)

    report = pd.DataFrame(report, columns=["figure", "letter", "id", "problem"])
    n = sum(len(spec[fid]["panels"]) for fid in chosen)
    missing = int(report.problem.eq("not built").sum())
    print(f"supplement: {len(chosen)} figures, {n} panels, {missing} not built, "
          f"{len(report) - missing} other problem(s)")
    return report


def _load(layout) -> dict:
    if isinstance(layout, dict):
        return layout
    path = Path(layout) if layout is not None else io.repo_root() / "figures" / "supplement" / "supplement.yaml"
    return yaml.safe_load(path.read_text())


def _record(records, root, panel_id):
    """The panels.json entry of a panel id (`topic/name`), with the paths of its files; None if not built."""
    topic, _, name = panel_id.partition("/")
    if topic not in records:
        path = root / topic / "panels.json"
        records[topic] = json.loads(path.read_text())["panels"] if path.exists() else {}
    rec = records[topic].get(name)
    if rec is None:
        return None
    files = dict(pdf=root / topic / f"{rec['file']}.pdf", png=root / topic / f"{rec['file']}.png")
    # a panel being written may be missing or empty for a moment
    if not all(f.exists() and f.stat().st_size > 0 for f in files.values()):
        return None
    return rec | files


def _placement(fid, f, p, records, root, report):
    """Where and how one panel goes on the page: top-left on its box, cut or scaled to fit."""
    s = float(f.get("scale", 1.0))
    x, y, w, h = (float(v) for v in p["box"])
    item = dict(letter=str(p["letter"]), id=p["id"], box=(x, y, w, h), scale=s, rec=None, join=bool(p.get("join")))
    rec = _record(records, root, p["id"])
    if rec is None:
        report.append((fid, item["letter"], p["id"], "not built"))
        return item
    nw, nh = (float(v) for v in rec["size_mm"])
    ew, eh = (float(v) for v in p.get("size", (w / s, h / s)))
    show_h = h / s                                       # height of the panel that is shown, in panel mm
    ink_bottom = rec["ink_mm"][3] if rec.get("ink_mm") else 0.0
    if abs(nw - ew) <= TOL_MM and abs(nh - eh) <= TOL_MM:
        factor = s
    elif abs(nw - w / s) <= TOL_MM and nh > show_h and ink_bottom <= show_h:
        factor = s
        problem = f"drawn {nw:g} x {nh:g} mm, layout expects {ew:g} x {eh:g} mm; the empty band below is cut"
        report.append((fid, item["letter"], p["id"], problem))
    else:
        factor = min(w / nw, h / nh)
        show_h = nh
        problem = f"drawn {nw:g} x {nh:g} mm, box {w:g} x {h:g} mm: scaled to {100 * factor:.0f}%"
        report.append((fid, item["letter"], p["id"], problem))
        warnings.warn(f"Figure {fid}{item['letter']}: {problem}", stacklevel=3)
    if factor == s and ink_bottom > show_h + 0.05:
        problem = f"content reaches {ink_bottom:g} mm, the box shows {show_h:.2f} mm: the lowest part is cut"
        report.append((fid, item["letter"], p["id"], problem))
    item.update(rec=rec, factor=factor, clip=(nw, min(nh, show_h)))
    return item


def _overlay(fig, W, H, items):
    """Panel letters, and a gray box with its id for every panel that is not built yet.

    A panel joined to the letter before it (`join: true` in the layout) gets no letter of its own.
    """
    from matplotlib.patches import Rectangle

    for it in items:
        x, y, w, h = it["box"]
        s = it["scale"]
        if it["rec"] is None:
            fig.add_artist(Rectangle((x / W, 1 - (y + h) / H), w / W, h / H, transform=fig.transFigure,
                                     facecolor=INK.grid, edgecolor=INK.hair, lw=0.5))
            fig.text((x + w / 2) / W, 1 - (y + h / 2) / H, it["id"], fontsize=FS.small, color=INK.mid,
                     ha="center", va="center")
        if it["join"] or not it["letter"]:
            continue
        fig.text((x + 0.2 * s) / W, 1 - (y + PANEL.base_mm * s) / H, it["letter"], fontsize=FS.letter * s,
                 fontweight="bold", color=INK.text, ha="left", va="baseline")


def _write_page(stem: Path, f, items):
    """Figure_S<n>.pdf: blank page, panel PDFs at their boxes, letters on top; Figure_S<n>.png at 300 dpi."""
    from matplotlib.figure import Figure
    from PIL import Image
    from pypdf import PageObject, PdfReader, PdfWriter, Transformation
    from pypdf.generic import RectangleObject

    W, H = PAGE.width_mm, float(f["height_mm"])
    page = PageObject.create_blank_page(width=W * PT, height=H * PT)
    for it in items:
        if it["rec"] is None:
            continue
        x, y, _, _ = it["box"]
        src = PdfReader(it["rec"]["pdf"]).pages[0]
        ph = float(src.mediabox.height)
        cw, ch = it["clip"]
        # PDF y runs upward: keep the top ch mm of the panel
        src.mediabox = src.cropbox = RectangleObject([0, ph - ch * PT, cw * PT, ph])
        k = it["factor"]
        page.merge_transformed_page(src, Transformation().scale(k).translate(x * PT, (H - y) * PT - k * ph))

    # a bare Figure keeps its exact size
    fig = Figure(figsize=(mm(W), mm(H)))
    _overlay(fig, W, H, items)
    buf = BytesIO()
    fig.savefig(buf, format="pdf", transparent=True, metadata=PDF_META)
    page.merge_page(PdfReader(buf).pages[0])
    writer = PdfWriter()
    writer.add_page(page)
    writer.add_metadata({"/Producer": "innwop"})
    with open(stem.with_suffix(".pdf"), "wb") as fh:
        writer.write(fh)

    # the picture: panel PNGs resampled onto a white page, the same letters drawn over it
    buf = BytesIO()
    fig.savefig(buf, format="png", dpi=PNG_DPI, transparent=True)
    letters = Image.open(buf).convert("RGBA")
    canvas = Image.new("RGBA", letters.size, "white")
    px = letters.size[0] / W
    for it in items:
        if it["rec"] is None:
            continue
        x, y, _, _ = it["box"]
        cw, ch = it["clip"]
        img = Image.open(it["rec"]["png"]).convert("RGBA")
        per_mm = img.size[0] / float(it["rec"]["size_mm"][0])
        img = img.crop((0, 0, round(cw * per_mm), round(ch * per_mm)))
        k = it["factor"]
        size = (max(1, round(cw * k * px)), max(1, round(ch * k * px)))
        canvas.alpha_composite(img.resize(size, Image.LANCZOS), (round(x * px), round(y * px)))
    canvas.alpha_composite(letters)
    canvas.convert("RGB").save(stem.with_suffix(".png"), dpi=(PNG_DPI, PNG_DPI))


def _write_legends(path: Path, spec, records, where, report):
    """legends.md: per figure the title line, the panel paragraphs under their final letters, the closing.

    A joined panel adds its text to the paragraph of the letter before it. A panel without a letter writes its text
    as a plain paragraph, and nothing if it has none. `related_to` is a figure number or a name ("STAR Methods").
    """
    def resolve(text, fid, letter, panel_id):
        def one(m):
            if m.group(1) not in where:
                report.append((fid, letter, panel_id, f"legend refers to {m.group(1)}, which is on no page"))
                return m.group(0)
            other, other_letter = where[m.group(1)]
            return other_letter if other == fid else f"Figure {other}{other_letter}"
        return REF.sub(one, text)

    lines = ["# Supplementary figure legends", ""]
    root = path.parent / "panels"
    for fid, f in spec.items():
        related = str(f["related_to"])
        if related[:1].isdigit():
            related = f"Figure {related}"
        lines += [f"## Figure {fid}. {f['title']}, related to {related}", ""]
        paragraph_of_letter = {}
        for p in f["panels"]:
            letter = str(p["letter"])
            rec = _record(records, root, p["id"])
            text = (rec or {}).get("legend", "")
            if rec is not None and not text and letter and not p.get("join"):
                report.append((fid, letter, p["id"], "no legend paragraph"))
            if text:
                text = resolve(text, fid, letter, p["id"])
            elif rec is None:
                text = f"Not built yet: {p['id']}."
            if p.get("join"):
                if letter not in paragraph_of_letter:
                    report.append((fid, letter, p["id"], "joined to a letter that has no panel before it"))
                elif text:
                    index = paragraph_of_letter[letter]
                    lines[index] = f"{lines[index]} {text}"
                continue
            if not letter:
                if text:
                    lines += [text, ""]
                continue
            paragraph_of_letter[letter] = len(lines)
            lines += [f"({letter}) {text}", ""]
        closing = " ".join(str(f.get("closing") or "").split())
        if closing:
            lines += [resolve(closing, fid, "", ""), ""]
        if float(f.get("scale", 1.0)) < 1:
            lines += [f"The page is reproduced at {round(100 * float(f['scale']))}% of its drawn size.", ""]
    path.write_text("\n".join(lines))
