"""Checks on a drawn canvas: type size, text off the canvas, overlapping text, the fonts of the saved PDF."""

from __future__ import annotations

import hashlib
import math
import re
from pathlib import Path

import matplotlib as mpl
import numpy as np

from ._style import FONT


def _bb(fig, a):
    r = fig.canvas.get_renderer()
    if isinstance(a, mpl.text.Annotation):
        a.update_positions(r)
        return mpl.text.Text.get_window_extent(a, r)
    return a.get_window_extent(r)


def overlaps(fig, artists, *, pad_px=0.0):
    """Pairs of text artists whose rendered boxes intersect, e.g. the gene names of a volcano plot."""
    fig.canvas.draw()
    bb = [(a, _bb(fig, a)) for a in artists]
    out = []
    for i in range(len(bb)):
        for j in range(i + 1, len(bb)):
            a, b = bb[i][1], bb[j][1]
            if a.x0 < b.x1 + pad_px and b.x0 < a.x1 + pad_px and a.y0 < b.y1 + pad_px and b.y0 < a.y1 + pad_px:
                out.append((bb[i][0].get_text(), bb[j][0].get_text()))
    return out


def outside(fig, ax, artists):
    """Text artists that leave the axes rectangle."""
    fig.canvas.draw()
    box = _bb(fig, ax)
    return [a.get_text() for a in artists
            if (lambda b: b.x0 < box.x0 or b.x1 > box.x1 or b.y0 < box.y0 or b.y1 > box.y1)(_bb(fig, a))]


def all_texts(fig):
    """Every text that is actually drawn (tick labels outside the view limits are not)."""
    hidden = set()
    for ax in fig.axes:
        if not ax.axison:
            for axis in (ax.xaxis, ax.yaxis):
                for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                    hidden.update((id(tick.label1), id(tick.label2)))
                hidden.add(id(axis.label)), hidden.add(id(axis.offsetText))
            continue
        for axis in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis.get_view_interval())
            eps = 1e-9 * max(1.0, abs(hi - lo))
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                if not (lo - eps <= tick.get_loc() <= hi + eps) or not tick.label1.get_visible():
                    hidden.update((id(tick.label1), id(tick.label2)))
                if not tick.label2.get_visible():
                    hidden.add(id(tick.label2))
    return [t for t in fig.findobj(mpl.text.Text)
            if t.get_text().strip() and t.get_visible() and id(t) not in hidden]


def _quad(fig, t):
    """Corners (display px) of the rectangle a text occupies; exact also for rotated tick labels."""
    rot = float(t.get_rotation()) % 360
    if rot in (0.0, 90.0, 180.0, 270.0) or t.get_rotation_mode() != "anchor":
        b = _bb(fig, t)
        return np.array([[b.x0, b.y0], [b.x1, b.y0], [b.x1, b.y1], [b.x0, b.y1]])
    t.set_rotation(0)
    b = _bb(fig, t)
    t.set_rotation(rot)
    ax_, ay_ = t.get_transform().transform(t.get_unitless_position())
    c, s_ = math.cos(math.radians(rot)), math.sin(math.radians(rot))
    pts = np.array([[b.x0, b.y0], [b.x1, b.y0], [b.x1, b.y1], [b.x0, b.y1]]) - (ax_, ay_)
    return pts @ np.array([[c, s_], [-s_, c]]) + (ax_, ay_)


def _sat(a, b, tol):
    """True when two convex quadrilaterals overlap by more than `tol` px (separating-axis test)."""
    for poly in (a, b):
        for i in range(4):
            e = poly[(i + 1) % 4] - poly[i]
            n = np.array([-e[1], e[0]])
            ln = np.hypot(*n)
            if ln == 0:
                continue
            n = n / ln
            pa, pb = a @ n, b @ n
            if pa.max() < pb.min() + tol or pb.max() < pa.min() + tol:
                return False
    return True


def audit(fig, *, tol_px=0.5):
    """Smallest text size, text off the canvas, overlapping pairs: (min_size, sizes, off_canvas, overlapping)."""
    fig.canvas.draw()
    tx = all_texts(fig)
    if not tx:
        return None, {}, [], []
    sizes = {}
    for t in tx:
        sizes.setdefault(round(t.get_fontsize(), 2), []).append(t.get_text())
    fw, fh = fig.bbox.width, fig.bbox.height
    k = 25.4 / fig.dpi
    quads = [(t, _quad(fig, t)) for t in tx]
    off = [(t.get_text(), f"x {q[:, 0].min() * k:.1f}..{q[:, 0].max() * k:.1f} of {fw * k:.1f} mm, "
                          f"y {q[:, 1].min() * k:.1f}..{q[:, 1].max() * k:.1f} of {fh * k:.1f} mm")
           for t, q in quads
           if q[:, 0].min() < -tol_px or q[:, 1].min() < -tol_px or q[:, 0].max() > fw + tol_px
           or q[:, 1].max() > fh + tol_px]
    lo = np.array([q.min(0) for _, q in quads])
    hi = np.array([q.max(0) for _, q in quads])
    ov = []
    for i in range(len(quads)):
        near = np.flatnonzero((lo[i + 1:, 0] < hi[i, 0]) & (hi[i + 1:, 0] > lo[i, 0])
                              & (lo[i + 1:, 1] < hi[i, 1]) & (hi[i + 1:, 1] > lo[i, 1])) + i + 1
        for j in near:
            if _sat(quads[i][1], quads[j][1], tol_px):
                ov.append((quads[i][0].get_text(), quads[j][0].get_text()))
    return min(sizes), sizes, off, ov


def check_pdf(path: Path, w_mm: float, h_mm: float, *, has_text: bool = True):
    """Fonts of a saved PDF and its problems (page size, embedding, other fonts): (fonts, problems)."""
    raw = Path(path).read_bytes()
    m = re.search(rb"/MediaBox\s*\[\s*0\s+0\s+([\d.]+)\s+([\d.]+)\s*\]", raw)
    pw, ph = float(m.group(1)) / 72 * 25.4, float(m.group(2)) / 72 * 25.4
    fonts = sorted({f.decode().split("+")[-1] for f in re.findall(rb"/BaseFont\s*/([A-Za-z0-9+,\-]+)", raw)})
    problems = []
    if abs(pw - w_mm) >= 0.05 or abs(ph - h_mm) >= 0.05:
        problems.append(f"PDF is {pw:.2f} x {ph:.2f} mm, wanted {w_mm:g} x {h_mm:g}")
    if b"/Type3" in raw:
        problems.append("a Type 3 font is embedded")
    if has_text:
        if b"/FontFile2" not in raw:
            problems.append("text is not embedded as TrueType")
        other = [f for f in fonts if not f.startswith(FONT.replace(" ", ""))]   # "Liberation Sans" is LiberationSans
        if other:
            problems.append(f"fonts other than {FONT}: {other}")
    return fonts, problems


def ink_extent(fig, *, dpi=150):
    """[left, top, right, bottom] in mm of everything drawn on a canvas, from its top-left corner."""
    old = fig.dpi
    fig.set_dpi(dpi)
    fig.canvas.draw()
    ink = (np.asarray(fig.canvas.buffer_rgba())[..., :3] < 250).any(axis=2)
    fig.set_dpi(old)
    rows, cols = np.flatnonzero(ink.any(axis=1)), np.flatnonzero(ink.any(axis=0))
    if not len(rows):
        return None
    k = 25.4 / dpi
    return [round(float(v), 2) for v in (cols[0] * k, rows[0] * k, (cols[-1] + 1) * k, (rows[-1] + 1) * k)]


def sha256(path: Path, n: int = 16) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()[:n]


# "(A) ", and one paragraph for several panels: "(C and J) ", "(A, B, and C) "
PANEL_START = re.compile(r"\(([A-Z](?:(?:, and |, | and )[A-Z])*)\) ")


def read_legend(path: Path):
    """`# title`, one `(A) ...` paragraph per panel, optional closing paragraphs -> (title, {letter: text}, tail).

    A paragraph for several panels ("(C and J) ...") is the text of each letter it names, in the order of the text.
    """
    txt = Path(path).read_text()
    head = re.search(r"^# (.+)$", txt, re.M).group(1).strip()
    paras = [" ".join(p.split()) for p in re.split(r"\n\s*\n", txt) if p.strip() and not p.lstrip().startswith("#")]
    per = {}
    tail = []
    for paragraph in paras:
        match = PANEL_START.match(paragraph)
        if match is None:
            tail.append(paragraph)
            continue
        for letter in re.findall(r"[A-Z]", match.group(1)):
            per[letter] = paragraph
    return head, per, tail
