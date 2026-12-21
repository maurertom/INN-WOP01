"""Plots built from the shared marks: box plots with brackets, lollipops, volcanoes, maps of cells."""

from __future__ import annotations

import matplotlib as mpl
import numpy as np

from ..colors import COLORS, INK, LABELS, colormap
from ..stats import fmt_p, minus, pval, stars
from ._marks import boxes, bracket, points, ref_line
from ._style import D, FS, HEAD, LW, MARK, TICK, house_style

PT_MM = 25.4 / 72                 # one point in millimeters
BOX_TOP = HEAD + 0.6              # panel top to the axes of a box plot
BOX_FOOT = 6.3                    # under the axes: the n row and one line of names
BOX_RIGHT = 0.8                   # axes to the right edge of the panel
NAME_LINE = 2.3                   # one more line of a group name under a box plot


def top_ticks(lo, hi, nbins=4):
    """Round tick values that cover lo..hi and stay inside it."""
    tk = mpl.ticker.MaxNLocator(nbins=nbins, steps=[1, 2, 2.5, 5, 10]).tick_values(lo, hi)
    return tk[(tk >= lo - 1e-9) & (tk <= hi + 1e-9)]


def ylabel(ax, text, *, pad=None):
    ax.set_ylabel(text, fontsize=FS.label, linespacing=1.05, **({} if pad is None else {"labelpad": pad}))


def axis_name(P, left, axes_bottom, text):
    """The name of the x axis, set left of its tick labels (saves the line under them)."""
    P.text(left - 1.2, axes_bottom + 2.95, text, ha="right", fontsize=FS.small)


def at_mm(ax, left, top, aw, ah, x, y):
    """Panel millimeters (left, top) of a data point of an axes placed at (left, top) with size aw x ah mm."""
    (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
    return left + (x - x0) / (x1 - x0) * aw, top + (y1 - y) / (y1 - y0) * ah


def pt_units(ax, aw):
    """Data units of one point on a UMAP axes that is aw mm wide (equal aspect)."""
    return PT_MM * float(np.diff(ax.get_xlim())[0]) / aw


def spread(pos, gap, lo, hi):
    """Move positions apart to at least `gap`, keeping their order and the upper end of the range lo..hi."""
    pos = np.asarray(pos, float)
    order = np.argsort(pos)
    out = pos[order].copy()
    for i in range(1, len(out)):
        out[i] = max(out[i], out[i - 1] + gap)
    if out[-1] > hi:
        out[-1] = hi
        for i in range(len(out) - 2, -1, -1):
            out[i] = min(out[i], out[i + 1] - gap)
    res = np.empty_like(out)
    res[order] = out
    return res


def pbracket(ax, x0, x1, yf, label, tick=0.03):
    """A comparison bracket at the axes fraction `yf` (x in data units) with a number above it, in neutral ink."""
    tr = ax.get_xaxis_transform()
    ax.plot([x0, x0, x1, x1], [yf - tick, yf, yf, yf - tick], transform=tr, color=INK.axis, lw=LW.axis, clip_on=False,
            zorder=4)
    return ax.text((x0 + x1) / 2, yf + 0.012, label, transform=tr, ha="center", va="bottom", fontsize=FS.small,
                   color=INK.text, clip_on=False, zorder=4)


def row_box(ax, row, ncol):
    """Outline one row of a heat map or dot plot whose y axis runs downward (row `row` spans y in [row, row + 1])."""
    return ax.add_patch(mpl.patches.Rectangle((0, row), ncol, 1, fill=False, edgecolor=INK.text, linewidth=LW.median,
                                              clip_on=False, zorder=5))


def to_print(img, width_mm, dpi=600):
    """Resample a raster (an image or its path) to `dpi` at its placed width."""
    from PIL import Image

    img = img if isinstance(img, Image.Image) else Image.open(img)
    w = int(round(width_mm / 25.4 * dpi))
    if w >= img.width:
        return np.asarray(img.convert("RGB"))
    return np.asarray(img.convert("RGB").resize((w, int(round(img.height * w / img.width))), Image.LANCZOS))


def rgba_of(codes, colors):
    """Integer codes to RGBA rows, through a look-up table of the category colors."""
    return np.array([mpl.colors.to_rgba(c) for c in colors])[np.asarray(codes)]


def draw_order(labels, *, rare_on_top=False, seed=0):
    """Random drawing order, so that no state hides another; optionally the rarest states last."""
    import pandas as pd

    idx = np.random.default_rng(seed).permutation(len(labels))
    if rare_on_top:
        freq = pd.Series(labels).value_counts()
        idx = idx[np.argsort(-freq.reindex(np.asarray(labels)[idx]).to_numpy(), kind="stable")]
    return idx


def scatter_cells(ax, x, y, rgba, s, *, seed=0):
    """Cells as rasterized dots, drawn in random order so that no category paints last."""
    order = np.random.default_rng(seed).permutation(len(x))
    ax.scatter(np.asarray(x)[order], np.asarray(y)[order], s=s, c=np.asarray(rgba)[order], marker="o", linewidths=0,
               rasterized=True, zorder=2)


def feature(ax, x, y, v, vmax, s, *, zero=None, cmap=None):
    """Cells colored by expression, highest drawn last; with `zero`, cells without a count first and smaller."""
    if zero is not None:
        z = v <= 0
        ax.scatter(x[z], y[z], s=s * 0.25, c=zero, linewidths=0, rasterized=True, zorder=1)
        x, y, v = x[~z], y[~z], v[~z]
    o = np.argsort(v, kind="stable")
    ax.scatter(x[o], y[o], c=v[o], s=s, cmap=colormap("expression") if cmap is None else cmap, vmin=0, vmax=vmax,
               linewidths=0, rasterized=True, zorder=2)


def densest(x, y, mask, bins=120, sigma=1.5):
    """The densest point of a group of cells on a map (a median can land in a neighbor)."""
    from scipy.ndimage import gaussian_filter

    H, xe, ye = np.histogram2d(x[mask], y[mask], bins=bins, range=[[x.min(), x.max()], [y.min(), y.max()]])
    H = gaussian_filter(H, sigma)
    i, j = np.unravel_index(np.argmax(H), H.shape)
    return (xe[i] + xe[i + 1]) / 2, (ye[j] + ye[j + 1]) / 2


def density_outline(x, y, mask, frac=0.80, bins=200, sigma=2.0):
    """The contour that encloses `frac` of the masked cells (density-ranked); drawn with `draw_outline`."""
    from scipy.ndimage import gaussian_filter

    H, xe, ye = np.histogram2d(x[mask], y[mask], bins=bins, range=[[x.min(), x.max()], [y.min(), y.max()]])
    H = gaussian_filter(H, sigma)
    flat = np.sort(H.ravel())[::-1]
    level = flat[np.searchsorted(np.cumsum(flat), frac * flat.sum())]
    return (xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2, H.T, level


def draw_outline(ax, o, color):
    """Draw an outline of `density_outline` as a dashed line."""
    ax.contour(o[0], o[1], o[2], levels=[o[3]], colors=[color], linewidths=LW.axis * 1.3,
               linestyles=[(0, (2.2, 1.4))], zorder=4)


def arm_boxes(ax, naive, treated, *, pos=(0.0, 1.0), seed=0, **kw):
    """`boxes` for the two arms in the arm colors, one point per patient."""
    return boxes(ax, [np.asarray(naive, float), np.asarray(treated, float)], list(pos), list(COLORS.arm.values()),
                 rng=np.random.default_rng(seed), **kw)


def ranked_boxes(ax, data, colors, *, seed=1, width=0.66, jitter=0.2):
    """One narrow box per cell state, every patient a small point."""
    boxes(ax, data, list(range(len(data))), colors, rng=np.random.default_rng(seed), width=width, jitter=jitter,
          s=MARK.point_size * 0.35)
    ax.set_xlim(-0.7, len(data) - 0.3)


def box_ticks(vals, lo=None, nbins=4):
    """(lo, dmax, ticks) of a box plot: the ticks cover the data, not the room kept for the brackets."""
    allv = np.concatenate([np.asarray(v, float) for v in vals])
    dmin, dmax = float(allv.min()), float(allv.max())
    lo = min(0.0, dmin) if lo is None else lo
    tk = mpl.ticker.MaxNLocator(nbins=nbins, steps=[1, 2, 2.5, 5, 10]).tick_values(lo, dmax)
    return lo, dmax, tk[(tk >= lo - 1e-9) & (tk <= dmax + 1e-9)]


def box_margin(P, vals, *, lo=None, nbins=4, lines=1, label=True):
    """(mm from the outer edge of the y label to the axes, mm from the axes to the label's inner edge)."""
    tk = box_ticks(vals, lo, nbins)[2]
    wide = max(P.text_width_mm(minus(f"{v:g}"), FS.tick) for v in tk)
    inner = (TICK.length_pt + TICK.pad_pt) * PT_MM + wide + 0.5
    return (inner + lines * 2.75 + 0.3 if label else inner + 0.3), inner


def p_pairs(tests, muted=(), *, alpha=0.05, dagger="\u2009†", style=None):
    """Bracket entries (i, j, label, sig, muted) for `box_axes` from {(i, j): p}; sig is unadjusted p < alpha.

    The label is the stars of p ("ns" from 0.05) in the main figures and the p value in the supplement.
    """
    main = house_style(style) == "main"
    entries = []
    for (i, j), p in tests.items():
        if main:
            label = stars(p)
        else:
            label = fmt_p(p)
        if (i, j) in muted:
            label = label + dagger
        if main:
            significant = bool(p < alpha)
        else:
            significant = p < alpha
        entries.append((i, j, label, significant, (i, j) in muted))
    return entries


def box_axes(P, left, top, w, h, vals, colors, *, pairs, ylabel=None, names=None, lo=None, nbins=4, step=3.3,
             pad=1.3, seed=0, n_row=True, draw=None, ylabel_mm=None, flank_gap=0.6, s=None, style=None):
    """Boxes with every patient as a point, brackets above in millimeters, n and group names below the axis.

    Main figures: stars centered on their brackets, a tick under every group, a group name may run over two lines.
    Supplement: the two neighbor labels of three groups flank the middle, no ticks.
    """
    main = house_style(style) == "main"
    ax = P.ax(left, top, w, h)
    k = len(vals)
    # fewer than three patients: no box, and no points without `draw`
    boxes(ax, [v if len(v) >= 3 else [] for v in vals], list(range(k)), colors, rng=np.random.default_rng(seed),
          s=0 if draw else s)
    if draw:
        for g, v in enumerate(vals):
            draw(ax, g, np.asarray(v, float))
    lo, dmax, tk = box_ticks(vals, lo, nbins)
    lo_ax = lo - 0.05 * (dmax - lo)
    have = {(i, j) for i, j, *_ in pairs}
    flank = k == 3 and {(0, 1), (1, 2)} <= have
    level = {(0, 1): 0, (1, 2): 0, (0, 2): 1} if flank else {(i, j): n for n, (i, j, *_) in enumerate(pairs)}
    need = pad + step * max(level[p] for p in have) + 3.2          # mm taken by the brackets and their labels
    span = (dmax - lo_ax) / (1 - need / h)
    dpm = span / h                                                 # data units per millimeter
    ax.set_ylim(lo_ax, lo_ax + span)
    ax.set_yticks(tk)
    ax.set_yticklabels([minus(f"{v:g}") for v in tk])
    ax.spines["left"].set_bounds(tk[0], tk[-1])
    slot = w / k                                                   # mm per group
    width = {(i, j): P.text_width_mm(label, FS.small, "bold" if (sig and not muted) else "normal")
             for i, j, label, sig, muted in pairs}
    shift = max(0.0, w / 2 + flank_gap + width.get((1, 2), 0.0) - (w + 0.6)) if flank else 0.0
    for i, j, label, sig, muted in pairs:
        yb = dmax + (pad + step * level[(i, j)]) * dpm
        t = bracket(ax, i + 0.07, j - 0.07, yb + 0.55 * dpm, label, drop=0.55 / h, sig=bool(sig), muted=muted,
                    style=style)
        if main:
            continue
        if flank and (i, j) == (0, 1):                             # the two neighbor labels flank the middle
            t.set_x((w / 2 - flank_gap - shift) / slot - 0.5), t.set_ha("right")
        elif flank and (i, j) == (1, 2):
            t.set_x((w / 2 + flank_gap - shift) / slot - 0.5), t.set_ha("left")
    ax.set_xlim(-0.5, k - 0.5)
    if main:
        ax.set_xticks(range(k))
        ax.set_xticklabels([])
    else:
        ax.set_xticks([])
    tr = ax.get_xaxis_transform()
    y_names = -1.0 / h
    if n_row:
        ax.text(-0.5, -1.0 / h, "n = ", transform=tr, ha="right", va="top", fontsize=FS.small, color=INK.mid)
        for g, v in enumerate(vals):
            ax.text(g, -1.0 / h, str(len(v)), transform=tr, ha="center", va="top", fontsize=FS.small, color=INK.mid)
        y_names = -3.6 / h
    if names and main:
        wn = [max(P.text_width_mm(line, FS.tick) for line in name.split("\n")) for name in names]
        # the first name may move left, under the tick labels, until it stands 0.6 mm clear of the second
        if k > 1:
            nudge = max(0.0, (wn[0] + wn[1]) / 2 + 0.6 - slot)
        else:
            nudge = 0.0
        neighbors_apart = all(slot - (wn[g] + wn[g + 1]) / 2 >= 0.6 for g in range(1, k - 1))
        flat = nudge <= slot / 4 and neighbors_apart
        for g, name in enumerate(names):
            if flat:
                x = g
                if g == 0:
                    x = g - nudge / slot
                ax.text(x, y_names, name, transform=tr, ha="center", va="top", fontsize=FS.tick, linespacing=1.0)
            else:
                ax.text(g + 0.26, y_names - 0.5 / h, name, transform=tr, ha="right", va="top", rotation=35,
                        rotation_mode="anchor", fontsize=FS.tick)
    elif names:
        wn = [P.text_width_mm(name, FS.tick) for name in names]
        flat = all(slot - (wn[g] + wn[g + 1]) / 2 >= 0.6 for g in range(k - 1))   # neighbors stay apart
        for g, name in enumerate(names):
            if flat:
                ax.text(g, y_names, name, transform=tr, ha="center", va="top", fontsize=FS.tick)
            else:
                ax.text(g + 0.26, y_names - 0.5 / h, name, transform=tr, ha="right", va="top", rotation=35,
                        rotation_mode="anchor", fontsize=FS.tick)
    if ylabel:
        # centered where it fits under the brackets, else lowered
        length = max(P.text_width_mm(line, FS.label) for line in ylabel.split("\n"))
        yc = max(length / 2 - 1.5, min(h / 2, h - need + pad - length / 2)) / h
        ax.set_ylabel(ylabel, fontsize=FS.label, linespacing=1.05)
        if ylabel_mm is not None:                                  # the label's inner edge, mm left of the axes
            ax.yaxis.set_label_coords(-ylabel_mm / w, yc)
        else:
            ax.yaxis.label.set_y(yc)
    return ax


def box_panel(P, vals, colors, *, x0=0.0, x1=None, top=None, h=None, lo=None, nbins=4, ylabel=None, **kw):
    """A box plot filling the panel from x0 (outer edge of its y label) to x1 and from `top` to the row foot."""
    x1 = P.w - BOX_RIGHT if x1 is None else x1
    top = BOX_TOP if top is None else top
    if h is None:
        # a group name written on two lines takes one more line under the axes
        extra_lines = 0
        for name in kw.get("names") or []:
            extra_lines = max(extra_lines, name.count("\n"))
        h = P.h - top - BOX_FOOT - extra_lines * NAME_LINE
    margin, inner = box_margin(P, vals, lo=lo, nbins=nbins, lines=1 + (ylabel or "").count("\n"), label=bool(ylabel))
    return box_axes(P, x0 + margin, top, x1 - x0 - margin, h, vals, colors, lo=lo, nbins=nbins, ylabel=ylabel,
                    ylabel_mm=inner, **kw)


def grouped_boxes(P, left, top, w, h, D, S, items, *, ylabel=None, dx=0.27, width=0.215, xs=None, pad=0.55,
                  floor=None, yticks=None, fmt=None, seed=0, s=None, groups=None, group="response_coarse",
                  colors=None, rotate=0, tick_fs=None, levels=None, nticks=4, bracket_mm=2.9, style=None):
    """One cluster of boxes per readout (D one row per patient) with every pairwise bracket of `S` above it.

    Main figures: significant stars bold, "ns" and its bracket gray, a tick under every named category.
    """
    main = house_style(style) == "main"
    ax = P.ax(left, top, w, h)
    xs = list(range(len(items))) if xs is None else xs
    colors = COLORS.response if colors is None else colors
    groups = list(COLORS.response) if groups is None else groups
    cols = [c for c, _ in items]
    k = len(groups)
    combos = [(a, b) for d in range(1, k) for a in range(k - d) for b in [a + d]]      # shortest spans lowest
    nlev = (len(combos) if k == 3 else 1) if levels is None else levels
    hi = max(float(D[c].max()) for c in cols)
    lo = min(float(D[c].min()) for c in cols) if floor is None else floor
    unit = (hi - lo) / (h - nlev * bracket_mm - 2.2)             # data units per millimeter
    ax.set_ylim(lo - 0.9 * unit, hi + (nlev * bracket_mm + 1.3) * unit)
    rng = np.random.default_rng(seed)
    off = (k - 1) / 2
    for x0, (col, _) in zip(xs, items):
        vals = [D.loc[D[group] == g, col].dropna().to_numpy() for g in groups]
        boxes(ax, vals, [x0 + (j - off) * dx for j in range(k)], [colors[g] for g in groups], rng=rng,
              width=width, jitter=0.055, s=MARK.point_size * 0.62 if s is None else s)
        for j, (a, b) in enumerate(combos):
            y = hi + (1.0 + (j // 2 if levels == 2 else j) * bracket_mm) * unit
            x1, x2 = x0 + (a - off) * dx, x0 + (b - off) * dx
            if levels == 2 and j < 2:                                       # two short brackets on one level
                x1, x2 = x1 + 0.1 * dx, x2 - 0.1 * dx
            lab = stars(pval(S, col, groups[a], groups[b]))
            star = lab != "ns"
            line_color, text_color, weight = INK.axis, INK.text, "normal"
            line_width = LW.axis
            if main and star:
                weight = "bold"
            if main and not star:
                line_color, text_color = INK.ns_line, INK.soft
                line_width = LW.ns
            ax.plot([x1, x2], [y, y], color=line_color, lw=line_width, clip_on=False, zorder=4)
            ax.text((x1 + x2) / 2, y + (0.05 if star else 0.25) * unit, lab, ha="center",
                    va="center_baseline" if star else "bottom", fontsize=FS.star if star else FS.small,
                    color=text_color, fontweight=weight, clip_on=False, zorder=4)
    tick_size = FS.tick if tick_fs is None else tick_fs
    if main:
        named = any(lab for _, lab in items)
        if named:
            ax.set_xticks(xs)
            ax.set_xticklabels([lab for _, lab in items], rotation=rotate, ha="right" if rotate else "center",
                               rotation_mode="anchor" if rotate else None)
        else:
            ax.set_xticks([])
        ax.tick_params(axis="x", pad=2.0, labelsize=tick_size)
    else:
        ax.set_xticks(xs)
        ax.set_xticklabels([lab for _, lab in items], rotation=rotate, ha="right" if rotate else "center",
                           rotation_mode="anchor" if rotate else None)
        ax.tick_params(axis="x", length=0, pad=2.0, labelsize=tick_size)
    ax.set_xlim(xs[0] - pad, xs[-1] + pad)
    if yticks is None:
        yticks = mpl.ticker.MaxNLocator(nticks, steps=[1, 2, 2.5, 5, 10]).tick_values(lo, hi)
    ax.set_yticks([t for t in yticks if lo - 1e-9 <= t <= hi + 0.6 * unit])      # no tick inside the bracket zone
    if fmt is not None:
        ax.set_yticklabels([fmt(t) for t in ax.get_yticks()])
    ax.spines["left"].set_bounds(max(lo, ax.get_yticks()[0]) if len(ax.get_yticks()) else lo, hi)
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=FS.label)
    return ax


def _tint_halves(ax, lo, hi, tint, colors):
    colors = COLORS.response if colors is None else colors
    ax.axvspan(lo, 0, color=colors[tint[0]], alpha=D.half_tint_alpha, lw=0, zorder=0)
    ax.axvspan(0, hi, color=colors[tint[1]], alpha=D.half_tint_alpha, lw=0, zorder=0)


def contrast_header(P, left, w, baseline, xlim=(-1.0, 1.0), *, neg="nonMPR", pos="MPR", colors=None, labels=None,
                    clamp=False):
    """The two group names with arrows above a contrast, on both sides of zero; returns the left end in mm."""
    colors = COLORS.response if colors is None else colors
    labels = LABELS.response3 if labels is None else labels
    zero = left + w * (0 - xlim[0]) / (xlim[1] - xlim[0])
    a = P.text(zero - 0.7, baseline, f"← {labels[neg]}", fontsize=FS.small, color=colors[neg], fontweight="bold",
               ha="right")
    right = f"{labels[pos]} →"
    x = min(zero + 0.7, P.w - 0.15 - P.text_width_mm(right, FS.small, "bold")) if clamp else zero + 0.7
    P.text(x, baseline, right, fontsize=FS.small, color=colors[pos], fontweight="bold")
    return zero - 0.7 - P.width_mm(a)


def lollipop_axes(P, left, top, w, h, rows, *, xlim, ticks, row_fs=None, block_gap=0.5, edge=0.62, values=True,
                  fmt="{:+.1f}", tint=("nonMPR", "MPR"), colors=None):
    """Lollipops of a contrast between two groups (negative = first group), in blocks of `rows`."""
    row_fs = FS.dense if row_fs is None else row_fs
    ys, spans, y, last = [], {}, 0.0, None
    for b in rows.block:
        if last is not None and b != last:
            y += block_gap
        ys.append(y)
        spans[b] = (spans.get(b, (y, y))[0], y)
        last, y = b, y + 1.0
    ys = np.array(ys)
    ax = P.ax(left, top, w, h)
    ax.set_xlim(*xlim), ax.set_ylim(ys[-1] + edge, -edge)
    if tint:
        _tint_halves(ax, xlim[0], xlim[1], tint, colors)
    ax.axvline(0, color=INK.axis, lw=LW.axis, zorder=2)
    for yy, r in zip(ys, rows.itertuples()):
        ax.plot([0, r.score], [yy, yy], color=r.color, lw=LW.data, solid_capstyle="butt", zorder=2)
        ax.scatter([r.score], [yy], s=MARK.point_size * (1.9 if r.sig else 1.3), c=r.color, edgecolor=INK.white,
                   linewidth=MARK.point_edge_pt, zorder=3)
        if values:
            val = minus(fmt.format(r.score)) + ("*" if r.sig else "")
            neg = r.score < 0
            ax.annotate(val, (0, yy), xytext=(2.6 if neg else -2.6, 0), textcoords="offset points",
                        ha="left" if neg else "right", va="center_baseline", fontsize=row_fs, color=INK.text)
    ax.set_yticks([]), ax.spines["left"].set_visible(False)
    ax.set_xticks(ticks)
    ax.set_xticklabels([minus(f"{t:g}") for t in ticks])
    to_mm = lambda yy: top + (yy + edge) / (ys[-1] + 2 * edge) * h
    return ax, ys, spans, to_mm


def _taxon_name(name):
    return LABELS.genus.get(name, name.replace("_", " "))


def _contrast_ticks(ax, xmax):
    step = 1 if xmax < 3.6 else 2
    ax.set_xticks(np.arange(-step * np.floor(xmax / step), xmax, step))
    ax.set_xticklabels([minus(f"{v:g}") for v in ax.get_xticks()])


def genus_lollipop(P, left, top, w, h, t, *, xmax, name="genus", label=None, n=15, tint=("nonMPR", "MPR"), colors=None):
    """The first `n` rows of a table of tests as lollipops: `delta` on x, size by -log10 p, color by higher group."""
    colors = COLORS.response if colors is None else colors
    label = _taxon_name if label is None else label
    rows = t.head(n).sort_values("delta", ascending=False)
    ax = P.ax(left, top, w, h)
    ax.set_xlim(-xmax, xmax), ax.set_ylim(len(rows) - 0.4, -0.6)
    _tint_halves(ax, -xmax, xmax, tint, colors)
    ax.axvline(0, color=INK.axis, lw=LW.axis, zorder=1)
    for y, r in enumerate(rows.itertuples()):
        c = colors[tint[1]] if r.delta > 0 else colors[tint[0]]
        ax.plot([0, r.delta], [y, y], color=c, lw=LW.data, solid_capstyle="butt", zorder=2)
        ax.scatter([r.delta], [y], s=MARK.point_size * (0.7 + 1.5 * -np.log10(r.p)), c=c, edgecolor=INK.white,
                   linewidth=MARK.point_edge_pt, zorder=3)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([label(g) for g in rows[name]], fontsize=FS.key, style="italic")
    ax.tick_params(axis="y", length=0, pad=1.5)
    ax.spines["left"].set_visible(False)
    _contrast_ticks(ax, xmax)
    return ax


def genus_volcano(P, left, top, w, h, t, *, xmax, ymax, ylabel=None, name="genus", label=None, always=("Prevotella",),
            tint=("nonMPR", "MPR"), colors=None):
    """A table of tests as a volcano: `delta` on x, -log10 p on y, rows with p < 0.05 (and `always`) named."""
    colors = COLORS.response if colors is None else colors
    label = _taxon_name if label is None else label
    ax = P.ax(left, top, w, h)
    y = -np.log10(t.p.to_numpy())
    ax.set_xlim(-xmax, xmax), ax.set_ylim(0, ymax)
    _tint_halves(ax, -xmax, xmax, tint, colors)
    ax.axvline(0, color=INK.axis, lw=LW.axis, zorder=1)
    ref_line(ax, -np.log10(0.05), "p = 0.05", loc="left")
    points(ax, t.delta, y, [colors[tint[1]] if d > 0 else colors[tint[0]] for d in t.delta], s=MARK.point_size * 1.3,
           clip_on=True)
    _contrast_ticks(ax, xmax)
    ax.set_yticks(np.arange(0, ymax, 0.5 if ymax <= 2.6 else 1.0))
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=FS.label)
    # names: in millimeters, each in the first free place around its point
    mm_of = lambda xv, yv: (left + (xv + xmax) / (2 * xmax) * w, top + (1 - yv / ymax) * h)
    hit = lambda p, q: p[0] < q[2] and q[0] < p[2] and p[1] < q[3] and q[1] < p[3]
    dots = [(mx - 0.9, my - 0.9, mx + 0.9, my + 0.9) for mx, my in (mm_of(xv, yv) for xv, yv in zip(t.delta, y))]
    ref_y = mm_of(0, -np.log10(0.05))[1]
    placed, th = [(left, ref_y - 3.0, left + 12.5, ref_y + 0.2)], 2.5     # keeps the "p = 0.05" label free
    for k, (r, yv) in enumerate(zip(t.itertuples(), y)):
        key = getattr(r, name)
        if not (r.p < 0.05 or key in always):
            continue
        text = label(key)
        mx, my = mm_of(r.delta, yv)
        tw = P.text_width_mm(text, FS.small) + 0.6
        inward = 1 if r.delta < 0 else -1
        beside = lambda side, dy: (mx + 1.3 if side > 0 else mx - 1.3 - tw, my - th / 2 - dy)
        cands = [beside(inward, 0), beside(-inward, 0)]
        for j in range(7):
            cands += [(mx - tw / 2, my - 1.3 - th - j * th), beside(inward, (j + 1) * th), beside(-inward, (j + 1) * th)]
        box = None
        for x0, y0 in cands:
            c = (x0, y0, x0 + tw, y0 + th)
            inside = c[0] >= left + 0.3 and c[2] <= left + w + 2.5 and c[1] >= top - 0.8 and c[3] <= top + h - 0.3
            if inside and not any(hit(c, d) for i, d in enumerate(dots) if i != k) and not any(hit(c, d) for d in placed):
                box = c
                break
        # no free place: centered above the point, overlap or not
        box = (cands[2][0], cands[2][1], cands[2][0] + tw, cands[2][1] + th) if box is None else box
        placed.append(box)
        P.text(box[0] + 0.3, box[3] - 0.6, text, fontsize=FS.small, style="italic")
        if abs((box[1] + box[3]) / 2 - my) > 0.9 * th:                     # moved: a hairline back to the point
            P.line([mx, min(max(mx, box[0] + 0.5), box[2] - 0.5)], [my - 0.7, box[3]], color=INK.soft, lw=LW.hair)
    return ax
