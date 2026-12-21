"""The marks every figure shares: one bar, one box, one point, one bracket, one UMAP frame, one color bar."""

from __future__ import annotations

import matplotlib as mpl
import numpy as np

from ..colors import COLORS, INK, LABELS
from ._panel import Panel
from ._style import FS, LW, MARK, house_style

RESP4 = ["NR", "pPR", "MPR", "pCR"]              # worst to best: the order along a waterfall
RESP4_KEY = ["pCR", "MPR", "pPR", "NR"]          # best to worst: the order in a key


def bars(ax, x, heights, colors, *, bottom=0.0, width=None, **kw):
    """The one bar style: flat color, a white hairline between neighbors, no outline."""
    width = MARK.bar_width if width is None else width
    kw.setdefault("edgecolor", INK.white)
    kw.setdefault("linewidth", LW.hair)
    kw.setdefault("zorder", 2)
    return ax.bar(x, heights, width=width, bottom=bottom, color=colors, **kw)


def hbars(ax, y, widths, colors, *, left=0.0, height=None, **kw):
    """`bars`, horizontal: for long category names that should read without rotation."""
    height = MARK.bar_width if height is None else height
    kw.setdefault("edgecolor", INK.white)
    kw.setdefault("linewidth", LW.hair)
    kw.setdefault("zorder", 2)
    return ax.barh(y, widths, height=height, left=left, color=colors, **kw)


def ref_line(ax, value, label=None, *, axis="y", loc="right", pad_pt=1.5, va="bottom", **kw):
    """A thin dashed gray reference line, labeled in place."""
    kw.setdefault("color", INK.soft)
    kw.setdefault("lw", LW.ref)
    kw.setdefault("dashes", tuple(MARK.ref_dash))
    kw.setdefault("zorder", 1)
    ln = (ax.axhline if axis == "y" else ax.axvline)(value, **kw)
    t = None
    if label:
        dy = pad_pt if va == "bottom" else -pad_pt
        if axis == "y":
            xa, ha, dx = (1.0, "right", -2.0) if loc == "right" else (0.0, "left", 3.0)
            t = ax.annotate(label, xy=(xa, value), xycoords=("axes fraction", "data"), xytext=(dx, dy),
                            textcoords="offset points", ha=ha, va=va, fontsize=FS.small, color=INK.mid)
        else:
            ya = 1.0 if loc in ("right", "top") else 0.0
            t = ax.annotate(label, xy=(value, ya), xycoords=("data", "axes fraction"), xytext=(pad_pt, 0),
                            textcoords="offset points", ha="left", va="top" if ya else "bottom",
                            fontsize=FS.small, color=INK.mid)
    return ln, t


def boxes(ax, vals, positions, colors, *, rng, width=None, jitter=0.09, s=None, point_colors=None):
    """Box (median, IQR, whiskers 1.5 x IQR, no fliers) with every patient a point."""
    width = MARK.box_width if width is None else width
    s = MARK.point_size if s is None else s
    keep = [k for k, v in enumerate(vals) if len(v)]
    b = ax.boxplot([vals[k] for k in keep], positions=[positions[k] for k in keep], widths=width, whis=1.5,
                   patch_artist=True, showfliers=False, manage_ticks=False,
                   medianprops=dict(color=INK.text, lw=LW.median, solid_capstyle="butt"),
                   whiskerprops=dict(color=INK.mid, lw=LW.box), capprops=dict(color=INK.mid, lw=LW.box),
                   boxprops=dict(lw=LW.box, edgecolor=INK.axis))
    for patch, k in zip(b["boxes"], keep):
        patch.set_facecolor(mpl.colors.to_rgba(colors[k], MARK.box_alpha))
    # jitter drawn group by group from rng: keep the group order
    for k, v in enumerate(vals):
        if not len(v):
            continue
        c = colors[k] if point_colors is None else point_colors[k]
        ax.scatter(positions[k] + rng.uniform(-jitter, jitter, len(v)), v, s=s, c=c, edgecolor=INK.white,
                   linewidth=MARK.point_edge_pt, zorder=3, clip_on=False)
    return b


def points(ax, x, y, colors, *, s=None, **kw):
    """The one point style: filled, white edge."""
    kw.setdefault("zorder", 3)
    kw.setdefault("clip_on", False)
    return ax.scatter(x, y, s=MARK.point_size * 1.6 if s is None else s, c=colors, edgecolor=INK.white,
                      linewidth=MARK.point_edge_pt, **kw)


def fit_band(ax, x, y, *, n_boot=2000, seed=0, color=None, band=True):
    """Least-squares line with a bootstrap 95% band (patients resampled). Returns (slope, intercept)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    color = COLORS.fit if color is None else color
    grid = np.linspace(x.min(), x.max(), 100)
    slope, icpt = np.polyfit(x, y, 1)
    if band:
        rng = np.random.default_rng(seed)
        ys = []
        for _ in range(n_boot):
            i = rng.integers(0, len(x), len(x))
            if np.ptp(x[i]) == 0:               # all one x value: no slope
                continue
            b, a = np.polyfit(x[i], y[i], 1)
            ys.append(a + b * grid)
        lo, hi = np.percentile(np.array(ys), [2.5, 97.5], axis=0)
        ax.fill_between(grid, lo, hi, color=color, alpha=MARK.ci_alpha, lw=0, zorder=1)
    ax.plot(grid, icpt + slope * grid, color=color, lw=LW.data, zorder=2, solid_capstyle="butt")
    return slope, icpt


def sig_mark(ax, x, y, label, **kw):
    """Stars or "ns", centered at x with its bottom at y (data coordinates)."""
    star = set(label) <= {"*"}
    return ax.text(x, y, label, ha="center", va="bottom" if not star else "center",
                   fontsize=FS.star if star else FS.ns, color=INK.text, clip_on=False, zorder=4, **kw)


def bracket(ax, x0, x1, y, label, *, drop=0.02, sig=None, muted=False, style=None):
    """A comparison bracket with its label (data coordinates; `drop` as a fraction of the y range).

    `sig` True draws the label bold in full ink, False draws label and bracket gray. In the main figures a bracket
    without `sig` takes it from its label: stars are significant, "ns" is not, and a gray bracket is drawn in the
    lighter `INK.ns_line` at `LW.ns`. `muted` grays any bracket.
    """
    d = drop * abs(np.diff(ax.get_ylim())[0])
    star = set(label) <= {"*"}
    main = house_style(style) == "main"
    if main and sig is None and (star or label == "ns"):
        sig = star
    if main and sig is not None:
        # a numpy False grays the bracket too; the supplementary panels were drawn without this cast
        sig = bool(sig)
    quiet = muted or sig is False
    line_color = INK.axis
    line_width = LW.axis
    if quiet and main:
        line_color = INK.ns_line
        line_width = LW.ns
    elif quiet:
        line_color = INK.soft
    ax.plot([x0, x0, x1, x1], [y - d, y, y, y - d], color=line_color, lw=line_width,
            clip_on=False, zorder=4)
    return ax.text((x0 + x1) / 2, y + (0 if star else d * 0.4), label, ha="center",
                   va="center" if star else "bottom", fontsize=FS.star if star else FS.small,
                   color=INK.soft if quiet else INK.text, fontweight="bold" if (sig and not muted) else "normal",
                   clip_on=False, zorder=4)


def halo(width=1.3):
    """White outline for a label that sits on data (a name on a UMAP, a tag on a picture)."""
    import matplotlib.patheffects as pe
    return [pe.withStroke(linewidth=width, foreground=INK.white)]


def umap_labels(ax, labels, *, leaders=None, short=None, fontsize=None, colors=None, weight="normal"):
    """Names written on a UMAP at {name: (x, y)} in data units, with optional leader lines."""
    fontsize = FS.small if fontsize is None else fontsize
    out = []
    for name, (x, y) in labels.items():
        out.append(ax.text(x, y, (short or {}).get(name, name), ha="center", va="center", fontsize=fontsize,
                           color=(colors or {}).get(name, INK.text), fontweight=weight, path_effects=halo(),
                           zorder=6))
    for (x0, y0), (x1, y1) in (leaders or {}).values():
        ax.plot([x0, x1], [y0, y1], color=INK.text, lw=LW.hair * 1.5, solid_capstyle="round", zorder=5,
                path_effects=halo(1.0))
    return out


def label_centers(xy, groups, *, q=0.5):
    """A starting point for `umap_labels`: {group: median position of its cells}. Adjust where two collide."""
    import pandas as pd
    d = pd.DataFrame({"x": np.asarray(xy)[:, 0], "y": np.asarray(xy)[:, 1], "g": np.asarray(groups).astype(str)})
    m = d.groupby("g")[["x", "y"]].quantile(q)
    return {k: (float(r.x), float(r.y)) for k, r in m.iterrows()}


def response4_entries(counts=None, *, kind="sq", definitions=False):
    """Key entries for the four pathological response categories, best first."""
    out = []
    for c in RESP4_KEY:
        lab = LABELS.response4[c]
        if definitions:
            lab += f" ({LABELS.response4_def[c]})"
        if counts is not None:
            lab += f", n = {int(counts[c])}"
        out.append((dict(kind=kind, color=COLORS.response4[c]), lab))
    return out


def umap_ax(P: Panel, left, top, w, h, U, *, pad=0.3, strip=3.6, anchor="NW", glyph=True):
    """Frameless UMAP axes with equal aspect, fitted into the w x h mm box; returns (ax, w_used, h_used)."""
    xmin, xmax, ymin, ymax = U[:, 0].min(), U[:, 0].max(), U[:, 1].min(), U[:, 1].max()
    s = min((w - strip - pad) / (xmax - xmin), (h - strip - pad) / (ymax - ymin))          # mm per UMAP unit
    aw, ah = (xmax - xmin) * s + strip + pad, (ymax - ymin) * s + strip + pad
    dl = 0.0 if "W" in anchor else (w - aw) if "E" in anchor else (w - aw) / 2
    dt = 0.0 if "N" in anchor else (h - ah) if "S" in anchor else (h - ah) / 2
    ax = P.fig.add_axes([P.fx(left + dl), P.fy(top + dt + ah), aw / P.W, ah / P.H])
    ax.set_xlim(xmin - strip / s, xmax + pad / s)
    ax.set_ylim(ymin - strip / s, ymax + pad / s)
    ax.axis("off")
    if glyph:
        o, L = 3.15, 3.2                                                                   # mm
        for tip in ((o + L, o), (o, o + L)):
            ax.annotate("", xy=(tip[0] / aw, tip[1] / ah), xytext=(o / aw, o / ah), xycoords="axes fraction",
                        arrowprops=dict(arrowstyle="-|>", lw=LW.axis, color=INK.axis, mutation_scale=4.5,
                                        shrinkA=0, shrinkB=0))
        ax.text((o - 0.2) / aw, (o - 0.45) / ah, "UMAP1", transform=ax.transAxes, fontsize=FS.dense,
                color=INK.axis, ha="left", va="top")
        ax.text((o - 0.45) / aw, (o - 0.2) / ah, "UMAP2", transform=ax.transAxes, fontsize=FS.dense,
                color=INK.axis, ha="right", va="bottom", rotation=90)
    return ax, aw, ah


def colorbar(P: Panel, cm, left, top, w, h, *, vmin=0.0, vmax=1.0, ticks=None, ticklabels=None, label=None,
             vertical=None, label_side=None):
    """A color bar in a w x h mm box (vertical when taller than wide); returns the axes."""
    vertical = (h > w) if vertical is None else vertical
    ax = P.fig.add_axes([P.fx(left), P.fy(top + h), w / P.W, h / P.H])
    grad = np.linspace(vmin, vmax, 256)
    cm = mpl.colormaps[cm] if isinstance(cm, str) else cm
    if vertical:
        ax.imshow(grad[::-1, None], cmap=cm, aspect="auto", extent=(0, 1, vmin, vmax), vmin=vmin, vmax=vmax)
        ax.set_xticks([]), ax.yaxis.tick_right()
        ax.set_yticks([vmin, vmax] if ticks is None else ticks)
        if ticklabels is not None:
            ax.set_yticklabels(ticklabels)
        if label:
            ax.set_ylabel(label, fontsize=FS.small, labelpad=1.5)
            ax.yaxis.set_label_position(label_side or "right")
    else:
        ax.imshow(grad[None, :], cmap=cm, aspect="auto", extent=(vmin, vmax, 0, 1), vmin=vmin, vmax=vmax)
        ax.set_yticks([])
        ax.set_xticks([vmin, vmax] if ticks is None else ticks)
        if ticklabels is not None:
            ax.set_xticklabels(ticklabels)
        if label:
            ax.set_xlabel(label, fontsize=FS.small, labelpad=1.5)
            ax.xaxis.set_label_position(label_side or "bottom")
    for sp in ax.spines.values():
        sp.set_visible(True), sp.set_linewidth(LW.hair), sp.set_color(INK.axis)
    ax.tick_params(length=1.2, width=LW.hair, labelsize=FS.small, pad=1.0)
    return ax
