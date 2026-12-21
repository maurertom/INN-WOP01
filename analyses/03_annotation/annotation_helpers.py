"""Functions used by more than one notebook of this folder."""

from io import BytesIO

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from IPython.display import Image, display

import innwop as iw
from innwop import pl


def log1pf(x):
    """log1p(x) in float32 as the GNU C library computes it, for x >= 2**-29."""
    f32 = np.float32
    x = np.asarray(x, dtype=f32)
    hx = x.view(np.int32)
    assert (hx >= 0x31000000).all() and (hx < 0x5A000000).all()
    word = lambda w: np.asarray(w, dtype=np.int32).view(f32)
    ln2_hi, ln2_lo = word(0x3F317180), word(0x3717F7D1)
    lp = [word(w) for w in (0x3F2AAAAB, 0x3ECCCCCD, 0x3E924925, 0x3E638E29, 0x3E3A3325, 0x3E1CD04F, 0x3E178897)]

    def poly(z):
        return z * (lp[0] + z * (lp[1] + z * (lp[2] + z * (lp[3] + z * (lp[4] + z * (lp[5] + z * lp[6]))))))

    out = np.empty_like(x)
    small = hx < 0x3ED413D7                     # x < 0.41422: no reduction
    f = x[small]
    hfsq = f32(0.5) * f * f
    s = f / (f32(2.0) + f)
    out[small] = f - (hfsq - s * (hfsq + poly(s * s)))
    xb = x[~small]                              # 1 + x = 2**k * u
    u = f32(1.0) + xb
    hu = u.view(np.int32).copy()
    k = (hu >> 23) - 127
    c = np.where(k > 0, f32(1.0) - (u - xb), xb - (u - f32(1.0))).astype(f32) / u
    hu &= 0x007FFFFF
    below = hu < 0x3504F7                       # u < sqrt(2)
    k = np.where(below, k, k + 1).astype(f32)
    u = np.where(below, hu | 0x3F800000, hu | 0x3F000000).astype(np.int32).view(f32)
    hu = np.where(below, hu, (0x00800000 - hu) >> 2)
    f = u - f32(1.0)
    hfsq = f32(0.5) * f * f
    s = f / (f32(2.0) + f)
    general = k * ln2_hi - ((hfsq - (s * (hfsq + poly(s * s)) + (k * ln2_lo + c))) - f)
    tiny = k * ln2_hi - ((hfsq * (f32(1.0) - f32(0.66666666666666666) * f) - (k * ln2_lo + c)) - f)
    out[~small] = np.where(hu == 0, np.where(f == 0, k * ln2_hi + (c + k * ln2_lo), tiny), general)
    return out


def gene_values(adata, mask, genes, layer=None):
    """Values of a few genes (`X`, or a layer) for the cells in `mask`, read in row blocks."""
    parts = [m[mask[start:stop]].toarray() for start, stop, m in iw.io.iter_blocks(adata, genes, layer=layer)]
    return pd.DataFrame(np.vstack(parts), columns=genes)


def gene_list(markers):
    """The genes of a column of marker strings, each gene once, in the order they appear."""
    return list(dict.fromkeys(g for m in markers for g in m.split()))


def show(fig, dpi=110):
    """Put a figure into the notebook as a picture."""
    buf = BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    display(Image(buf.getvalue()))


def dotplot(values, groups, order, genes, title, row_names=None):
    """Dot size: share of cells with a count; color: mean log-normalized value, scaled per gene."""
    groups = pd.Series(np.asarray(groups), index=values.index)
    order = [g for g in order if (groups == g).any()]
    mean = values[genes].groupby(groups).mean().loc[order]
    pct = (values[genes] > 0).groupby(groups).mean().loc[order] * 100
    n = groups.value_counts().reindex(order)
    scaled = (mean - mean.min()) / (mean.max() - mean.min()).replace(0, 1)
    fig, ax = plt.subplots(figsize=(0.2 * len(genes) + 3.5, 0.24 * len(order) + 1.2))
    y, x = np.meshgrid(np.arange(len(order)), np.arange(len(genes)), indexing="ij")
    dots = ax.scatter(x.ravel(), y.ravel(), s=pct.to_numpy().ravel() * 0.8, c=scaled.to_numpy().ravel(),
                      cmap=pl.colormap("dotplot"), vmin=0, vmax=1, edgecolors=pl.INK.axis, linewidths=0.3)
    ax.set_xticks(range(len(genes)), genes, rotation=90)
    ax.set_yticks(range(len(order)), [f"{(row_names or {}).get(g, g)}  ({n[g]:,})" for g in order])
    ax.set_xlim(-0.6, len(genes) - 0.4)
    ax.set_ylim(len(order) - 0.4, -0.6)
    fig.colorbar(dots, ax=ax, fraction=0.02, pad=0.01, label="mean, scaled per gene")
    ax.set_title(title)
    show(fig, dpi=100)
