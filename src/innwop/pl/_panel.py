"""A panel: a rectangle in millimeters that a draw function fills."""

from __future__ import annotations

import math

import matplotlib as mpl
import numpy as np
from matplotlib.lines import Line2D

from ..colors import INK
from ._style import BASE, FS, LW, MARK, PANEL, PITCH, TICK


def clean(ax, *, left=True, bottom=True):
    """Axes without the top and right spine, with the tick size and weight of the figures."""
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_visible(left)
    ax.spines["bottom"].set_visible(bottom)
    ax.tick_params(labelsize=FS.tick, length=TICK.length_pt, width=LW.tick)
    return ax


class Panel:
    """A rectangle on a page; contents are placed by (left, top) offsets in mm from its top-left corner."""

    def __init__(self, fig, x, y, w, h, W, H, letter=""):
        self.fig, self.x, self.y, self.w, self.h, self.W, self.H = fig, x, y, w, h, W, H
        self.letter, self.title = letter, None

    def fx(self, left):
        return (self.x + left) / self.W

    def fy(self, top):
        return (self.y + self.h - top) / self.H

    def ax(self, left, top, w, h, **kw):
        """Axes whose top-left corner sits `left`, `top` mm from the panel's top-left corner."""
        return clean(self.fig.add_axes([self.fx(left), self.fy(top + h), w / self.W, h / self.H], **kw))

    def text(self, left, top, s, **kw):
        kw.setdefault("fontsize", FS.key)
        kw.setdefault("color", INK.text)
        kw.setdefault("ha", "left")
        kw.setdefault("va", "baseline")
        return self.fig.text(self.fx(left), self.fy(top), s, **kw)

    def head(self, title: str = "", *, letter: str | None = None):
        """Panel letter (bold) and a short title (regular) on one baseline."""
        letter = self.letter if letter is None else letter
        self.text(0.2, BASE, letter, fontsize=FS.letter, fontweight="bold")
        if title:
            self.title = self.text(PANEL.title_dx_mm, BASE, title, fontsize=FS.title)
        return self.title

    def width_mm(self, artist) -> float:
        bb = artist.get_window_extent(self.fig.canvas.get_renderer())
        return bb.width / self.fig.dpi * 25.4

    def text_width_mm(self, s: str, fontsize: float, weight: str = "normal") -> float:
        t = self.fig.text(0, -1, s, fontsize=fontsize, fontweight=weight)
        w = self.width_mm(t)
        t.remove()
        return w

    def marker(self, left, top, *, marker="o", color="k", ms=3.0, mec="none", mew=0.0, alpha=None):
        ln = Line2D([self.fx(left)], [self.fy(top)], marker=marker, ls="none", markersize=ms,
                    markerfacecolor=color if alpha is None else mpl.colors.to_rgba(color, alpha),
                    markeredgecolor=mec, markeredgewidth=mew, transform=self.fig.transFigure, clip_on=False)
        self.fig.add_artist(ln)
        return ln

    def segment(self, left0, left1, top, **kw):
        return self.line([left0, left1], [top, top], **kw)

    def line(self, lefts, tops, **kw):
        kw.setdefault("color", INK.axis)
        kw.setdefault("lw", LW.axis)
        ln = Line2D([self.fx(v) for v in lefts], [self.fy(v) for v in tops], transform=self.fig.transFigure,
                    clip_on=False, **kw)
        self.fig.add_artist(ln)
        return ln

    def rect(self, left, top, w, h, *, radius_mm=0.0, **kw):
        """A filled rectangle in mm, with rounded corners if `radius_mm` is given."""
        kw.setdefault("edgecolor", "none")
        kw.setdefault("linewidth", 0.0)
        if radius_mm:
            # a rounded patch gets axes of its own, scaled in mm
            a = self.fig.add_axes([self.fx(left), self.fy(top + h), w / self.W, h / self.H], zorder=kw.pop("zorder", 1))
            a.set_xlim(0, w), a.set_ylim(0, h), a.axis("off")
            r = min(radius_mm, w / 2, h / 2)
            a.add_patch(mpl.patches.FancyBboxPatch((r, r), w - 2 * r, h - 2 * r, boxstyle=f"round,pad={r}",
                                                   clip_on=False, **kw))
            return a
        p = mpl.patches.Rectangle((self.fx(left), self.fy(top + h)), w / self.W, h / self.H,
                                  transform=self.fig.transFigure, clip_on=False, **kw)
        self.fig.add_artist(p)
        return p

    def image(self, img, left, top, w, h, *, frame=True, **kw):
        """A raster in a w x h mm box. The array is stretched to the box, so crop it to the aspect first."""
        if not isinstance(img, np.ndarray):
            from PIL import Image
            img = np.asarray(Image.open(img).convert("RGB"))
        a = self.fig.add_axes([self.fx(left), self.fy(top + h), w / self.W, h / self.H])
        kw.setdefault("interpolation", "lanczos")
        a.imshow(img, aspect="auto", **kw)
        a.set_xticks([]), a.set_yticks([])
        for s in a.spines.values():
            s.set_visible(frame), s.set_linewidth(LW.frame), s.set_color(INK.hair)
        return a

    def image_fit(self, path, left, top, w, h, *, frame=False, anchor="C"):
        """A raster fitted into a w x h mm box without changing its aspect. Returns (axes, w_used, h_used)."""
        from PIL import Image
        img = Image.open(path).convert("RGBA")
        bg = Image.new("RGBA", img.size, "white")
        img = np.asarray(Image.alpha_composite(bg, img).convert("RGB"))
        ih, iw = img.shape[:2]
        s = min(w / iw, h / ih)
        uw, uh = iw * s, ih * s
        dl = 0.0 if "W" in anchor else (w - uw) if "E" in anchor else (w - uw) / 2
        dt = 0.0 if "N" in anchor else (h - uh) if "S" in anchor else (h - uh) / 2
        return self.image(img, left + dl, top + dt, uw, uh, frame=frame), uw, uh

    def key(self, entries, left, top, *, ncol=1, pitch=PITCH, fontsize=None, gap=None, hw=None, first=None,
            align="left"):
        """A legend of [(handle, label), ...], column by column, on a fixed baseline pitch; returns (width_mm, texts)."""
        fontsize = FS.key if fontsize is None else fontsize
        gap = PANEL.key_gap_mm if gap is None else gap
        hw = PANEL.key_handle_mm if hw is None else hw
        first = 0.74 * pitch if first is None else first
        nrow = int(math.ceil(len(entries) / ncol))
        cols = [entries[c * nrow:(c + 1) * nrow] for c in range(ncol)]
        drawn, x, widths = [], left, []
        for col in cols:
            wmax, items = 0.0, []
            for r, (hd, lab) in enumerate(col):
                t = self.text(x + (hw if hd.get("kind") != "none" else 0.0), top + first + r * pitch, lab,
                              fontsize=fontsize, color=hd.get("text_color", INK.text),
                              style=hd.get("style", "normal"), fontweight=hd.get("weight", "normal"))
                wmax = max(wmax, self.width_mm(t))
                items.append((hd, t, top + first + r * pitch))
            drawn.append((x, items))
            widths.append(wmax + hw)
            x += wmax + hw + gap
        total = sum(widths) + gap * (len(widths) - 1)
        shift = -total if align == "right" else 0.0
        texts = []
        for x0, items in drawn:
            for hd, t, tb in items:
                if shift:
                    px, py = t.get_position()
                    t.set_position((px + shift / self.W, py))
                # handle at half the cap height of Arial, 0.36 of the type size above the baseline
                self._handle(hd, x0 + shift, tb - 0.36 * fontsize * 25.4 / 72, hw)
                texts.append(t)
        return total, texts

    def _handle(self, hd, x0, tc, hw):
        kind = hd.get("kind", "dot")
        c = hd.get("color", "k")
        if kind == "dot":
            self.marker(x0 + 0.8, tc, marker=hd.get("marker", "o"), color=c, ms=hd.get("ms", 3.0),
                        mec=hd.get("mec", "none"), mew=hd.get("mew", 0.0))
        elif kind == "sq":
            self.marker(x0 + 0.9, tc, marker="s", color=c, ms=hd.get("ms", 3.2),
                        mec=hd.get("mec", "none"), mew=hd.get("mew", 0.0))
        elif kind == "box":
            self.marker(x0 + 0.9, tc, marker="s", color=c, ms=hd.get("ms", 3.3), mec=c, mew=0.6,
                        alpha=MARK.box_alpha)
        elif kind == "line":
            self.segment(x0, x0 + hw - 0.6, tc, color=c, lw=hd.get("lw", LW.data), ls=hd.get("ls", "-"),
                         alpha=hd.get("alpha", 1.0), solid_capstyle="butt")
            if hd.get("marker"):
                self.marker(x0 + (hw - 0.6) / 2, tc, marker=hd["marker"], color=c, ms=hd.get("ms", 2.6))

    def key_row(self, entries, left, top, *, fontsize=None, gap=None, hw=None, align="left"):
        """A one-line key: entries side by side on one baseline (`top` is that baseline). Returns width_mm."""
        fontsize = FS.key if fontsize is None else fontsize
        gap = PANEL.key_row_gap_mm if gap is None else gap
        hw = PANEL.key_handle_mm if hw is None else hw
        ws = [self.text_width_mm(lab, fontsize, hd.get("weight", "normal")) + (hw if hd.get("kind") != "none" else 0.0)
              for hd, lab in entries]
        total = sum(ws) + gap * (len(ws) - 1)
        x = left - total if align == "right" else left - total / 2 if align == "center" else left
        for (hd, lab), w in zip(entries, ws):
            off = hw if hd.get("kind") != "none" else 0.0
            self.text(x + off, top, lab, fontsize=fontsize, color=hd.get("text_color", INK.text),
                      fontweight=hd.get("weight", "normal"))
            if off:
                self._handle(hd, x, top - 0.36 * fontsize * 25.4 / 72, hw)
            x += w + gap
        return total
