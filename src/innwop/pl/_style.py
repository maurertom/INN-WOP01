"""Page, type, line and mark constants of the figures, and the Matplotlib settings that go with them."""

from __future__ import annotations

import logging

import matplotlib as mpl
from matplotlib import font_manager

from ..colors import INK


class PAGE:
    width_mm = 174.0        # full page width of the journal
    max_height_mm = 245.0
    gutter_mm = 3.0         # between panels in a row
    row_gap_mm = 1.5        # between rows of panels
    edge_mm = 0.6           # free margin between the last content and the page edge
    side_max_mm = 2.5       # content at the right edge reaches within this distance


class PAGE_LABEL:
    """The words "Figure N" centered at the bottom of a main figure page, in the type of the panel letter."""

    size_pt = 9.0
    weight = "bold"
    baseline_mm = 1.3       # page bottom to the baseline
    clear_mm = 3.0          # no drawn pixel of a panel within this distance of the label


class HOUSE:
    """Which of the two looks is being drawn: "main" for the main figures, "supplement" for supplementary panels.

    Main figures: a bracket whose label is stars is bold in full ink, an "ns" bracket is gray, a box plot has a tick
    under every category and its brackets carry stars. Supplementary panels keep the plain marks. `Figure` and
    `PanelSet` set the look; a function that depends on it also takes `style="main"` or `style="supplement"`.
    """

    style = "main"


def house_style(style=None) -> str:
    """The look to draw: the one asked for, else the one of the page being built."""
    if style is None:
        return HOUSE.style
    if style not in ("main", "supplement"):
        raise ValueError(f"style must be 'main' or 'supplement', not {style!r}")
    return style


class FS:
    """Type sizes in points at printed size. Everything is 6 pt except the panel letter and title."""

    letter = 9.0            # panel letter, bold
    title = 7.0             # panel title, on the letter's baseline
    label = 6.0             # axis labels
    key = 6.0               # keys and row labels
    tick = 6.0
    small = 6.0             # n =, notes, values printed on bars
    note = 6.0              # direction words, reference-line labels
    dense = 6.0
    star = 6.0
    ns = 6.0
    hero = 6.0
    min = 6.0               # smallest type on a page


class LW:
    """Line weights in points."""

    axis = 0.5
    tick = 0.5
    ref = 0.5               # reference lines
    data = 1.0              # curves, fit lines
    box = 0.5
    median = 0.9
    hair = 0.3              # white separators between bars
    frame = 0.4             # frame around an image
    ns = 0.5                # bracket of a comparison that is not significant (main figures)


class TICK:
    length_pt = 1.8
    pad_pt = 1.4
    labelpad_pt = 1.6


class PANEL:
    head_mm = 4.0           # kept free at the top of every panel for letter and title
    base_mm = 3.0           # panel top to the baseline of letter and title
    title_dx_mm = 4.6       # letter to title
    key_pitch_mm = 2.6      # baseline to baseline in a key
    key_handle_mm = 2.0     # width kept for the handle of a key entry
    key_gap_mm = 1.6        # between the columns of a key
    key_row_gap_mm = 2.2    # between the entries of a one-line key


class MARK:
    bar_width = 0.84        # of the slot
    box_width = 0.58
    box_alpha = 0.30
    point_size = 6.5        # scatter s
    point_edge_pt = 0.3
    ref_dash = (3.0, 2.0)
    ci_alpha = 0.14         # confidence band of a fit


class EXPORT:
    png_dpi = 600


class D:
    """Values shared by several kinds of plot."""

    half_tint_alpha = 0.07  # background tint of the two halves of a lollipop or volcano plot


MIN_FS = FS.min
HEAD, BASE, PITCH = PANEL.head_mm, PANEL.base_mm, PANEL.key_pitch_mm

# no creation date: an unchanged panel gives the same file
PDF_META = {"CreationDate": None, "Creator": "innwop", "Producer": None}

# Arial, then fonts with Arial's widths, then DejaVu Sans
FONT_CHOICES = ["Arial", "Arimo", "Liberation Sans", "Helvetica", "DejaVu Sans"]


def installed_fonts() -> list[str]:
    """The font choices that exist on this machine, in order of preference."""
    have = {f.name for f in font_manager.fontManager.ttflist}
    return [name for name in FONT_CHOICES if name in have]


FONT = installed_fonts()[0]


def mm(x: float) -> float:
    """Millimeters to inches."""
    return x / 25.4


def apply_style() -> None:
    """Install the Matplotlib settings of the figures. `Figure` and `PanelSet` call it."""
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": installed_fonts(),
        "font.size": FS.tick, "axes.labelsize": FS.label, "axes.titlesize": FS.title,
        "xtick.labelsize": FS.tick, "ytick.labelsize": FS.tick, "legend.fontsize": FS.key,
        "figure.titlesize": FS.title,
        "axes.linewidth": LW.axis, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.major.width": LW.tick, "ytick.major.width": LW.tick,
        "xtick.minor.width": LW.tick * 0.8, "ytick.minor.width": LW.tick * 0.8,
        "xtick.major.size": TICK.length_pt, "ytick.major.size": TICK.length_pt,
        "xtick.major.pad": TICK.pad_pt, "ytick.major.pad": TICK.pad_pt, "axes.labelpad": TICK.labelpad_pt,
        "xtick.direction": "out", "ytick.direction": "out",
        "lines.linewidth": LW.data, "lines.markersize": 3.0, "patch.linewidth": LW.box,
        "axes.grid": False, "grid.linewidth": 0.4, "grid.color": INK.grid,
        "axes.edgecolor": INK.axis, "text.color": INK.text, "axes.labelcolor": INK.text,
        "xtick.color": INK.axis, "ytick.color": INK.axis,
        "xtick.labelcolor": INK.text, "ytick.labelcolor": INK.text,
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "legend.frameon": False,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",     # text stays editable in the PDF
        # not "tight": exact page size
        "figure.dpi": 150, "savefig.dpi": EXPORT.png_dpi, "savefig.bbox": "standard",
        "figure.constrained_layout.use": False,
        "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": f"{FONT}:italic",
        "mathtext.bf": f"{FONT}:bold", "mathtext.cal": f"{FONT}:italic", "mathtext.default": "regular",
    })
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
