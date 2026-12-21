"""The drawing layer of the figures: millimeter panels, one style for every mark, pages assembled from panels."""

from ..colors import INK, LABELS, cmap, colormap, contrast, ink_on
from ..stats import fmt_p, minus, stars
from ._audit import all_texts, audit, check_pdf, ink_extent, outside, overlaps, read_legend, sha256
from ._compose import compose_supplement
from ._figure import Figure, PanelSet
from ._marks import (RESP4, RESP4_KEY, bars, boxes, bracket, colorbar, fit_band, halo, hbars, label_centers,
                     points, ref_line, response4_entries, sig_mark, umap_ax, umap_labels)
from ._panel import Panel, clean
from ._plots import (BOX_FOOT, BOX_RIGHT, BOX_TOP, NAME_LINE, PT_MM, arm_boxes, at_mm, axis_name, box_axes, box_margin,
                     box_panel, box_ticks, contrast_header, densest, density_outline, draw_order, draw_outline,
                     feature, genus_lollipop, genus_volcano, grouped_boxes, lollipop_axes, p_pairs, pbracket, pt_units, ranked_boxes, rgba_of,
                     row_box, scatter_cells, spread, to_print, top_ticks, ylabel)
from ._style import (BASE, EXPORT, FONT, FS, HEAD, HOUSE, LW, MARK, MIN_FS, PAGE, PAGE_LABEL, PANEL, PITCH, TICK, D,
                     apply_style, house_style, mm)

display = LABELS.display
