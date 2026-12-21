"""A figure page built from draw functions, and a set of stand-alone panels for the supplement."""

from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import yaml

from .. import io
from ..colors import INK
from ._audit import audit, check_pdf, ink_extent, read_legend, sha256
from ._panel import Panel
from ._style import EXPORT, FS, HOUSE, MIN_FS, PAGE, PAGE_LABEL, PANEL, PDF_META, apply_style, mm


class _Build:
    """What `Figure` and `PanelSet` share: declared inputs, recorded numbers, the layout checks."""

    def _start(self):
        import matplotlib.pyplot as plt

        self.plt = plt
        self.numbers, self.inputs, self.audits, self.warnings = {}, {}, {}, []
        self.rng = np.random.default_rng(0)
        apply_style()

    def input(self, path) -> Path:
        """Declare a file that is read; its path below the data or results folder and a short hash are recorded."""
        path = Path(path)
        if not path.is_absolute():
            path = next((root / path for root in self._roots().values() if (root / path).exists()), path)
        if not path.exists():
            raise FileNotFoundError(f"input not found: {path}")
        resolved, name = path.resolve(), path.name
        for label, root in self._roots().items():
            if resolved.is_relative_to(root.resolve()):
                name = f"{label}/{resolved.relative_to(root.resolve()).as_posix()}"
                break
        self.inputs[name] = sha256(path)
        return path

    def table(self, name: str, **kwargs):
        """Read a table of the data bundle, e.g. ``table("flow/blood.csv")``, and declare it as an input."""
        return io.read(self.input(io.data_file("tables", *name.split("/"))), **kwargs)

    def result(self, name: str, **kwargs):
        """Read a table written by an analysis notebook and declare it as an input."""
        return io.read(self.input(io.result_file(name)), **kwargs)

    def asset(self, name: str) -> Path:
        """Path of a picture of the data bundle, e.g. ``asset("figure_1/study_design.png")``, declared as an input."""
        return self.input(io.asset(name))

    def _roots(self) -> dict:
        return {"data": io.data_dir(), "results": io.results_dir()}

    def record(self, panel: str, **numbers):
        """Store what was computed for a panel (n, statistics); written out by `finish`."""
        self.numbers.setdefault(str(panel), {}).update(
            {k: (v.item() if isinstance(v, np.generic) else v) for k, v in numbers.items()})

    def _problem(self, tag, problems):
        """A failed check is kept for the record and listed by `finish`; an error when INNWOP_STRICT=1."""
        for problem in problems:
            message = f"{tag}: {problem}"
            if os.environ.get("INNWOP_STRICT") == "1":
                raise ValueError(message)
            self.warnings.append(message)

    def _report(self, name: str, n_panels: int, folder: str):
        """One line for the build, then one line per warning."""
        n = len(self.warnings)
        print(f"{name}: {n_panels} panel{'' if n_panels == 1 else 's'}, {n} warning{'' if n == 1 else 's'}, "
              f"files in {folder}/ of the results folder")
        for message in self.warnings:
            print(f"{name} {message}")

    def _audit(self, fig, tag, allow_overlap=()):
        lo, sizes, off, ov = audit(fig)
        allow = {frozenset(p) for p in allow_overlap}
        ov = [p for p in ov if frozenset(p) not in allow]
        problems = []
        if lo is not None and lo < MIN_FS - 1e-6:
            small = {k: sorted(set(v))[:6] for k, v in sizes.items() if k < MIN_FS - 1e-6}
            problems.append(f"text below {MIN_FS:g} pt: {small}")
        if off:
            problems.append(f"text leaves the canvas: {off}")
        if ov:
            problems.append(f"overlapping text: {ov}")
        self._problem(tag, problems)
        return dict(min_pt=lo, n_texts=sum(len(v) for v in sizes.values()), sizes_pt=sorted(sizes))

    def _save(self, fig, stem: Path, tag, w, h, checks):
        """Write PDF and PNG of a checked canvas and add the fonts of the PDF to its record."""
        stem.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(stem.with_suffix(".pdf"), metadata=PDF_META)
        fig.savefig(stem.with_suffix(".png"), dpi=EXPORT.png_dpi)
        fonts, problems = check_pdf(stem.with_suffix(".pdf"), w, h, has_text=checks["min_pt"] is not None)
        self._problem(tag, problems)
        return checks | dict(fonts=fonts)

    def show(self, png, w_mm, width=None):
        """Show a 150 dpi copy of a saved picture in the notebook."""
        ipython = sys.modules.get("IPython")
        if ipython is not None and ipython.get_ipython() is not None:
            from io import BytesIO

            from IPython.display import Image, display
            from PIL import Image as Picture

            buf = BytesIO()
            with Picture.open(png) as im:
                im.reduce(max(1, round(EXPORT.png_dpi / 150))).save(buf, format="PNG")
            display(Image(data=buf.getvalue(), width=width or int(min(1100, w_mm * 6.2))))

    def _write(self, path: Path, record: dict):
        path.write_text(json.dumps(record, indent=1, ensure_ascii=False, default=str) + "\n")


class Figure(_Build):
    """One figure page: the panels of `panels.yaml`, drawn by functions of the notebook."""

    def __init__(self, folder=".", *, panels="panels.yaml", legend=None):
        self.dir = Path(folder).resolve()
        self.spec = yaml.safe_load((self.dir / panels).read_text())
        self.id = str(self.spec["figure"])
        self.main = not self.id.upper().startswith("S")
        self.prefix = f"Fig{self.id}" if self.main else self.id
        self.name = f"Figure_{self.id}"
        self.title = self.spec.get("title", "")
        self.legend_file = self.dir / (legend or f"{self.name}_legend.md")
        self.W = float(self.spec["page"]["width_mm"])
        self.H = float(self.spec["page"]["height_mm"])
        self.panels = {str(k): v for k, v in self.spec["panels"].items()}
        self.box = {}
        for k, p in self.panels.items():
            x, y, w, h = (float(v) for v in p["box"])
            self.box[k] = (x, self.H - y - h, w, h)    # panels.yaml counts y from the top, Matplotlib from below
        self._folder = f"figures/figure_{self.id}"
        self.out = io.result(f"{self._folder}/numbers.json").parent
        self.draw = {}
        if self.main:
            HOUSE.style = "main"
        else:
            HOUSE.style = "supplement"
        self._start()
        self._problem("page", self._page_problems())

    def _roots(self) -> dict:
        return super()._roots() | {"figure": self.dir}

    def _page_problems(self):
        out = []
        if abs(self.W - PAGE.width_mm) > 1e-6:
            out.append(f"width {self.W:g} mm, the page is {PAGE.width_mm:g} mm wide")
        if self.H > PAGE.max_height_mm + 1e-6:
            out.append(f"height {self.H:g} mm exceeds {PAGE.max_height_mm:g} mm")
        for k, (x, y, w, h) in self.box.items():
            if x < -1e-6 or y < -1e-6 or x + w > self.W + 1e-6 or y + h > self.H + 1e-6:
                out.append(f"panel {k} leaves the page: {self.panels[k]['box']}")
        keys = list(self.box)
        for i, a in enumerate(keys):
            ax, ay, aw, ah = self.box[a]
            for b in keys[i + 1:]:
                bx, by, bw, bh = self.box[b]
                if ax < bx + bw - 1e-6 and bx < ax + aw - 1e-6 and ay < by + bh - 1e-6 and by < ay + ah - 1e-6:
                    out.append(f"panels {a} and {b} overlap")
        return out

    def stem(self, letter: str) -> str:
        return f"{self.prefix}{letter}_{self.panels[letter]['stem']}"

    def panel(self, letter: str, draw, *, show=True, show_width=None, allow_overlap=()):
        """Draw one panel on its own canvas, check it, save PDF and PNG, show it."""
        letter = str(letter)
        if letter not in self.panels:
            raise KeyError(f"panel {letter} is not declared in panels.yaml")
        self.draw[letter] = (draw, tuple(allow_overlap))
        _, _, w, h = self.box[letter]
        fig = self.plt.figure(figsize=(mm(w), mm(h)))
        draw(Panel(fig, 0, 0, w, h, w, h, letter))
        checks = self._audit(fig, f"panel {letter}", allow_overlap)
        stem = self.out / "panels" / self.stem(letter)
        self.audits[letter] = self._save(fig, stem, f"panel {letter}", w, h, checks)
        self.plt.close(fig)
        if show:
            self.show(stem.with_suffix(".png"), w, show_width)

    def assemble(self, *, show=True, footer: str | None = None):
        """Draw every panel on the one page and save it as Figure_<id>.pdf and .png."""
        missing = [k for k in self.panels if k not in self.draw]
        if missing:
            raise ValueError(f"panels declared but not drawn: {missing}")
        fig = self.plt.figure(figsize=(mm(self.W), mm(self.H)))
        allow = []
        for k, (draw, ao) in self.draw.items():
            x, y, w, h = self.box[k]
            draw(Panel(fig, x, y, w, h, self.W, self.H, k))
            allow += list(ao)
        footer = self.spec.get("footer") if footer is None else footer
        if footer:
            fig.text(0.3 / self.W, 0.9 / self.H, footer, fontsize=FS.label, ha="left", va="baseline", color=INK.text)
        label = self._page_label(fig)
        checks = self._audit(fig, "page", allow)
        # the page label stands outside the panel boxes on purpose
        if label is not None:
            label.set_visible(False)
        stray = self._stray_pixels(fig, footer_mm=3.4 if footer else 0.0)
        if label is not None:
            label.set_visible(True)
        self._problem("page", [f"{stray} drawn pixels lie between the panel boxes"] if stray else [])
        self._problem("page", self._side_margins(fig))
        stem = self.out / self.name
        self.audits["page"] = self._save(fig, stem, "page", self.W, self.H, checks)
        self.plt.close(fig)
        if show:
            self.show(stem.with_suffix(".png"), self.W, 1000)

    def _page_label(self, fig, dpi=200):
        """ "Figure N" centered at the bottom of a main page, where it must stand in white; None on other pages.

        The text is `page_label` of panels.yaml if given, else "Figure <id>".
        """
        if not self.main:
            return None
        text = str(self.spec.get("page_label") or f"Figure {self.id}")
        label = fig.text(0.5, PAGE_LABEL.baseline_mm / self.H, text, fontsize=PAGE_LABEL.size_pt,
                         fontweight=PAGE_LABEL.weight, ha="center", va="baseline", color=INK.text)
        old_dpi = fig.dpi
        fig.set_dpi(dpi)
        fig.canvas.draw()
        box = label.get_window_extent(fig.canvas.get_renderer())
        label.set_visible(False)
        fig.canvas.draw()
        img = np.asarray(fig.canvas.buffer_rgba())[..., :3]
        label.set_visible(True)
        fig.set_dpi(old_dpi)
        px_per_mm = dpi / 25.4
        height_px = img.shape[0]
        clear = PAGE_LABEL.clear_mm * px_per_mm
        left = max(int(math.floor(box.x0 - clear)), 0)
        right = int(math.ceil(box.x1 + clear))
        top = max(int(math.floor(height_px - box.y1 - clear)), 0)
        bottom = min(int(math.ceil(height_px - box.y0 + clear)), height_px)
        ink = int((img[top:bottom, left:right].min(axis=2) < 250).sum())
        lowest_mm = box.y0 / px_per_mm
        problems = []
        if ink:
            problems.append(f"the page label {text!r} is not in white: {ink} drawn pixels within "
                            f"{PAGE_LABEL.clear_mm:g} mm of it")
        if lowest_mm < PAGE.edge_mm - 1e-6:
            problems.append(f"the page label {text!r} comes {lowest_mm:.2f} mm from the page edge")
        self._problem("page", problems)
        return label

    def _side_margins(self, fig, dpi=150):
        """Panels at the right edge reach within `PAGE.side_max_mm` of it."""
        out = []
        xs = [b[0] for b in self.box.values()]
        xe = [b[0] + b[2] for b in self.box.values()]
        if min(xs) > 0.05:
            out.append(f"no panel starts at the left edge (first box at {min(xs):.1f} mm)")
        if max(xe) < self.W - 0.05:
            out.append(f"no panel reaches the right edge (last box ends at {max(xe):.1f} mm of {self.W:g})")
        old = fig.dpi
        fig.set_dpi(dpi)
        fig.canvas.draw()
        img = np.asarray(fig.canvas.buffer_rgba())[..., :3]
        fig.set_dpi(old)
        ink = (img < 250).any(axis=2)
        s = dpi / 25.4
        for k, (x, y, w, h) in self.box.items():
            if x + w < self.W - 0.05:
                continue
            r0, r1 = int(round((self.H - y - h) * s)), int(round((self.H - y) * s))
            cols = np.where(ink[r0:r1, int(round(x * s)):].any(axis=0))[0]
            if len(cols) == 0:
                continue
            free = self.W - (x + (cols.max() + 1) / s)
            # a panel may declare its own limit in panels.yaml (`side_free_mm`)
            allowed = float(self.panels[k].get("side_free_mm", PAGE.side_max_mm))
            if free > allowed:
                out.append(f"panel {k} leaves {free:.1f} mm of white at the right page edge "
                           f"(limit {allowed:g} mm)")
        return out

    def _stray_pixels(self, fig, footer_mm=0.0, dpi=200):
        """Drawn pixels outside every panel box (a panel must not draw into its neighbor's gutter)."""
        old = fig.dpi
        fig.set_dpi(dpi)
        fig.canvas.draw()
        arr = np.asarray(fig.canvas.buffer_rgba())[..., :3]
        fig.set_dpi(old)
        px = dpi / 25.4
        covered = np.zeros(arr.shape[:2], bool)
        for x, y, w, h in self.box.values():
            # one pixel of tolerance: the anti-aliased edge of a mark that ends exactly on the box
            l, t = int(math.floor(x * px)) - 1, int(math.floor((self.H - y - h) * px)) - 1
            r, b = int(math.ceil((x + w) * px)) + 1, int(math.ceil((self.H - y) * px)) + 1
            covered[max(t, 0):b, max(l, 0):r] = True
        stray = (arr.min(axis=2) < 250) & ~covered
        if footer_mm:
            stray[int((self.H - footer_mm) * px):, :] = False
        return int(stray.sum())

    def legend(self):
        """(title, {letter: paragraph}, closing paragraphs) of the legend file."""
        return read_legend(self.legend_file)

    def check_legend(self, letter: str, *fragments: str):
        """Each fragment (an n, a statistic, as in the text) should occur in the panel's legend paragraph."""
        paragraph = self.legend()[1].get(letter)
        if paragraph is None:
            self._problem(f"legend ({letter})", ["no paragraph for this panel"])
            return
        missing = [f for f in fragments if f not in paragraph]
        self._problem(f"legend ({letter})", [f"does not contain {missing}"] if missing else [])
        self.numbers.setdefault(letter, {}).setdefault("legend_checked", [])
        self.numbers[letter]["legend_checked"] += [f for f in fragments if f not in missing]

    def finish(self):
        """Assemble the page if needed, compare panels and legend, write numbers.json, print the warnings."""
        if "page" not in self.audits:
            self.assemble()
        title, paragraphs, _ = self.legend()
        # a paragraph for several panels counts at the place of its first letter
        first_letters = []
        previous = None
        for letter, paragraph in paragraphs.items():
            if paragraph != previous:
                first_letters.append(letter)
            previous = paragraph
        panels_in_order = [k for k in self.panels if k in first_letters]
        if sorted(paragraphs) != sorted(self.panels) or panels_in_order != first_letters:
            self._problem("legend", [f"paragraphs {list(paragraphs)}, panels {list(self.panels)}"])
        record = dict(figure=self.id, title=self.title or title, page_mm=[self.W, self.H], inputs=self.inputs,
                      panels={k: dict(title=p.get("title", ""), file=self.stem(k), size_mm=list(self.box[k][2:]),
                                      numbers=self.numbers.get(k, {})) for k, p in self.panels.items()},
                      audit=dict(warnings=self.warnings, page=self.audits["page"],
                                 panels={k: self.audits.get(k, {}) for k in self.panels}))
        self._write(self.out / "numbers.json", record)
        self._report(self.name, len(self.panels), self._folder)


class PanelSet(_Build):
    """Panels of the supplement, each on its own canvas and known by an id instead of a letter."""

    def __init__(self, topic: str):
        self.topic = str(topic)
        self._folder = f"figures/supplement/panels/{self.topic}"
        self.out = io.result(f"{self._folder}/panels.json").parent
        self.panels = {}
        self._legend_checks = []
        HOUSE.style = "supplement"
        self._start()

    def panel(self, panel_id: str, draw, *, size_mm, title: str = "", legend: str = "", show=True,
              show_width=None, allow_overlap=()):
        """Draw one panel, check it, save `<id>.pdf` and `<id>.png`, show it."""
        w, h = (float(v) for v in size_mm)
        n_before = len(self.warnings)
        fig = self.plt.figure(figsize=(mm(w), mm(h)))
        draw(Panel(fig, 0, 0, w, h, w, h, ""))
        checks = self._audit(fig, panel_id, allow_overlap)
        stem = self.out / panel_id
        checks = self._save(fig, stem, panel_id, w, h, checks)
        ink = ink_extent(fig)
        self.plt.close(fig)
        self.panels[panel_id] = dict(file=panel_id, size_mm=[w, h], head_mm=PANEL.head_mm, ink_mm=ink, title=title,
                                     legend=" ".join(legend.split()),
                                     audit=checks | dict(warnings=self.warnings[n_before:]))
        self._write(self.out / f"{panel_id}.json", self._part(panel_id))
        if show:
            self.show(stem.with_suffix(".png"), w, show_width)

    def check_legend(self, panel_id: str, *fragments: str):
        """Each fragment (an n, a statistic, as in the text) should occur in the panel's legend; read by `finish`."""
        self._legend_checks.append((str(panel_id), fragments))

    def _check_legends(self):
        for panel_id, fragments in self._legend_checks:
            if panel_id not in self.panels:
                self._problem(f"legend of {panel_id}", ["no panel with this id was drawn"])
                continue
            missing = [f for f in fragments if f not in self.panels[panel_id]["legend"]]
            self._problem(f"legend of {panel_id}", [f"does not contain {missing}"] if missing else [])
            self.numbers.setdefault(panel_id, {}).setdefault("legend_checked", [])
            self.numbers[panel_id]["legend_checked"] += [f for f in fragments if f not in missing]
        self._legend_checks = []

    def _part(self, panel_id: str) -> dict:
        """The record of one panel, kept beside its PDF as `<id>.json`."""
        own = (panel_id, f"legend of {panel_id}")
        return dict(topic=self.topic, id=panel_id, inputs=self.inputs,
                    warnings=[w for w in self.warnings if w.split(": ", 1)[0] in own],
                    panel=self.panels[panel_id] | dict(numbers=self.numbers.get(panel_id, {})))

    def finish(self):
        """Compare legends, update each `<id>.json`, rebuild panels.json from the topic folder, print the warnings."""
        self._check_legends()
        for panel_id in self.panels:
            self._write(self.out / f"{panel_id}.json", self._part(panel_id))
        parts = [json.loads(p.read_text()) for p in sorted(self.out.glob("*.json")) if p.name != "panels.json"]
        inputs = {k: v for part in parts for k, v in part["inputs"].items()}
        record = dict(topic=self.topic, inputs=dict(sorted(inputs.items())),
                      panels={part["id"]: part["panel"] for part in parts},
                      warnings=[w for part in parts for w in part["warnings"]])
        self._write(self.out / "panels.json", record)
        self._report(self.topic, len(self.panels), self._folder)
