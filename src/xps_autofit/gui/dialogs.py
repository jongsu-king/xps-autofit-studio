"""Export and batch dialogs."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..core.fitting import ComponentLink
from ..readers import supported_extensions
from ..recipes import builtin_recipe_names

FORMATS = ("csv", "xlsx", "json", "png", "svg", "pdf", "origin", "report")


class _FolderField(QWidget):
    def __init__(self, initial: str = "", parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.edit = QLineEdit(initial)
        btn = QPushButton("Browse…")
        btn.clicked.connect(self._browse)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.edit)
        lay.addWidget(btn)

    def _browse(self) -> None:
        d = QFileDialog.getExistingDirectory(
            self, "Choose folder", self.edit.text() or str(Path.home())
        )
        if d:
            self.edit.setText(d)

    def path(self) -> Path:
        return Path(self.edit.text()).expanduser()


class _FormatBox(QGroupBox):
    def __init__(
        self, checked: tuple[str, ...] = ("csv", "json", "png"), parent: QWidget | None = None
    ) -> None:
        super().__init__("FORMATS", parent)
        self.boxes: dict[str, QCheckBox] = {}
        lay = QHBoxLayout(self)
        for f in FORMATS:
            b = QCheckBox(f.upper())
            b.setChecked(f in checked)
            self.boxes[f] = b
            lay.addWidget(b)

    def formats(self) -> tuple[str, ...]:
        return tuple(f for f, b in self.boxes.items() if b.isChecked())


class ExportDialog(QDialog):
    def __init__(self, default_dir: Path, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Export results")
        self.folder = _FolderField(str(default_dir))
        self.formats = _FormatBox()
        self.bootstrap = QSpinBox()
        self.bootstrap.setRange(0, 2000)
        self.bootstrap.setValue(0)
        form = QFormLayout()
        form.addRow("Output folder", self.folder)
        form.addRow("Bootstrap replicates", self.bootstrap)
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay = QVBoxLayout(self)
        lay.addLayout(form)
        lay.addWidget(self.formats)
        lay.addWidget(buttons)

    def values(self) -> dict[str, Any]:
        return {
            "output_dir": self.folder.path(),
            "formats": self.formats.formats(),
            "bootstrap": self.bootstrap.value(),
        }


class BatchDialog(QDialog):
    def __init__(self, default_dir: Path, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Batch process")
        self.resize(640, 480)
        self.files = QListWidget()
        add_files = QPushButton("Add files…")
        add_folder = QPushButton("Add folder…")
        clear = QPushButton("Clear")
        add_files.clicked.connect(self._add_files)
        add_folder.clicked.connect(self._add_folder)
        clear.clicked.connect(self.files.clear)
        row = QHBoxLayout()
        row.addWidget(add_files)
        row.addWidget(add_folder)
        row.addWidget(clear)
        row.addStretch(1)
        self.recipe = QComboBox()
        for n in builtin_recipe_names():
            self.recipe.addItem(n, n)
        self.recipe.addItem("Custom YAML…", "__custom__")
        self.recipe.currentIndexChanged.connect(self._recipe_changed)
        self.custom_recipe = QLineEdit()
        self.custom_recipe.setPlaceholderText("path to recipe .yaml")
        self.custom_recipe.setEnabled(False)
        self.output = _FolderField(str(default_dir / "xps_autofit_results"))
        self.formats = _FormatBox(("csv", "xlsx", "json", "png"))
        self.charge = QCheckBox("Apply the recipe's charge reference (with warning)")
        self.charge.setChecked(True)
        self.regions = QLineEdit()
        self.regions.setPlaceholderText("optional: comma-separated region names, e.g. S 2p, C 1s")
        form = QFormLayout()
        form.addRow("Recipe", self.recipe)
        form.addRow("Custom recipe", self.custom_recipe)
        form.addRow("Only regions", self.regions)
        form.addRow("Output folder", self.output)
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.button(QDialogButtonBox.StandardButton.Ok).setText("Run batch")
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay = QVBoxLayout(self)
        lay.addWidget(self.files)
        lay.addLayout(row)
        lay.addLayout(form)
        lay.addWidget(self.formats)
        lay.addWidget(self.charge)
        lay.addWidget(buttons)

    def _recipe_changed(self, _i: int) -> None:
        self.custom_recipe.setEnabled(self.recipe.currentData() == "__custom__")

    def _add_files(self) -> None:
        pats = " ".join(f"*{e}" for e in supported_extensions())
        paths, _ = QFileDialog.getOpenFileNames(
            self, "Add spectra", "", f"Spectra ({pats});;All files (*)"
        )
        for p in paths:
            self.files.addItem(p)

    def _add_folder(self) -> None:
        d = QFileDialog.getExistingDirectory(self, "Add folder")
        if d:
            self.files.addItem(d)

    def add_paths(self, paths: list[str]) -> None:
        for p in paths:
            self.files.addItem(p)

    def values(self) -> dict[str, Any]:
        recipe = self.recipe.currentData()
        if recipe == "__custom__":
            recipe = self.custom_recipe.text().strip()
        regions = [r.strip() for r in self.regions.text().split(",") if r.strip()]
        return {
            "paths": [self.files.item(i).text() for i in range(self.files.count())],
            "recipe": recipe,
            "output_dir": self.output.path(),
            "formats": self.formats.formats(),
            "charge_correct": self.charge.isChecked(),
            "regions": regions or None,
        }


class TableDialog(QDialog):
    """Show a DataFrame (batch summary) with a button to reveal the output folder."""

    def __init__(
        self,
        title: str,
        frame: pd.DataFrame,
        folder: Path | None = None,
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle(title)
        self.resize(960, 520)
        table = QTableWidget(len(frame.index), len(frame.columns))
        table.setHorizontalHeaderLabels([str(c) for c in frame.columns])
        table.verticalHeader().setVisible(False)
        for r, (_idx, row) in enumerate(frame.iterrows()):
            for c, value in enumerate(row):
                text = (
                    ""
                    if pd.isna(value)
                    else (f"{value:.4g}" if isinstance(value, float) else str(value))
                )
                table.setItem(r, c, QTableWidgetItem(text))
        table.resizeColumnsToContents()
        lay = QVBoxLayout(self)
        lay.addWidget(table)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        buttons.rejected.connect(self.reject)
        buttons.accepted.connect(self.accept)
        if folder is not None:
            reveal = QPushButton("Open output folder")
            reveal.clicked.connect(lambda: _open_folder(folder))
            buttons.addButton(reveal, QDialogButtonBox.ButtonRole.ActionRole)
        lay.addWidget(buttons)


def _open_folder(folder: Path) -> None:
    from PySide6.QtCore import QUrl
    from PySide6.QtGui import QDesktopServices

    QDesktopServices.openUrl(QUrl.fromLocalFile(str(folder)))


class PlotOptionsDialog(QDialog):
    """Title, axis labels, fonts, symbol and line sizes, legend, fills and ranges of
    the live plot.  Zero or empty means "as the plot style decides"."""

    def __init__(self, options: Any, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Plot options")
        self.title = QLineEdit(options.title)
        self.title.setPlaceholderText("automatic (spectrum and region)")
        self.x_label = QLineEdit(options.x_label)
        self.x_label.setPlaceholderText("Binding energy (eV)")
        self.y_label = QLineEdit(options.y_label)
        self.y_label.setPlaceholderText("automatic (Intensity (unit))")
        self.tick_pt = QSpinBox()
        self.tick_pt.setRange(0, 24)
        self.tick_pt.setSpecialValueText("style")
        self.tick_pt.setValue(options.tick_font_pt)
        self.label_pt = QSpinBox()
        self.label_pt.setRange(0, 28)
        self.label_pt.setSpecialValueText("style")
        self.label_pt.setValue(options.label_font_pt)
        self.symbol = QSpinBox()
        self.symbol.setRange(0, 14)
        self.symbol.setSpecialValueText("style")
        self.symbol.setValue(options.symbol_size)
        self.envelope = QDoubleSpinBox()
        self.envelope.setRange(0.0, 6.0)
        self.envelope.setSingleStep(0.2)
        self.envelope.setSpecialValueText("style")
        self.envelope.setValue(options.envelope_width)
        self.fill = QSpinBox()
        self.fill.setRange(-1, 100)
        self.fill.setSpecialValueText("style")
        self.fill.setSuffix(" %")
        self.fill.setValue(options.fill_alpha)
        self.legend = QCheckBox("Show legend")
        self.legend.setChecked(options.show_legend)
        self.fills = QCheckBox("Fill the components")
        self.fills.setChecked(options.show_fills)
        self.center_labels = QCheckBox("Label the centre lines")
        self.center_labels.setChecked(options.show_center_labels)
        self.x_auto = QCheckBox("automatic")
        self.x_lo, self.x_hi = QDoubleSpinBox(), QDoubleSpinBox()
        self.y_auto = QCheckBox("automatic")
        self.y_lo, self.y_hi = QDoubleSpinBox(), QDoubleSpinBox()
        for box in (self.x_lo, self.x_hi):
            box.setRange(-10000.0, 10000.0)
            box.setDecimals(2)
        for box in (self.y_lo, self.y_hi):
            box.setRange(-1e9, 1e9)
            box.setDecimals(1)
        self.x_auto.setChecked(options.x_range is None)
        self.y_auto.setChecked(options.y_range is None)
        if options.x_range:
            self.x_lo.setValue(options.x_range[0])
            self.x_hi.setValue(options.x_range[1])
        if options.y_range:
            self.y_lo.setValue(options.y_range[0])
            self.y_hi.setValue(options.y_range[1])
        for auto, boxes in (
            (self.x_auto, (self.x_lo, self.x_hi)),
            (self.y_auto, (self.y_lo, self.y_hi)),
        ):
            for b in boxes:
                b.setEnabled(not auto.isChecked())
            auto.toggled.connect(lambda on, bs=boxes: [b.setEnabled(not on) for b in bs])

        form = QFormLayout()
        form.addRow("Title", self.title)
        form.addRow("X axis label", self.x_label)
        form.addRow("Y axis label", self.y_label)
        form.addRow("Tick label size (pt)", self.tick_pt)
        form.addRow("Axis label size (pt)", self.label_pt)
        form.addRow("Data symbol size", self.symbol)
        form.addRow("Envelope line width", self.envelope)
        form.addRow("Component fill opacity", self.fill)
        x_row = QHBoxLayout()
        x_row.addWidget(self.x_lo)
        x_row.addWidget(self.x_hi)
        x_row.addWidget(self.x_auto)
        form.addRow("X range (eV)", x_row)
        y_row = QHBoxLayout()
        y_row.addWidget(self.y_lo)
        y_row.addWidget(self.y_hi)
        y_row.addWidget(self.y_auto)
        form.addRow("Y range", y_row)
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok
            | QDialogButtonBox.StandardButton.Cancel
            | QDialogButtonBox.StandardButton.RestoreDefaults
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        buttons.button(QDialogButtonBox.StandardButton.RestoreDefaults).clicked.connect(
            self.restore_defaults
        )
        lay = QVBoxLayout(self)
        lay.addLayout(form)
        lay.addWidget(self.legend)
        lay.addWidget(self.fills)
        lay.addWidget(self.center_labels)
        lay.addWidget(buttons)

    def restore_defaults(self) -> None:
        self.title.clear()
        self.x_label.clear()
        self.y_label.clear()
        for box in (self.tick_pt, self.label_pt, self.symbol):
            box.setValue(0)
        self.envelope.setValue(0.0)
        self.fill.setValue(-1)
        for cb in (self.legend, self.fills, self.center_labels, self.x_auto, self.y_auto):
            cb.setChecked(True)

    def values(self) -> Any:
        from .plot_widget import PlotOptions

        def rng(
            auto: QCheckBox, lo: QDoubleSpinBox, hi: QDoubleSpinBox
        ) -> tuple[float, float] | None:
            if auto.isChecked() or lo.value() == hi.value():
                return None
            return (min(lo.value(), hi.value()), max(lo.value(), hi.value()))

        return PlotOptions(
            title=self.title.text().strip(),
            x_label=self.x_label.text().strip(),
            y_label=self.y_label.text().strip(),
            tick_font_pt=self.tick_pt.value(),
            label_font_pt=self.label_pt.value(),
            symbol_size=self.symbol.value(),
            envelope_width=self.envelope.value(),
            fill_alpha=self.fill.value(),
            show_legend=self.legend.isChecked(),
            show_fills=self.fills.isChecked(),
            show_center_labels=self.center_labels.isChecked(),
            x_range=rng(self.x_auto, self.x_lo, self.x_hi),
            y_range=rng(self.y_auto, self.y_lo, self.y_hi),
        )


class SeriesDialog(QDialog):
    """Composition of every loaded file against the sample order: a table, a plot
    (atomic percent per element with error bars) and CSV / Origin export."""

    def __init__(
        self,
        frame: pd.DataFrame,
        export: Any = None,
        parent: QWidget | None = None,
    ) -> None:
        import pyqtgraph as pg

        from ..automation.series import sample_labels, series_elements
        from ..export.plots import SERIES

        super().__init__(parent)
        self.setWindowTitle("Composition series")
        self.resize(1000, 640)
        self.frame = frame
        self.table = QTableWidget(len(frame.index), len(frame.columns))
        self.table.setHorizontalHeaderLabels([str(c) for c in frame.columns])
        self.table.verticalHeader().setVisible(False)
        for r, (_idx, row) in enumerate(frame.iterrows()):
            for c, value in enumerate(row):
                text = (
                    ""
                    if pd.isna(value)
                    else (f"{value:.2f}" if isinstance(value, float) else str(value))
                )
                self.table.setItem(r, c, QTableWidgetItem(text))
        self.table.resizeColumnsToContents()
        self.plot = pg.PlotWidget(background="#ffffff")
        item = self.plot.getPlotItem()
        for name in ("left", "bottom", "top", "right"):
            item.showAxis(name)
            ax = item.getAxis(name)
            ax.setPen(pg.mkPen("#000000"))
            ax.setTextPen(pg.mkPen("#000000"))
            ax.setStyle(tickLength=-6)
        item.getAxis("top").setStyle(showValues=False)
        item.getAxis("right").setStyle(showValues=False)
        item.setLabel("left", "Atomic concentration (%)", color="#000000")
        item.setLabel("bottom", "Sample", color="#000000")
        item.addLegend(offset=(-10, 10), labelTextColor="#000000")
        x = frame["index"].to_numpy(dtype=float)
        item.getAxis("bottom").setTicks([list(zip(x.tolist(), sample_labels(frame)))])
        self.curves = []
        for k, el in enumerate(series_elements(frame)):
            color = SERIES[k % len(SERIES)]
            y = frame[f"{el} at%"].to_numpy(dtype=float)
            ok = np.isfinite(y)
            curve = item.plot(
                x[ok],
                y[ok],
                pen=pg.mkPen(color, width=1.5),
                symbol="o",
                symbolSize=7,
                symbolPen=pg.mkPen(color, width=1.2),
                symbolBrush=pg.mkBrush("#ffffff"),
                name=el,
            )
            self.curves.append(curve)
            if f"{el} err" in frame.columns:
                err = frame[f"{el} err"].to_numpy(dtype=float)
                good = ok & np.isfinite(err)
                if good.any():
                    item.addItem(
                        pg.ErrorBarItem(
                            x=x[good],
                            y=y[good],
                            height=2 * err[good],
                            beam=0.15,
                            pen=pg.mkPen(color, width=1),
                        )
                    )
        # half a step of room on both sides so the first and last sample names show,
        # and atomic percent from zero
        if x.size:
            item.setXRange(float(x.min()) - 0.5, float(x.max()) + 0.5, padding=0.0)
            shares = [frame[c].to_numpy(dtype=float) for c in frame.columns if c.endswith(" at%")]
            top = max((float(np.nanmax(v)) for v in shares if np.isfinite(v).any()), default=100.0)
            item.setYRange(0.0, min(100.0, top * 1.12 + 1.0), padding=0.0)
        lay = QVBoxLayout(self)
        lay.addWidget(self.plot, 3)
        lay.addWidget(self.table, 2)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        buttons.rejected.connect(self.reject)
        if export is not None:
            to_csv = QPushButton("Export CSV…")
            to_csv.clicked.connect(lambda: export(False))
            to_origin = QPushButton("Export for Origin…")
            to_origin.clicked.connect(lambda: export(True))
            buttons.addButton(to_csv, QDialogButtonBox.ButtonRole.ActionRole)
            buttons.addButton(to_origin, QDialogButtonBox.ButtonRole.ActionRole)
        lay.addWidget(buttons)


class LinkDialog(QDialog):
    """Offset / ratio and tolerance of a component's centre and area links (the
    values a right-click link starts from are the current ones)."""

    def __init__(
        self, label: str, links: dict[str, ComponentLink], parent: QWidget | None = None
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle(f"Links of {label}")
        form = QFormLayout()
        self._rows: dict[str, tuple[str, QDoubleSpinBox, QDoubleSpinBox]] = {}
        for kind in ("center", "area"):
            link = links.get(kind)
            if link is None:
                continue
            value, tol = QDoubleSpinBox(), QDoubleSpinBox()
            if kind == "center":
                value.setRange(-100.0, 100.0)
                tol.setRange(0.0, 20.0)
                for box in (value, tol):
                    box.setDecimals(3)
                    box.setSingleStep(0.05)
                    box.setSuffix(" eV")
                caption = f"Centre = {link.target} +"
            else:
                value.setRange(0.0001, 10000.0)
                tol.setRange(0.0, 10000.0)
                for box in (value, tol):
                    box.setDecimals(4)
                    box.setSingleStep(0.01)
                caption = f"Area = {link.target} x"
            value.setValue(link.value)
            tol.setValue(link.tolerance)
            tol.setSpecialValueText("fixed")
            form.addRow(caption, value)
            form.addRow("free within +/-", tol)
            self._rows[kind] = (link.target, value, tol)
        note = QLabel(
            "A tolerance of 0 fixes the offset or ratio; otherwise the fit chooses it "
            "within the range."
        )
        note.setWordWrap(True)
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay = QVBoxLayout(self)
        lay.addLayout(form)
        lay.addWidget(note)
        lay.addWidget(buttons)

    def set_values(self, kind: str, value: float, tolerance: float) -> None:
        _target, v, t = self._rows[kind]
        v.setValue(value)
        t.setValue(tolerance)

    def links(self) -> dict[str, ComponentLink]:
        return {
            kind: ComponentLink(target, float(v.value()), float(t.value()))
            for kind, (target, v, t) in self._rows.items()
        }


class UPSDialog(QDialog):
    """Photon energy and Fermi level of a UPS spectrum before the cutoff is read."""

    SOURCES = (("He I (21.218 eV)", 21.218), ("He II (40.814 eV)", 40.814))

    def __init__(
        self, photon_energy: float | None, fermi_level: float, parent: QWidget | None = None
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("UPS: work function and ionization energy")
        self.source = QComboBox()
        for text, hv in self.SOURCES:
            self.source.addItem(text, hv)
        self.source.addItem("Other", None)
        self.hv = QDoubleSpinBox()
        self.hv.setRange(5.0, 2000.0)
        self.hv.setDecimals(3)
        self.hv.setSuffix(" eV")
        self.fermi = QDoubleSpinBox()
        self.fermi.setRange(-100.0, 2000.0)
        self.fermi.setDecimals(3)
        self.fermi.setSingleStep(0.01)
        self.fermi.setSuffix(" eV")
        self.fermi.setValue(fermi_level)
        self.valence = QCheckBox("Valence-band edge and ionization energy")
        self.valence.setChecked(True)
        self.source.currentIndexChanged.connect(self._source_changed)
        self.set_photon_energy(photon_energy if photon_energy is not None else 21.218)
        form = QFormLayout()
        form.addRow("Source", self.source)
        form.addRow("Photon energy", self.hv)
        form.addRow("Fermi level on the axis", self.fermi)
        form.addRow(self.valence)
        note = QLabel(
            "Fermi level: where the Fermi edge of a metal measured under the same sample "
            "bias appears on this spectrum's axis (0 when the axis is already referenced "
            "to it; its kinetic energy for a kinetic-energy spectrum)."
        )
        note.setWordWrap(True)
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay = QVBoxLayout(self)
        lay.addLayout(form)
        lay.addWidget(note)
        lay.addWidget(buttons)

    def _source_changed(self) -> None:
        hv = self.source.currentData()
        if hv is not None:
            self.hv.setValue(float(hv))
        self.hv.setEnabled(hv is None)

    def set_photon_energy(self, hv: float) -> None:
        for i in range(self.source.count()):
            data = self.source.itemData(i)
            if data is not None and abs(float(data) - hv) < 1e-3:
                self.source.setCurrentIndex(i)
                self._source_changed()
                return
        self.source.setCurrentIndex(self.source.count() - 1)
        self.hv.setValue(hv)
        self._source_changed()

    def values(self) -> dict[str, Any]:
        return {
            "photon_energy": float(self.hv.value()),
            "fermi_level": float(self.fermi.value()),
            "valence": self.valence.isChecked(),
        }


class BandOffsetDialog(QDialog):
    """Core levels and VBMs of two thick films and their interface (Kraut's method).

    Each value box lists what the session holds (fitted component centres for core
    levels, valence-band maxima found in the app for VBMs, REELS band gaps for the
    optional gaps) and also takes a typed number, ``932.40`` or ``932.40+-0.02``."""

    FIELDS = (
        ("a_core", "core", "Core level of thick A"),
        ("a_vbm", "vbm", "VBM of thick A"),
        ("a_gap", "gap", "Band gap of A (optional)"),
        ("b_core", "core", "Core level of thick B"),
        ("b_vbm", "vbm", "VBM of thick B"),
        ("b_gap", "gap", "Band gap of B (optional)"),
        ("interface_a", "core", "A core level at the interface"),
        ("interface_b", "core", "B core level at the interface"),
    )

    def __init__(
        self,
        core_choices: list[tuple[str, Any]],
        vbm_choices: list[tuple[str, Any]],
        gap_choices: list[tuple[str, Any]] | None = None,
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("Band offset (Kraut)")
        self.a_name, self.b_name = QLineEdit("A"), QLineEdit("B")
        self.boxes: dict[str, QComboBox] = {}
        self._choices: dict[str, dict[str, Any]] = {}
        form = QFormLayout()
        form.addRow("Material A", self.a_name)
        form.addRow("Material B", self.b_name)
        choices = {"core": core_choices, "vbm": vbm_choices, "gap": gap_choices or []}
        for key, kind, caption in self.FIELDS:
            box = QComboBox()
            box.setEditable(True)
            box.setMinimumContentsLength(34)
            items = choices[kind]
            self._choices[key] = dict(items)
            for text, _value in items:
                box.addItem(text)
            box.setCurrentIndex(-1)
            box.setEditText("")
            edit = box.lineEdit()
            if kind == "gap" and edit is not None:
                edit.setPlaceholderText("band gap in eV (optional)")
            self.boxes[key] = box
            form.addRow(caption, box)
        self.a_gap, self.b_gap = self.boxes["a_gap"], self.boxes["b_gap"]
        note = QLabel(
            "E_VBM(A) - E_VBM(B) = (C_A - V_A) - (C_B - V_B) - (C_A,int - C_B,int); "
            "positive: the valence-band maximum of A lies higher.  Pick a fitted component, "
            "VBM or REELS gap, or type a value such as 932.40+-0.02."
        )
        note.setWordWrap(True)
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay = QVBoxLayout(self)
        lay.addLayout(form)
        lay.addWidget(note)
        lay.addWidget(buttons)

    def set_value(self, key: str, text: str) -> None:
        self.boxes[key].setEditText(text)

    def values(self) -> dict[str, Any]:
        """Keyword arguments of :func:`~xps_autofit.automation.band_offset.kraut_offset`:
        a listed item gives its value, typed text is parsed there."""
        out: dict[str, Any] = {}
        for key, kind, _caption in self.FIELDS:
            text = self.boxes[key].currentText().strip()
            out[key] = self._choices[key].get(text, text)
            if kind == "gap" and not text:
                out[key] = None
        out["a_name"] = self.a_name.text().strip() or "A"
        out["b_name"] = self.b_name.text().strip() or "B"
        return out
