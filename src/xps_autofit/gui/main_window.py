"""Main window: sample tree | live plot | fit settings and tables, with a status lamp."""

from __future__ import annotations

import json
import re
import traceback
from collections.abc import Callable, Sequence
from dataclasses import replace
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import pandas as pd
from PySide6.QtCore import QDateTime, QSettings, Qt, QThread, QTimer, QUrl, Signal
from PySide6.QtGui import QAction, QActionGroup, QDesktopServices, QKeySequence
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QDockWidget,
    QFileDialog,
    QInputDialog,
    QLabel,
    QMainWindow,
    QMessageBox,
    QProgressBar,
    QScrollArea,
    QSplitter,
    QTabWidget,
    QToolBar,
    QWidget,
)

from .. import __version__
from ..automation.band_offset import BandOffset, BandOffsetError, Value, kraut_offset
from ..automation.batch_fitting import RunOptions, run_batch, write_region_outputs
from ..automation.charge_reference import pick_reference
from ..automation.edges import EdgeError
from ..automation.identify import Identification, identify_elements
from ..automation.model_selection import select_model, withhold
from ..automation.peak_detection import residual_peak
from ..automation.reels import REELSError, REELSResult, find_reels
from ..automation.series import composition_series, series_origin_columns
from ..automation.suggest import suggest_recipe
from ..automation.survey_quant import SurveyQuant, quantify_survey
from ..automation.ups import UPSResult, find_ups, ups_photon_energy
from ..automation.valence_band import VBEdge, VBEdgeError, find_vb_edge
from ..core.constraints import check_physical
from ..core.fitting import (
    LINK_KINDS,
    Component,
    ComponentLink,
    ComponentSpec,
    FitError,
    FitResult,
    check_link_cycles,
    fit_peaks,
    specs_from_result,
)
from ..core.preprocessing import (
    C1S_REFERENCE_WARNING,
    charge_issue,
    charge_reason,
    marked_charge,
)
from ..core.quantification import WITHHELD, QuantCorrection
from ..core.region import CandidateLine
from ..core.uncertainty import BootstrapResult, bootstrap
from ..database.binding_energies import suggest_assignments
from ..database.rsf_library import RsfLibrary, RsfLibraryError, load_rsf_library
from ..export.origin import (
    ORIGIN_COMPONENTS_SUFFIX,
    ORIGIN_SUFFIX,
    component_columns,
    fit_columns,
    open_in_origin,
    overlay_columns,
    spectrum_columns,
    write_origin_csv,
)
from ..readers import supported_extensions
from ..recipes import Recipe, builtin_recipe_names, load_recipe, save_recipe
from ..update_check import (
    RELEASES_URL,
    Fetcher,
    UpdateInfo,
    check_for_update,
    disabled_by_environment,
)
from .compat import pyside_refcount_warning
from .dialogs import (
    BandOffsetDialog,
    BatchDialog,
    ExportDialog,
    LinkDialog,
    PlotOptionsDialog,
    SeriesDialog,
    TableDialog,
    UPSDialog,
)
from .panels import (
    ComponentsTable,
    CompositionPanel,
    DiagnosticsPanel,
    FitSettingsPanel,
    LogPanel,
    ModelTable,
    SampleTree,
    StatusLamp,
)
from .plot_widget import PlotOptions, SpectrumPlot
from .session import RegionState, Session
from .session_file import SESSION_SUFFIX, restore_session, save_session, session_dict
from .theme import (
    DEFAULT_PLOT_STYLE,
    DEFAULT_THEME,
    PLOT_STYLE_NAMES,
    THEMES,
    apply_theme,
    current,
    plot_style,
)
from .workers import JobRunner

MAX_RECENT = 12
UPDATE_CHECK_INTERVAL_H = 24
UPDATE_CHECK_DELAY_MS = 1500


class UpdateCheckThread(QThread):
    """Runs the release check off the GUI thread; emits the result or ``None``."""

    done = Signal(object)

    def __init__(self, fetch: Fetcher | None = None, parent: Any = None) -> None:
        super().__init__(parent)
        self._fetch = fetch

    def run(self) -> None:
        try:
            info: UpdateInfo | None = check_for_update(fetch=self._fetch)
        except Exception:  # offline, rate limit, odd answer: nothing to show
            info = None
        self.done.emit(info)


class UpdateInstallThread(QThread):
    """Downloads, verifies (SHA-256) and unpacks a release off the GUI thread."""

    done = Signal(object)

    def __init__(self, updater: Any, release: Any, parent: Any = None) -> None:
        super().__init__(parent)
        self._updater = updater
        self._release = release

    def run(self) -> None:
        try:
            result: object = self._updater.prepare(self._release)
        except Exception as exc:  # reported in the GUI
            result = exc
        self.done.emit(result)


class MainWindow(QMainWindow):
    def __init__(
        self, synchronous_jobs: bool = False, auto_update_check: bool | None = None
    ) -> None:
        super().__init__()
        self.setWindowTitle(f"XPS AutoFit Studio  {__version__}")
        self.resize(1480, 900)
        self.setAcceptDrops(True)
        self.session = Session()
        self.runner = JobRunner(self, synchronous=synchronous_jobs)
        self.settings_store = QSettings("xps-autofit", "studio")
        self._current_key: str | None = None
        self._compare_keys: list[str] = []
        """Spectra shown together in the comparison view (empty: normal view)."""
        self._update_thread: UpdateCheckThread | None = None
        self.last_update_info: UpdateInfo | None = None
        self.last_identification: Identification | None = None
        self.survey_quant: dict[str, SurveyQuant] = {}
        self.vb_edges: dict[str, VBEdge] = {}
        self.ups_results: dict[str, UPSResult] = {}
        self.reels_results: dict[str, REELSResult] = {}
        self.band_offset_result: BandOffset | None = None
        """Valence-band edges found with Analysis > Valence-band edge, by spectrum key."""
        """Survey composition estimates by spectrum key (filled by IDENTIFY)."""

        # ---- theme and plot style (persisted) and the central plot
        self._theme = str(self.settings_store.value("ui/theme", DEFAULT_THEME))
        if self._theme not in THEMES:
            self._theme = DEFAULT_THEME
        self._plot_style = str(self.settings_store.value("ui/plot_style", DEFAULT_PLOT_STYLE))
        if self._plot_style not in PLOT_STYLE_NAMES:
            self._plot_style = DEFAULT_PLOT_STYLE
        app = QApplication.instance()
        if isinstance(app, QApplication) and current().name != self._theme:
            apply_theme(app, self._theme)
        self.plot = SpectrumPlot(
            style=plot_style(self._plot_style), options=self._load_plot_options()
        )
        self.setCentralWidget(self.plot)

        # ---- left dock: samples
        self.tree = SampleTree()
        self._dock("SAMPLES", self.tree, Qt.DockWidgetArea.LeftDockWidgetArea, 420)

        # ---- right dock: settings + tables
        self.settings = FitSettingsPanel()
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(self.settings)
        self.components = ComponentsTable()
        self.models = ModelTable()
        self.diagnostics = DiagnosticsPanel()
        tabs = QTabWidget()
        tabs.addTab(self.components, "Components")
        tabs.addTab(self.models, "Models")
        tabs.addTab(self.diagnostics, "Diagnostics")
        self.composition = CompositionPanel()
        tabs.addTab(self.composition, "Composition")
        self.tabs = tabs
        splitter = QSplitter(Qt.Orientation.Vertical)
        splitter.addWidget(scroll)
        splitter.addWidget(tabs)
        splitter.setStretchFactor(0, 1)
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([430, 380])
        self._dock("FIT SETTINGS", splitter, Qt.DockWidgetArea.RightDockWidgetArea, 430)

        # ---- bottom dock: log
        self.log_panel = LogPanel()
        self._dock("LOG", self.log_panel, Qt.DockWidgetArea.BottomDockWidgetArea, 0, height=120)

        # ---- toolbar, menus, status bar
        self._build_toolbar()
        self._build_menus()
        self.lamp = StatusLamp()
        self.progress = QProgressBar()
        self.progress.setRange(0, 0)
        self.progress.setVisible(False)
        self.progress.setMaximumWidth(140)
        self.status_text = QLabel("Open a spectrum to begin")
        self.cursor_label = QLabel("")
        self.cursor_label.setObjectName("cursor")
        self.cursor_label.setMinimumWidth(230)
        self.update_label = QLabel("")
        self.update_label.setObjectName("update")
        self.update_label.setOpenExternalLinks(True)
        self.update_label.setVisible(False)
        self.statusBar().addWidget(self.lamp)
        self.statusBar().addWidget(self.status_text, 1)
        self.statusBar().addPermanentWidget(self.update_label)
        self.statusBar().addPermanentWidget(self.cursor_label)
        self.statusBar().addPermanentWidget(self.progress)

        # ---- wiring
        self.session.spectraChanged.connect(self._refresh_tree)
        self.session.resultChanged.connect(self._on_result_changed)
        self.session.message.connect(self.log)
        self.tree.spectrumSelected.connect(self.select_key)
        self.tree.spectrumRenamed.connect(self.rename_spectrum)
        self.tree.selectionKeysChanged.connect(self._on_tree_selection)
        self.plot.centerDragged.connect(self._on_center_dragged)
        self.plot.cursorMoved.connect(self._on_cursor_moved)
        self.components.componentEdited.connect(self._on_component_edited)
        self.components.componentLocked.connect(self._on_component_locked)
        self.components.componentLinked.connect(self.link_component)
        self.components.linkEditRequested.connect(self.edit_links_dialog)
        self.components.componentRenamed.connect(self.rename_component)
        self.models.modelPicked.connect(self._show_model)
        self.settings.recipe_combo.currentIndexChanged.connect(self._on_recipe_combo)
        self.runner.started.connect(self._job_started)
        self.runner.stopped.connect(self._job_stopped)
        self.settings.set_recipes(builtin_recipe_names())
        self.diagnostics.display(None)
        self._rebuild_recent_menu()
        self.log(
            f"XPS AutoFit Studio {__version__} ready. Formats: {', '.join(supported_extensions())}"
        )
        warning = pyside_refcount_warning()
        if warning:
            self.log(f"WARNING: {warning}")
        saved_library = str(self.settings_store.value("quant/rsf_library", "") or "")
        if saved_library:
            self.load_rsf_library_file(saved_library, persist=False)
        if auto_update_check is None:
            auto_update_check = not synchronous_jobs
        if auto_update_check and self.update_check_due():
            QTimer.singleShot(UPDATE_CHECK_DELAY_MS, lambda: self.check_for_updates(manual=False))

    # ------------------------------------------------------------------ layout
    def _dock(
        self, title: str, widget: QWidget, area: Qt.DockWidgetArea, width: int, height: int = 0
    ) -> QDockWidget:
        dock = QDockWidget(title, self)
        dock.setFeatures(QDockWidget.DockWidgetFeature.DockWidgetMovable)
        dock.setWidget(widget)
        if width:
            widget.setMinimumWidth(width)
        if height:
            widget.setMinimumHeight(height)
        self.addDockWidget(area, dock)
        return dock

    def _build_toolbar(self) -> None:
        bar = QToolBar("Main")
        bar.setMovable(False)
        bar.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        self.addToolBar(bar)
        self.act_open = QAction("Open files…", self)
        self.act_open.setShortcut(QKeySequence.StandardKey.Open)
        self.act_open.triggered.connect(self.open_files_dialog)
        self.act_open_folder = QAction("Open folder…", self)
        self.act_open_folder.triggered.connect(self.open_folder_dialog)
        self.act_save_session = QAction("Save session…", self)
        self.act_save_session.setShortcut(QKeySequence.StandardKey.Save)
        self.act_save_session.setToolTip(
            "Write the open files, titles, charge shifts, recipe and fits to a .xpsession file"
        )
        self.act_save_session.triggered.connect(self.save_session_dialog)
        self.act_open_session = QAction("Open session…", self)
        self.act_open_session.setShortcut("Ctrl+Shift+O")
        self.act_open_session.setToolTip("Reload the files of a session and rebuild its fits")
        self.act_open_session.triggered.connect(self.open_session_dialog)
        self.act_save_recipe = QAction("Save settings as recipe…", self)
        self.act_save_recipe.setToolTip(
            "Write the panel's region (optionally with the fitted components as candidate "
            "states) and the other regions of the current recipe to a YAML recipe"
        )
        self.act_save_recipe.triggered.connect(self.save_recipe_dialog)
        self.act_plot_options = QAction("Plot options…", self)
        self.act_plot_options.setShortcut("Ctrl+Shift+P")
        self.act_plot_options.setToolTip(
            "Title, axis labels, font and symbol sizes, legend, fills and axis ranges"
        )
        self.act_plot_options.triggered.connect(self.plot_options_dialog)
        self.act_fit = QAction("AUTO FIT", self)
        self.act_fit.setShortcut("F5")
        self.act_fit.triggered.connect(lambda: self.auto_fit())
        self.act_fit_all = QAction("FIT ALL", self)
        self.act_fit_all.setShortcut("Shift+F5")
        self.act_fit_all.setToolTip(
            "Queue an automatic fit for every loaded spectrum (recipe region by energy "
            "range; the panel settings for the selected one)"
        )
        self.act_fit_all.triggered.connect(lambda: self.fit_all())
        self.act_align = QAction("ALIGN", self)
        self.act_align.setShortcut("Ctrl+Shift+A")
        self.act_align.setToolTip(
            "Charge correction: shift every spectrum of this file so the selected "
            "component sits at the reference energy, then refit them"
        )
        self.act_align.triggered.connect(self.align_charge_dialog)
        self.act_undo = QAction("Undo", self)
        self.act_undo.setShortcut(QKeySequence.StandardKey.Undo)
        self.act_undo.triggered.connect(lambda: self.undo())
        self.act_redo = QAction("Redo", self)
        self.act_redo.setShortcut(QKeySequence.StandardKey.Redo)
        self.act_redo.triggered.connect(lambda: self.redo())
        self.act_refit = QAction("REFIT", self)
        self.act_refit.setShortcut("F6")
        self.act_refit.triggered.connect(lambda: self.refit())
        self.act_add = QAction("+ Component", self)
        self.act_add.triggered.connect(self.add_component)
        self.act_remove = QAction("- Component", self)
        self.act_remove.triggered.connect(self.remove_component)
        self.act_uncertainty = QAction("UNCERTAINTY", self)
        self.act_uncertainty.setShortcut("F7")
        self.act_uncertainty.setToolTip(
            "Bootstrap the displayed fit: standard deviations and 95 % intervals"
        )
        self.act_uncertainty.triggered.connect(lambda: self.run_uncertainty())
        self.act_batch = QAction("BATCH", self)
        self.act_batch.setShortcut("Ctrl+B")
        self.act_batch.triggered.connect(self.batch_dialog)
        self.act_export = QAction("EXPORT", self)
        self.act_export.setShortcut("Ctrl+E")
        self.act_export.triggered.connect(self.export_dialog)
        self.act_reset_view = QAction("Reset view", self)
        self.act_reset_view.setShortcut("Home")
        self.act_reset_view.triggered.connect(self.plot.reset_view)
        self.act_report = QAction("Export report (PDF)…", self)
        self.act_report.setShortcut("Ctrl+Alt+R")
        self.act_report.setToolTip(
            "One PDF for the current file: summary, composition and a page per fitted region"
        )
        self.act_report.triggered.connect(self.export_report_dialog)
        self.act_export_origin = QAction("Export for Origin…", self)
        self.act_export_origin.setShortcut("Ctrl+Alt+E")
        self.act_export_origin.setToolTip(
            "CSV with Origin's Long Name / Units / Comments rows (fit curves and components, "
            "or the spectra of the comparison view); opened in Origin when it is installed"
        )
        self.act_export_origin.triggered.connect(self.export_origin_dialog)
        self.act_save_plot = QAction("Save plot image…", self)
        self.act_save_plot.setShortcut("Ctrl+Shift+S")
        self.act_save_plot.triggered.connect(self.save_plot_dialog)
        self.act_remove_spectrum = QAction("Remove spectrum", self)
        self.act_remove_spectrum.setShortcut(QKeySequence.StandardKey.Delete)
        self.act_remove_spectrum.triggered.connect(self.remove_current_spectrum)
        self.act_copy_table = QAction("Copy table", self)
        self.act_copy_table.setShortcut("Ctrl+Shift+C")
        self.act_copy_table.triggered.connect(self.copy_current_table)
        self.act_identify = QAction("IDENTIFY", self)
        self.act_identify.setShortcut("F8")
        self.act_identify.setToolTip(
            "Survey: list the elements whose lines explain the peaks and mark them"
        )
        self.act_identify.triggered.connect(lambda: self.identify_current())
        self.act_rsf_library = QAction("RSF library…", self)
        self.act_rsf_library.setToolTip(
            "Load the instrument's sensitivity factors (CSV element,line,rsf or YAML); "
            "they replace the recipe's and the Scofield values in the Composition tab"
        )
        self.act_rsf_library.triggered.connect(self.rsf_library_dialog)
        self.act_clear_rsf_library = QAction("Use the recipe's RSFs", self)
        self.act_clear_rsf_library.triggered.connect(self.clear_rsf_library)
        self.act_series = QAction("Composition series…", self)
        self.act_series.setShortcut("Ctrl+Shift+T")
        self.act_series.setToolTip(
            "Atomic percent of every loaded file against the sample order (depth profile, "
            "ageing series): table, plot, CSV and Origin export"
        )
        self.act_series.triggered.connect(self.composition_series_dialog)
        self.act_vbm = QAction("Valence-band edge (VBM)", self)
        self.act_vbm.setShortcut("Ctrl+Shift+V")
        self.act_vbm.setToolTip(
            "Valence-band maximum of the selected spectrum: a line through the leading "
            "edge meets a line through the baseline below it"
        )
        self.act_vbm.triggered.connect(lambda: self.valence_band_edge())
        self.act_vbm_figure = QAction("Save VBM figure…", self)
        self.act_vbm_figure.setToolTip(
            "The valence band with both lines and the VBM as an Origin-style figure "
            "(PNG, SVG or PDF by the file extension)"
        )
        self.act_vbm_figure.triggered.connect(self.save_vbm_figure_dialog)
        self.act_ups = QAction("UPS: work function and ionization energy…", self)
        self.act_ups.setShortcut("Ctrl+Shift+U")
        self.act_ups.setToolTip(
            "Secondary-electron cutoff of the selected UPS spectrum (work function = h nu - "
            "cutoff) and, from its valence edge, the ionization energy"
        )
        self.act_ups.triggered.connect(self.ups_dialog)
        self.act_ups_figure = QAction("Save UPS figure…", self)
        self.act_ups_figure.setToolTip("The cutoff and valence-edge panels (PNG, SVG or PDF)")
        self.act_ups_figure.triggered.connect(self.save_ups_figure_dialog)
        self.act_reels = QAction("REELS: band gap…", self)
        self.act_reels.setShortcut("Ctrl+Shift+G")
        self.act_reels.setToolTip(
            "Band gap of the selected REELS spectrum: the onset of the loss spectrum after "
            "the mirrored elastic peak, by linear extrapolation and by a threshold fit"
        )
        self.act_reels.triggered.connect(lambda: self.reels_analysis())
        self.act_reels_figure = QAction("Save REELS figure…", self)
        self.act_reels_figure.setToolTip("The loss spectrum and the onset panels (PNG, SVG or PDF)")
        self.act_reels_figure.triggered.connect(self.save_reels_figure_dialog)
        self.act_band_offset = QAction("Band offset (Kraut)…", self)
        self.act_band_offset.setToolTip(
            "Valence- and conduction-band offsets of a heterojunction from the core levels "
            "and VBMs of both thick films and both core levels at the interface"
        )
        self.act_band_offset.triggered.connect(self.band_offset_dialog)
        self.act_band_diagram = QAction("Save band diagram…", self)
        self.act_band_diagram.triggered.connect(self.save_band_diagram_dialog)
        self.act_suggest = QAction("Suggest recipe from survey…", self)
        self.act_suggest.setToolTip(
            "After IDENTIFY: write a recipe with one region per element (range, doublet, RSF)"
        )
        self.act_suggest.triggered.connect(self.suggest_recipe_dialog)
        self.act_rename_spectrum = QAction("Rename spectrum…", self)
        self.act_rename_spectrum.setShortcut("F2")
        self.act_rename_spectrum.setToolTip(
            "Title of the selected spectrum: tree, plot, exported figure and project file"
        )
        self.act_rename_spectrum.triggered.connect(self.rename_current_spectrum_dialog)
        self.act_rename_component = QAction("Rename component…", self)
        self.act_rename_component.setShortcut("Shift+F2")
        self.act_rename_component.setToolTip(
            "Name of the selected component (its doublet partner follows); no refit"
        )
        self.act_rename_component.triggered.connect(self.rename_component_dialog)
        for a in (self.act_open, self.act_open_folder):
            bar.addAction(a)
        bar.addSeparator()
        for a in (
            self.act_fit,
            self.act_fit_all,
            self.act_refit,
            self.act_add,
            self.act_remove,
            self.act_uncertainty,
            self.act_identify,
            self.act_align,
        ):
            bar.addAction(a)
        bar.addSeparator()
        for a in (self.act_batch, self.act_export):
            bar.addAction(a)
        for a in (self.act_fit, self.act_batch):
            w = bar.widgetForAction(a)
            if w is not None:
                w.setObjectName("primary")
        self.toolbar = bar

    def _build_menus(self) -> None:
        m_file = self.menuBar().addMenu("&File")
        m_file.addAction(self.act_open)
        m_file.addAction(self.act_open_folder)
        self.menu_recent = m_file.addMenu("Recent files")
        m_file.addSeparator()
        m_file.addAction(self.act_open_session)
        m_file.addAction(self.act_save_session)
        m_file.addAction(self.act_save_recipe)
        m_file.addSeparator()
        m_file.addAction(self.act_remove_spectrum)
        m_file.addSeparator()
        m_file.addAction(self.act_export)
        m_file.addAction(self.act_export_origin)
        m_file.addAction(self.act_report)
        m_file.addAction(self.act_save_plot)
        m_file.addSeparator()
        quit_action = QAction("Quit", self)
        quit_action.setShortcut(QKeySequence.StandardKey.Quit)
        quit_action.triggered.connect(self.close)
        m_file.addAction(quit_action)
        m_edit = self.menuBar().addMenu("&Edit")
        for a in (self.act_undo, self.act_redo):
            m_edit.addAction(a)
        m_edit.addSeparator()
        for a in (self.act_rename_spectrum, self.act_rename_component, self.act_remove_spectrum):
            m_edit.addAction(a)
        m_an = self.menuBar().addMenu("&Analysis")
        for a in (
            self.act_fit,
            self.act_fit_all,
            self.act_refit,
            self.act_add,
            self.act_remove,
            self.act_uncertainty,
            self.act_identify,
            self.act_suggest,
            self.act_vbm,
            self.act_vbm_figure,
            self.act_ups,
            self.act_ups_figure,
            self.act_reels,
            self.act_reels_figure,
            self.act_band_offset,
            self.act_band_diagram,
            self.act_series,
            self.act_rsf_library,
            self.act_clear_rsf_library,
            self.act_align,
            self.act_batch,
        ):
            m_an.addAction(a)
        m_view = self.menuBar().addMenu("&View")
        m_view.addAction(self.act_reset_view)
        m_view.addAction(self.act_copy_table)
        m_view.addSeparator()
        # Comparison view (two or more spectra selected in SAMPLES)
        self.compare_group = QActionGroup(self)
        self.act_norm_none = QAction("Compare: raw intensities", self)
        self.act_norm_max = QAction("Compare: normalise to maximum", self)
        self.act_norm_area = QAction("Compare: normalise to area", self)
        for a in (self.act_norm_none, self.act_norm_max, self.act_norm_area):
            a.setCheckable(True)
            self.compare_group.addAction(a)
            m_view.addAction(a)
            a.triggered.connect(lambda _c=False: self._redraw_compare())
        self.act_norm_none.setChecked(True)
        self.act_stack = QAction("Compare: stack with offset", self)
        self.act_stack.setCheckable(True)
        self.act_stack.setToolTip("Waterfall: each spectrum offset by half the largest range")
        self.act_stack.toggled.connect(lambda _on: self._redraw_compare())
        m_view.addAction(self.act_stack)
        m_view.addSeparator()
        # Theme and plot style (both persisted)
        m_theme = m_view.addMenu("Theme")
        self.theme_group = QActionGroup(self)
        self.theme_actions: dict[str, QAction] = {}
        for name, label in (("dark", "Dark (instrument)"), ("light", "Light")):
            action = QAction(label, self)
            action.setCheckable(True)
            action.setChecked(name == self.theme_name())
            action.triggered.connect(lambda _c=False, n=name: self.set_theme(n))
            self.theme_group.addAction(action)
            m_theme.addAction(action)
            self.theme_actions[name] = action
        m_style = m_view.addMenu("Plot style")
        self.plot_style_group = QActionGroup(self)
        self.plot_style_actions: dict[str, QAction] = {}
        for name, label in (
            ("origin", "Origin-style (publication)"),
            ("instrument", "Instrument (follows the theme)"),
        ):
            action = QAction(label, self)
            action.setCheckable(True)
            action.setChecked(name == self.plot_style_name())
            action.triggered.connect(lambda _c=False, n=name: self.set_plot_style(n))
            self.plot_style_group.addAction(action)
            m_style.addAction(action)
            self.plot_style_actions[name] = action
        m_view.addAction(self.act_plot_options)
        m_help = self.menuBar().addMenu("&Help")
        self.act_check_updates = QAction("Check for updates…", self)
        self.act_check_updates.triggered.connect(lambda: self.check_for_updates(manual=True))
        m_help.addAction(self.act_check_updates)
        self.act_auto_updates = QAction("Check for updates at startup", self)
        self.act_auto_updates.setCheckable(True)
        self.act_auto_updates.setChecked(self.update_check_enabled())
        self.act_auto_updates.toggled.connect(
            lambda on: self.settings_store.setValue("update_check/enabled", bool(on))
        )
        m_help.addAction(self.act_auto_updates)
        self.act_auto_install = QAction("Install updates automatically", self)
        self.act_auto_install.setCheckable(True)
        self.act_auto_install.setChecked(self.auto_install_enabled())
        self.act_auto_install.setToolTip(
            "Installed copies: download a newer release in the background, verify it against "
            "SHA256SUMS.txt and install it when the program closes"
        )
        self.act_auto_install.toggled.connect(
            lambda on: self.settings_store.setValue("update_check/auto_install", bool(on))
        )
        m_help.addAction(self.act_auto_install)
        releases = QAction("Release notes and installers", self)
        releases.triggered.connect(lambda: QDesktopServices.openUrl(QUrl(RELEASES_URL)))
        m_help.addAction(releases)
        m_help.addSeparator()
        about = QAction("About", self)
        about.triggered.connect(
            lambda: QMessageBox.about(
                self,
                "XPS AutoFit Studio",
                f"XPS AutoFit Studio {__version__}\nAutomated, reproducible XPS peak fitting.\n"
                "Engine: NumPy, SciPy, lmfit. Interface: PySide6, PyQtGraph.",
            )
        )
        m_help.addAction(about)

    # ------------------------------------------------------------ theme / style
    def theme_name(self) -> str:
        """The theme in use (``"dark"`` or ``"light"``)."""
        return self._theme

    def plot_style_name(self) -> str:
        """The plot style in use (``"origin"`` or ``"instrument"``)."""
        return self._plot_style

    def set_theme(self, name: str, persist: bool = True) -> str:
        """Switch between the dark and light themes; the plot follows if it is in
        the instrument style.  Returns the theme applied."""
        if name not in THEMES:
            raise ValueError(f"unknown theme {name!r}; choose from {sorted(THEMES)}")
        app = QApplication.instance()
        if isinstance(app, QApplication):
            apply_theme(app, name)
        self._theme = name
        if persist:
            self.settings_store.setValue("ui/theme", name)
        action = getattr(self, "theme_actions", {}).get(name)
        if action is not None and not action.isChecked():
            action.setChecked(True)
        if self.plot_style_name() == "instrument":  # the origin look does not follow the theme
            self.plot.set_style(plot_style("instrument", current()))
        self.log(f"theme: {name}")
        return name

    def set_plot_style(self, name: str, persist: bool = True) -> str:
        """``"origin"`` (publication look) or ``"instrument"`` (follows the theme)."""
        if name not in PLOT_STYLE_NAMES:
            raise ValueError(f"unknown plot style {name!r}; choose from {PLOT_STYLE_NAMES}")
        self._plot_style = name
        if persist:
            self.settings_store.setValue("ui/plot_style", name)
        action = getattr(self, "plot_style_actions", {}).get(name)
        if action is not None and not action.isChecked():
            action.setChecked(True)
        self.plot.set_style(plot_style(name, current()))
        self.log(f"plot style: {name}")
        return name

    # ------------------------------------------------------------------ logging
    def log(self, text: str) -> None:
        self.log_panel.log(text)
        self.status_text.setText(text.splitlines()[0][:160])

    def closeEvent(self, event: Any) -> None:  # noqa: N802 - Qt API
        self.plot.shutdown()
        thread = self._update_thread
        if thread is not None and thread.isRunning():
            thread.wait(2000)
        super().closeEvent(event)

    # ------------------------------------------------------------- update check
    def update_check_enabled(self) -> bool:
        raw = self.settings_store.value("update_check/enabled", True)
        if isinstance(raw, str):
            return raw.lower() not in ("false", "0", "")
        return bool(raw)

    def auto_install_enabled(self) -> bool:
        raw = self.settings_store.value("update_check/auto_install", True)
        if isinstance(raw, str):
            return raw.lower() not in ("false", "0", "")
        return bool(raw)

    def _self_updater(self) -> Any:
        """The installer-aware updater (selfupdate.py), created on first use."""
        if getattr(self, "_updater", None) is None:
            from .. import selfupdate

            self._updater = selfupdate.Updater(
                selfupdate.App(
                    repo="jongsu-king/xps-autofit-studio",
                    name="XPS AutoFit Studio",
                    version=__version__,
                    env_prefix="XPS_AUTOFIT",
                    pip_name="xps-autofit",
                )
            )
            self._updater.cleanup()
        return self._updater

    def _release_for(self, info: UpdateInfo) -> Any:
        from .. import selfupdate

        return selfupdate.Release(
            version=info.latest,
            newer=info.is_newer,
            page=info.url,
            assets=dict(info.assets),
            notes=info.notes,
            published=info.published,
        )

    def can_self_install(self, info: UpdateInfo) -> bool:
        """True for an installed copy (installer, DMG, archive, .deb) whose release has
        a file for this computer and a SHA256SUMS.txt."""
        if self.runner.synchronous:
            return False
        try:
            return bool(self._self_updater().can_install(self._release_for(info)))
        except Exception:
            return False

    def install_update(self, info: UpdateInfo, manual: bool) -> None:
        """Download, verify and stage ``info`` in the background; ask to restart when ready."""
        if getattr(self, "_install_thread", None) is not None:
            return
        self.log(f"downloading {info.latest} for this computer…")
        self.update_label.setText(f"↓ Downloading {info.latest}…")
        self.update_label.setVisible(True)
        thread = UpdateInstallThread(self._self_updater(), self._release_for(info), self)
        thread.done.connect(lambda result, i=info, m=manual: self._update_installed(result, i, m))
        thread.finished.connect(self._install_thread_finished)
        self._install_thread: UpdateInstallThread | None = thread
        thread.start()

    def _install_thread_finished(self) -> None:
        thread, self._install_thread = getattr(self, "_install_thread", None), None
        if thread is not None:
            thread.deleteLater()

    def _update_installed(self, result: object, info: UpdateInfo, manual: bool) -> None:
        if isinstance(result, Exception):
            self.log(f"update {info.latest} could not be prepared: {result}")
            self.show_update(info)
            if manual:
                QMessageBox.warning(
                    self, "Update", f"The update could not be prepared:\n{result}\n\n{info.url}"
                )
            return
        self.update_label.setText(f"↑ {info.latest} ready - installs when you close")
        self.update_label.setToolTip("Verified against SHA256SUMS.txt")
        self.log(f"update {info.latest} downloaded and verified; installs on exit")
        answer = QMessageBox.question(
            self,
            "Update ready",
            f"XPS AutoFit Studio {info.latest} has been downloaded and verified (SHA-256).\n\n"
            "Restart now to finish updating? If you choose No, it is installed when you "
            "close the program.",
        )
        if answer == QMessageBox.StandardButton.Yes and self._self_updater().apply_now(True):
            app = QApplication.instance()
            if app is not None:
                QTimer.singleShot(50, app.quit)

    def update_check_due(self) -> bool:
        """Startup check wanted, not disabled by the environment, and not done recently."""
        if disabled_by_environment() or not self.update_check_enabled():
            return False
        last = self.settings_store.value("update_check/last", "")
        if isinstance(last, str) and last:
            then = QDateTime.fromString(last, Qt.DateFormat.ISODate)
            if then.isValid():
                hours = then.secsTo(QDateTime.currentDateTimeUtc()) / 3600.0
                return hours >= UPDATE_CHECK_INTERVAL_H
        return True

    def check_for_updates(self, manual: bool = True, fetch: Fetcher | None = None) -> bool:
        """Ask GitHub for the latest release; the result arrives in ``_update_checked``."""
        if self.runner.synchronous:
            try:
                info: UpdateInfo | None = check_for_update(fetch=fetch)
            except Exception:
                info = None
            self._update_checked(info, manual)
            return True
        if self._update_thread is not None and self._update_thread.isRunning():
            return False
        thread = UpdateCheckThread(fetch, self)
        thread.done.connect(lambda info, m=manual: self._update_checked(info, m))
        thread.finished.connect(self._update_thread_finished)
        self._update_thread = thread
        if manual:
            self.log("checking GitHub for a newer release…")
        thread.start()
        return True

    def _update_thread_finished(self) -> None:
        thread, self._update_thread = self._update_thread, None
        if thread is not None:
            thread.deleteLater()

    def _update_checked(self, info: UpdateInfo | None, manual: bool) -> None:
        self.last_update_info = info
        if info is None:
            if manual:
                QMessageBox.information(
                    self,
                    "Check for updates",
                    "The release information could not be retrieved (offline, or GitHub "
                    f"did not answer).\n\nReleases: {RELEASES_URL}",
                )
            else:
                self.log("update check: GitHub not reachable; will try again later")
            return
        self.settings_store.setValue(
            "update_check/last", QDateTime.currentDateTimeUtc().toString(Qt.DateFormat.ISODate)
        )
        skipped = str(self.settings_store.value("update_check/skip_version", ""))
        if not info.is_newer:
            self.update_label.setVisible(False)
            if manual:
                QMessageBox.information(
                    self,
                    "Check for updates",
                    f"XPS AutoFit Studio {info.current} is up to date "
                    f"(latest release {info.latest}).",
                )
            else:
                self.log(f"update check: {info.current} is the latest release")
            return
        if not manual and skipped == info.latest:
            self.log(f"update check: {info.latest} available (skipped by you)")
            return
        if not manual and self.auto_install_enabled() and self.can_self_install(info):
            self.install_update(info, manual=False)
            return
        self.show_update(info)
        if manual:
            self._update_dialog(info)

    def show_update(self, info: UpdateInfo) -> None:
        """Put a clickable notice in the status bar and a line in the log."""
        asset = info.platform_asset
        url = asset[1] if asset else info.url
        self.update_label.setText(
            f'<a href="{url}" style="color:#e0b35a;text-decoration:none">'
            f"↑ Update {info.latest} available</a>"
        )
        self.update_label.setToolTip(
            f"You have {info.current}. Click to open " + (asset[0] if asset else "the release page")
        )
        self.update_label.setVisible(True)
        self.log(f"update available: {info.latest} (installed {info.current}) - {info.url}")

    def _update_dialog(self, info: UpdateInfo) -> None:
        asset = info.platform_asset
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Icon.Information)
        box.setWindowTitle("Update available")
        box.setText(f"XPS AutoFit Studio {info.latest} is available (you have {info.current}).")
        detail = f"Release page: {info.url}"
        if asset:
            detail += f"\nInstaller for this computer: {asset[0]}"
        else:
            detail += '\nUpgrade with: pip install -U "xps-autofit[gui]"'
        if info.notes:
            detail += "\n\n" + info.notes[:1500]
        box.setDetailedText(detail)
        installable = self.can_self_install(info)
        download = box.addButton(
            "Download and install" if installable else "Download", QMessageBox.ButtonRole.AcceptRole
        )
        skip = box.addButton("Skip this version", QMessageBox.ButtonRole.DestructiveRole)
        box.addButton("Later", QMessageBox.ButtonRole.RejectRole)
        box.exec()
        clicked = box.clickedButton()
        if clicked is download and installable:
            self.install_update(info, manual=True)
        elif clicked is download:
            QDesktopServices.openUrl(QUrl(asset[1] if asset else info.url))
        elif clicked is skip:
            self.settings_store.setValue("update_check/skip_version", info.latest)
            self.update_label.setVisible(False)
            self.log(f"update check: {info.latest} will not be announced again")

    def _job_actions(self) -> tuple[QAction, ...]:
        return (
            self.act_fit,
            self.act_refit,
            self.act_batch,
            self.act_export,
            self.act_uncertainty,
            self.act_identify,
            self.act_rename_spectrum,
            self.act_rename_component,
            self.act_fit_all,
            self.act_align,
            self.act_undo,
            self.act_redo,
        )

    def _job_started(self, label: str) -> None:
        self.progress.setVisible(True)
        self.lamp.set_state("running", f"RUNNING: {label.upper()}")
        for a in self._job_actions():
            a.setEnabled(False)

    def _job_stopped(self) -> None:
        self.progress.setVisible(False)
        for a in self._job_actions():
            a.setEnabled(True)
        if self.lamp.state == "running":
            self.lamp.set_state("idle")

    def _on_cursor_moved(self, energy: float, intensity: float) -> None:
        self.cursor_label.setText(f"E {energy:9.3f} eV   I {intensity:12.1f}")

    def _error(self, text: str) -> None:
        self.lamp.set_state("error")
        self.log("error: " + text.strip().splitlines()[-1])
        self.log_panel.log(text)

    # ------------------------------------------------------------------ files
    # -------------------------------------------------------------- plot options
    def _load_plot_options(self) -> PlotOptions:
        raw = self.settings_store.value("ui/plot_options", "")
        if not raw:
            return PlotOptions()
        try:
            return PlotOptions.from_dict(json.loads(str(raw)))
        except (ValueError, TypeError, KeyError):
            return PlotOptions()

    def plot_options_dialog(self) -> None:
        dlg = PlotOptionsDialog(self.plot.options, self)
        if dlg.exec():
            self.apply_plot_options(dlg.values())

    def apply_plot_options(self, options: PlotOptions, persist: bool = True) -> None:
        """Title, labels, sizes, legend, fills and ranges of the live plot."""
        self.plot.set_options(options)
        if persist:
            self.settings_store.setValue("ui/plot_options", json.dumps(options.to_dict()))
        changed = [k for k, v in options.to_dict().items() if v != getattr(PlotOptions(), k)]
        self.log("plot options: " + (", ".join(changed) if changed else "defaults"))

    # ------------------------------------------------------------- recipe saving
    def save_recipe_dialog(self) -> None:
        cur = self.current()
        if cur is None:
            self.log("select a spectrum first: the recipe is built from its panel settings")
            return
        key, item = cur
        default = Path(str(self.settings_store.value("last_dir", str(Path.home()))))
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Save settings as recipe",
            str(default / f"{item.path.stem}_recipe.yaml"),
            "Recipe (*.yaml)",
        )
        if not path:
            return
        include = False
        st = self.session.results.get(key)
        if st is not None and st.result is not None:
            answer = QMessageBox.question(
                self,
                "Candidate states",
                "Add the fitted components as candidate states (centre windows of "
                "±0.5 eV) and fix the component count?",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.Yes,
            )
            include = answer == QMessageBox.StandardButton.Yes
        self.save_recipe_file(path, include_components=include)

    def save_recipe_file(self, path: str | Path, include_components: bool = False) -> Recipe | None:
        """Write the panel's region for the current spectrum as a recipe and select it.

        The other regions of the recipe in use are carried over, so the file is a
        complete recipe for the sample.  With ``include_components`` the fitted
        components become candidate states (±0.5 eV) and the component count is fixed.
        """
        cur = self.current()
        if cur is None:
            self.log("select a spectrum first: the recipe is built from its panel settings")
            return None
        key, item = cur
        region = self.settings.region_spec(item.spectrum)
        st = self.session.results.get(key)
        if include_components and st is not None and st.result is not None:
            majors = st.result.majors()
            labels = {c.label for c in majors}
            specs = {s.label: s for s in st.result.specs}
            region.candidates = [
                CandidateLine(
                    label=c.label,
                    center=c.center,
                    window=0.5,
                    note="fitted component",
                    links={
                        k: link
                        for k, link in (specs[c.label].links() if c.label in specs else {}).items()
                        if link.target in labels
                    },
                )
                for c in majors
            ]
            region.min_components = region.max_components = max(len(majors), 1)
        base = self.session.recipe
        regions = [region]
        if base is not None:
            regions = [region if r.name == region.name else r for r in base.regions]
            if all(r.name != region.name for r in base.regions):
                regions.append(region)
        p = Path(path)
        stamp = datetime.now(UTC).strftime("%Y-%m-%d")
        recipe = Recipe(
            name=p.stem,
            description=f"Saved from XPS AutoFit Studio {__version__} on {stamp}"
            + (f", based on {base.name}" if base is not None else "")
            + f"; region {region.name!r} from the settings panel"
            + (" with the fitted components as candidates" if include_components else ""),
            photon_energy=(base.photon_energy if base is not None and base.photon_energy else None)
            or item.spectrum.photon_energy,
            charge_reference=base.charge_reference if base is not None else None,
            regions=regions,
            source=str(p),
            references=list(base.references) if base is not None else [],
            quantification=base.quantification if base is not None else QuantCorrection(),
        )
        save_recipe(recipe, p)
        self.log(
            f"recipe {p.name}: {len(regions)} region(s); {region.name} from the panel"
            + (f" with {len(region.candidates)} candidate states" if include_components else "")
        )
        self.use_recipe_file(p)
        return recipe

    # ------------------------------------------------------------- session files
    def save_session_dialog(self) -> None:
        if not self.session.order:
            self.log("nothing to save: no spectra are open")
            return
        default = Path(str(self.settings_store.value("last_dir", str(Path.home()))))
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Save session",
            str(default / f"session{SESSION_SUFFIX}"),
            f"XPS AutoFit session (*{SESSION_SUFFIX})",
        )
        if path:
            self.save_session(path)

    def save_session(self, path: str | Path) -> Path:
        """Write the open files, titles, shifts, recipe and fits to a session file."""
        data = session_dict(self.session)
        p = save_session(path, self.session, data)
        n_fits = sum(1 for e in data["spectra"] if "result" in e)
        self.log(f"session saved: {p.name} ({len(self.session.order)} spectra, {n_fits} fits)")
        for name in data.get("unsaved", []):
            self.log(
                f"  {name}: its manual result has no automatic fit behind it and was not saved"
            )
        self.settings_store.setValue("last_dir", str(p.parent))
        return p

    def open_session_dialog(self) -> None:
        default = Path(str(self.settings_store.value("last_dir", str(Path.home()))))
        path, _ = QFileDialog.getOpenFileName(
            self, "Open session", str(default), f"XPS AutoFit session (*{SESSION_SUFFIX})"
        )
        if path:
            self.open_session(path)

    def open_session(self, path: str | Path, replace_fits: bool = False) -> list[str]:
        """Reload a session: files, titles, shifts, recipe, and every stored fit.

        Spectra that already have a fit here keep it unless ``replace_fits`` is true.
        Returns the keys of the spectra the session refers to that are now open.
        """
        try:
            report = restore_session(path, self.session, self.log, replace_fits=replace_fits)
        except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
            self.log(f"cannot open session {Path(path).name}: {exc}")
            return []
        recipe = report.recipe or {}
        source = str(recipe.get("source") or "")
        if source.startswith("builtin:"):
            self.use_recipe(source.split(":", 1)[1])
        elif source and Path(source).is_file():
            self.use_recipe_file(source)
        elif recipe.get("name"):
            self.log(f"recipe {recipe['name']!r} of the session is not available here")
        # restore_session emitted spectraChanged (tree rebuilt with statuses) and
        # resultChanged for every rebuilt fit; nothing to redraw here but the selection.
        if report.keys:
            self.select_key(report.restored[0] if report.restored else report.keys[0])
        self._remember_recent(list(dict.fromkeys(k.rsplit("#", 1)[0] for k in report.keys)))
        self.log(
            f"session {Path(path).name}: {len(report.keys)} spectra, "
            f"{len(report.restored)} fits restored"
            + (f", {len(report.messages)} problem(s) listed above" if report.messages else "")
        )
        return report.keys

    def open_files_dialog(self) -> None:
        pats = " ".join(f"*{e}" for e in supported_extensions())
        start = self.settings_store.value("last_dir", str(Path.home()))
        paths, _ = QFileDialog.getOpenFileNames(
            self, "Open spectra", str(start), f"Spectra ({pats});;All files (*)"
        )
        if paths:
            self.settings_store.setValue("last_dir", str(Path(paths[0]).parent))
            self.load_files(paths)

    def open_folder_dialog(self) -> None:
        start = self.settings_store.value("last_dir", str(Path.home()))
        d = QFileDialog.getExistingDirectory(self, "Open folder with spectra", str(start))
        if d:
            self.settings_store.setValue("last_dir", d)
            exts = set(supported_extensions())
            self.load_files([str(p) for p in sorted(Path(d).iterdir()) if p.suffix.lower() in exts])

    def load_files(self, paths: Sequence[str | Path]) -> list[str]:
        keys = self.session.load_paths(list(paths))
        if keys:
            self._remember_recent([str(p) for p in paths])
        if keys and self._current_key is None:
            self.tree.select_key(keys[0])
        return keys

    def load_dropped(self, paths: Sequence[str | Path]) -> list[str]:
        """Files and folders dropped on the window; folders expand to supported files."""
        exts = set(supported_extensions())
        files: list[Path] = []
        skipped: list[str] = []
        for p in map(Path, paths):
            if p.is_dir():
                files.extend(q for q in sorted(p.iterdir()) if q.suffix.lower() in exts)
            elif p.is_file() and p.suffix.lower() in exts:
                files.append(p)
            elif p.is_file():
                skipped.append(p.name)
        if skipped:
            self.log(
                f"drop: skipped {len(skipped)} file(s) with unsupported extension: "
                + ", ".join(skipped[:5])
            )
        if not files:
            self.log("drop: no supported spectrum files")
            return []
        return self.load_files(files)

    def dragEnterEvent(self, event: Any) -> None:  # noqa: N802 - Qt API
        if event.mimeData().hasUrls():
            event.acceptProposedAction()
        else:
            super().dragEnterEvent(event)

    def dragMoveEvent(self, event: Any) -> None:  # noqa: N802 - Qt API
        if event.mimeData().hasUrls():
            event.acceptProposedAction()

    def dropEvent(self, event: Any) -> None:  # noqa: N802 - Qt API
        paths = [u.toLocalFile() for u in event.mimeData().urls() if u.isLocalFile()]
        if paths:
            event.acceptProposedAction()
            self.load_dropped(paths)

    # ------------------------------------------------------------- recent files
    def recent_files(self) -> list[str]:
        raw = self.settings_store.value("recent_files", [])
        if isinstance(raw, str):
            return [raw] if raw else []
        if isinstance(raw, (list, tuple)):
            return [str(p) for p in raw]
        return []

    def _remember_recent(self, paths: list[str]) -> None:
        recent = [p for p in self.recent_files() if p not in paths]
        recent = [*paths, *recent][:MAX_RECENT]
        self.settings_store.setValue("recent_files", recent)
        self._rebuild_recent_menu()

    def _rebuild_recent_menu(self) -> None:
        self.menu_recent.clear()
        recent = self.recent_files()
        for p in recent:
            act = QAction(p, self)
            act.triggered.connect(lambda _checked=False, path=p: self.load_files([path]))
            self.menu_recent.addAction(act)
        if recent:
            self.menu_recent.addSeparator()
            clear = QAction("Clear list", self)
            clear.triggered.connect(self._clear_recent)
            self.menu_recent.addAction(clear)
        self.menu_recent.setEnabled(bool(recent))

    def _clear_recent(self) -> None:
        self.settings_store.setValue("recent_files", [])
        self._rebuild_recent_menu()

    def remove_current_spectrum(self) -> None:
        cur = self.current()
        if cur is None:
            return
        key, item = cur
        self.session.remove(key)
        self.survey_quant.pop(key, None)
        self.vb_edges.pop(key, None)
        self.ups_results.pop(key, None)
        self.reels_results.pop(key, None)
        self._current_key = None
        self.plot.show_spectrum(item.spectrum, "")
        self.components.show_result(None)
        self.models.show_selection(None)
        self.diagnostics.display(None)
        self.lamp.set_state("idle")
        self.log(f"removed {item.display_name}")
        if self.session.order:
            self.tree.select_key(self.session.order[0])

    def _refresh_tree(self) -> None:
        items = [self.session.items[k] for k in self.session.order]
        status = {k: st.status for k, st in self.session.results.items()}
        self.tree.populate(items, status)

    # ------------------------------------------------------------------ renaming
    def rename_current_spectrum_dialog(self) -> None:
        """F2 / File > Rename spectrum: inline editor in the tree when it has the
        focus, otherwise a text dialog."""
        cur = self.current()
        if cur is None:
            self.log("select a spectrum to rename")
            return
        if self.tree.hasFocus() and self.tree.edit_current_title():
            return
        if self.runner.synchronous:  # headless: the dialog would block
            return
        name, ok = QInputDialog.getText(self, "Rename spectrum", "Title:", text=cur[1].display_name)
        if ok:
            self.rename_spectrum(cur[0], name)

    def rename_spectrum(self, key: str, name: str) -> bool:
        """Set the spectrum's title; it appears in the tree, the plot title, the
        exported figure and the project file.  File names are unchanged."""
        item = self.session.items.get(key)
        if item is None:
            return False
        old = item.display_name
        if not self.session.rename_spectrum(key, name):
            self._refresh_tree()  # an empty or unchanged edit: show the old title again
            return False
        self._refresh_title(key)
        self.log(f"renamed spectrum {old!r} to {item.display_name!r}")
        return True

    def rename_component_dialog(self) -> None:
        """Shift+F2 / Analysis > Rename component: inline editor in the Components
        table when it has the focus, otherwise a text dialog."""
        cur = self.current()
        label = self.components.selected_parent()
        if cur is None or label is None:
            self.log("select a component row to rename")
            return
        if self.components.hasFocus() and self.components.edit_selected_name():
            return
        if self.runner.synchronous:
            return
        name, ok = QInputDialog.getText(self, "Rename component", "Name:", text=label)
        if ok:
            self.rename_component(label, name)

    def rename_component(self, old: str, new: str) -> bool:
        """Rename a component of the displayed fit (and its minor doublet line) in the
        tables, the plot, the diagnostics, a bootstrap and the exports.  No refit; the
        fit status does not change.  A rejected name is logged and the table shows the
        old one again."""
        cur = self.current()
        if cur is None:
            return False
        key = cur[0]
        try:
            self.session.rename_component(key, old, new)
        except ValueError as exc:
            self.log(f"rename: {exc}")
            state = self.session.results.get(key)
            if state is not None and state.result is not None:
                self._display_state(key, state)
            return False
        if new.strip() != old:
            self.log(f"renamed component {old!r} to {new.strip()!r}")
        return True

    def _title_for(self, item: Any, state: RegionState | None) -> str:
        if state is None or state.result is None:
            return str(item.display_name)
        sel = state.selection
        n = len(state.result.majors())
        return f"{item.display_name} - {sel.region.name if sel else ''} (n={n}, {state.status})"

    def _refresh_title(self, key: str) -> None:
        if key != self._current_key:
            return
        item = self.session.items[key]
        self.plot.set_title(self._title_for(item, self.session.results.get(key)))

    # ------------------------------------------------------------------ undo / redo
    def undo(self) -> bool:
        cur = self.current()
        if cur is None or not self.session.undo(cur[0]):
            self.log("nothing to undo")
            return False
        self.log("undo")
        return True

    def redo(self) -> bool:
        cur = self.current()
        if cur is None or not self.session.redo(cur[0]):
            self.log("nothing to redo")
            return False
        self.log("redo")
        return True

    # ------------------------------------------------------------- comparison view
    def _on_tree_selection(self, keys: list[str]) -> None:
        keys = [k for k in keys if k in self.session.items]
        if len(keys) >= 2:
            self.compare(keys)
        elif len(keys) == 1 and self._compare_keys:
            self._compare_keys = []
            self.select_key(keys[0])

    def compare_options(self) -> tuple[str, float]:
        """``(normalise, stack)`` from the View menu."""
        if self.act_norm_max.isChecked():
            normalise = "max"
        elif self.act_norm_area.isChecked():
            normalise = "area"
        else:
            normalise = "none"
        return normalise, 0.5 if self.act_stack.isChecked() else 0.0

    def compare(self, keys: list[str]) -> int:
        """Overlay the selected spectra (raw data) in one plot; sample series or depth
        profiles are read side by side, normalised or stacked from the View menu."""
        items = [self.session.items[k] for k in keys if k in self.session.items]
        if len(items) < 2:
            return 0
        self._compare_keys = [k for k in keys if k in self.session.items]
        normalise, stack = self.compare_options()
        entries = [(it.display_name, it.spectrum) for it in items]
        n = self.plot.show_overlay(
            entries, normalise, stack, title=f"Comparison of {len(items)} spectra"
        )
        self.components.show_result(None)
        self.models.show_selection(None)
        self.diagnostics.setPlainText(
            "COMPARE     "
            + "\n            ".join(
                f"{it.display_name:<32} {it.spectrum.n} points  "
                f"{it.spectrum.range[0]:.1f} - {it.spectrum.range[1]:.1f} eV  "
                f"max {float(it.spectrum.intensity.max()):.0f}"
                for it in items
            )
            + f"\n\n{normalise} normalisation; {'stacked' if stack else 'overlaid'}.  "
            "Select a single spectrum to return to its fit."
        )
        self.lamp.set_state("idle", "COMPARE")
        self.log(
            f"comparison view: {n} spectra ({normalise}, {'stacked' if stack else 'overlaid'})"
        )
        return n

    def _redraw_compare(self) -> None:
        if self._compare_keys:
            self.compare(self._compare_keys)

    # ------------------------------------------------------------- batch of fits
    def fit_all(self, keys: Sequence[str] | None = None) -> int:
        """Queue an automatic fit for every loaded spectrum (or *keys*).  Recipe
        regions are matched by energy range; the selected spectrum uses the panel
        settings as AUTO FIT does.  Returns the number of fits queued."""
        targets = list(keys) if keys is not None else list(self.session.order)
        n = 0
        for key in targets:
            item = self.session.items.get(key)
            if item is None:
                continue
            spectrum = item.spectrum
            region = (
                self.settings.region_spec(spectrum)
                if key == self._current_key
                else (self.settings.region_for(spectrum) or self.settings.region_spec(spectrum))
            )

            def job(spec: Any = spectrum, reg: Any = region) -> Any:
                return select_model(spec, reg)

            def done(sel: Any, k: str = key, name: str = item.display_name) -> None:
                self.session.set_selection(k, sel)
                count = sel.best.n_components if sel.best else 0
                self.log(f"{name}: {sel.status}, n={count}")

            self.runner.queue(job, done, self._error, label=f"fit {region.name}")
            n += 1
        if n:
            self.log(f"queued {n} automatic fit(s)")
        return n

    # ---------------------------------------------------------- charge correction
    def align_charge_dialog(self) -> None:
        cur = self.current()
        comp, doubt = self._reference_component()
        if cur is None or comp is None:
            self.log("fit the reference region (usually C 1s) and select its component first")
            return
        if self.runner.synchronous:
            return
        default = 284.8
        recipe = self.session.recipe
        if recipe is not None and recipe.charge_reference is not None:
            default = recipe.charge_reference.value
        value, ok = QInputDialog.getDouble(
            self,
            "Charge alignment",
            (f"Needs review: {doubt}.\n\n" if doubt else "")
            + f"Reference binding energy for {comp.label!r} (eV):",
            default,
            0.0,
            5000.0,
            2,
        )
        if ok:
            self.align_charge(value)

    def _reference_component(self) -> tuple[Component | None, str]:
        """The component to align - the table selection, else the recipe's reference
        (:func:`pick_reference`) when it belongs to the displayed region, else the
        largest line - and why that choice needs a look, if it does."""
        cur = self.current()
        state = self.session.results.get(cur[0]) if cur is not None else None
        if state is None or state.result is None:
            return None, ""
        majors = state.result.majors()
        selected = self.components.selected_parent()
        for c in majors:
            if c.label == selected:
                return c, ""
        recipe = self.session.recipe
        if recipe is not None and recipe.charge_reference is not None and state.selection:
            ref, region = recipe.charge_reference, state.selection.region
            if region.name.lower() == ref.region.lower():
                return pick_reference(majors, region, ref.component, ref.value)
        return max(majors, key=lambda c: c.area, default=None), ""

    def _reference_component_label(self) -> str | None:
        comp, _doubt = self._reference_component()
        return comp.label if comp is not None else None

    def align_charge(self, reference: float, component: str | None = None) -> bool:
        """Shift every spectrum of the current file so that *component* (of the
        displayed fit) sits at *reference* eV, then refit the regions that had a fit.
        The shift is recorded in each spectrum's history and in the project files."""
        cur = self.current()
        if cur is None:
            return False
        key, item = cur
        state = self.session.results.get(key)
        if state is None or state.result is None:
            self.log("fit the reference region first")
            return False
        comp, doubt = self._reference_component()
        if component is not None:
            comp, doubt = next((c for c in state.result.majors() if c.label == component), None), ""
        if comp is None:
            self.log(f"no component called {component!r} in the displayed fit")
            return False
        label = comp.label
        delta = float(reference - comp.center)
        issue = charge_issue(comp.center_err, doubt)
        reason = charge_reason(label, comp.center, reference, issue)
        if abs(delta) < 0.005:  # below any energy step: nothing worth refitting
            self.log(f"{label} already at {reference:.2f} eV; nothing to align")
            if not issue and marked_charge(item.spectrum.history):
                self.session.confirm_charge(key, reason)
                self.log("charge correction confirmed; the earlier mark is removed")
            return False
        refit = self.session.shift_file(key, delta, reason)
        self.log(
            f"charge alignment {delta:+.3f} eV applied to {len(self.session.siblings(key))} "
            f"spectrum/spectra of {item.path.name} ({reason})"
        )
        if issue:
            self.log(f"charge correction {issue}; every binding energy of this file depends on it")
        if abs(reference - 284.8) < 0.05 or label.lower().startswith("c 1s"):
            self.log(C1S_REFERENCE_WARNING)
        self.select_key(key)
        self.fit_all(refit)
        return True

    # ------------------------------------------------------------------ selection
    def select_key(self, key: str) -> None:
        item = self.session.items.get(key)
        if item is None:
            return
        self._current_key = key
        self._compare_keys = []
        spectrum = item.spectrum
        self.settings.set_range(*spectrum.range)
        self.settings.select_region_for(spectrum)
        state = self.session.results.get(key)
        if state is not None and state.result is not None:
            self._display_state(key, state)
        else:
            self.plot.show_spectrum(spectrum, item.display_name)
            self.components.show_result(None)
            self.models.show_selection(None)
            self.diagnostics.display(None)
            self._refresh_composition()
            self.lamp.set_state("idle")
        self.tree.select_key(key)

    def current(self) -> tuple[str, Any] | None:
        if self._current_key is None:
            return None
        item = self.session.items.get(self._current_key)
        return (self._current_key, item) if item is not None else None

    def _on_recipe_combo(self, _index: int) -> None:
        name = self.settings.recipe_combo.currentData()
        try:
            recipe = load_recipe(str(name)) if name else None
        except (OSError, ValueError, KeyError, TypeError) as exc:
            # a recipe file added from disk may have been deleted or edited since
            self.log(f"cannot load recipe {name}: {exc}")
            combo = self.settings.recipe_combo
            combo.blockSignals(True)
            combo.setCurrentIndex(0)
            combo.blockSignals(False)
            recipe = None
        self.session.recipe = recipe
        self.settings.set_recipe(recipe)
        cur = self.current()
        if cur is not None:
            self.settings.select_region_for(cur[1].spectrum)
        self.log(f"recipe: {recipe.name if recipe else 'manual settings'}")

    def use_recipe(self, name: str) -> None:
        idx = self.settings.recipe_combo.findData(name)
        if idx >= 0:
            self.settings.recipe_combo.setCurrentIndex(idx)

    def use_recipe_file(self, path: str | Path) -> None:
        """Load a recipe YAML that is not built in and select it in the panel."""
        p = Path(path)
        combo = self.settings.recipe_combo
        idx = combo.findData(str(p))
        if idx < 0:
            combo.addItem(f"{p.stem} (file)", str(p))
            idx = combo.count() - 1
        combo.setCurrentIndex(idx)

    # ------------------------------------------------------------ recipe suggestion
    def suggest_recipe_dialog(self) -> None:
        ident = self.last_identification
        if ident is None:
            self.log("run IDENTIFY on a survey first; the suggestion is built from its result")
            return
        default = Path(str(self.settings_store.value("last_dir", str(Path.home()))))
        stem = re.sub(r"[^A-Za-z0-9._-]+", "_", ident.spectrum_name).strip("_") or "survey"
        path, _ = QFileDialog.getSaveFileName(
            self, "Save suggested recipe", str(default / f"{stem}_recipe.yaml"), "Recipe (*.yaml)"
        )
        if path:
            self.suggest_recipe_file(path)

    def suggest_recipe_file(self, path: str | Path, min_confidence: float = 0.5) -> Recipe | None:
        """Write a recipe proposed from the last identification and make it current.

        One region per element above ``min_confidence``: its strongest matched
        photoelectron line, a range around the measured peak, the database doublet for
        an unresolved p/d/f level, the Scofield RSF, and C 1s as the charge reference.
        Returns the recipe, or ``None`` when there is nothing to suggest.
        """
        ident = self.last_identification
        if ident is None:
            self.log("run IDENTIFY on a survey first; the suggestion is built from its result")
            return None
        p = Path(path)
        try:
            recipe = suggest_recipe(ident, name=p.stem, min_confidence=min_confidence)
        except ValueError as exc:
            self.log(f"no recipe to suggest: {exc}")
            return None
        save_recipe(recipe, p)
        summary = "; ".join(
            f"{r.name} {r.range[0]:.1f}-{r.range[1]:.1f} eV" for r in recipe.regions if r.range
        )
        self.log(f"recipe {p.name}: {len(recipe.regions)} region(s) - {summary}")
        if recipe.charge_reference:
            self.log(
                f"  charge reference {recipe.charge_reference.region} at "
                f"{recipe.charge_reference.value} eV; review ranges and component counts"
            )
        self.use_recipe_file(p)
        return recipe

    # ------------------------------------------------------------------ fitting
    def auto_fit(self) -> bool:
        cur = self.current()
        if cur is None:
            self.log("select a spectrum first")
            return False
        key, item = cur
        region = self.settings.region_spec(item.spectrum)
        spectrum = item.spectrum

        def job() -> Any:
            return select_model(spectrum, region)

        def done(sel: Any) -> None:
            self.session.set_selection(key, sel)
            n = sel.best.n_components if sel.best else 0
            self.log(f"{item.display_name}: {sel.status}, n={n}, " + "; ".join(sel.notes[:2]))

        return self.runner.start(job, done, self._error, label=f"auto fit {region.name}")

    def _manual_specs(self, key: str) -> tuple[RegionState, list[ComponentSpec]] | None:
        state = self.session.results.get(key)
        if state is None or state.result is None or state.selection is None:
            self.log("run AUTO FIT first; manual edits refine an automatic result")
            return None
        return state, specs_from_result(state.result)

    def refit(self, specs: list[ComponentSpec] | None = None) -> bool:
        cur = self.current()
        if cur is None:
            return False
        key, item = cur
        pair = self._manual_specs(key)
        if pair is None:
            return False
        state, current_specs = pair
        specs = specs or current_specs
        sel = state.selection
        assert sel is not None
        settings = (
            replace(sel.best.result.settings, optimizer="leastsq")
            if sel.best
            else sel.region.fit_settings()
        )
        for s in specs:  # widen centre windows to include dragged positions
            if s.center_bounds is not None and not (
                s.center_bounds[0] <= s.center <= s.center_bounds[1]
            ):
                s.center_bounds = (
                    min(s.center_bounds[0], s.center - 0.3),
                    max(s.center_bounds[1], s.center + 0.3),
                )

        background = sel.best.result.background if sel.best else sel.background

        def job() -> FitResult:
            return fit_peaks(sel.spectrum, specs, settings, background=background)

        def done(result: FitResult) -> None:
            violations, warnings = check_physical(
                result,
                sel.region.constraints,
                sel.spectrum.range,
                sel.region.candidate_windows or None,
                False,
                sel.noise.sigma,
            )
            notes = [v.message for v in violations + warnings]
            self.session.set_manual(key, result, notes)
            notes = self.session.state(key).notes  # with the reason when it is withheld
            st = result.stats
            self.log(
                f"manual refit: reduced chi-sq {st.redchi:.3g}, AICc {st.aicc:.1f}"
                + (f"; {notes[0]}" if notes else "")
            )

        return self.runner.start(job, done, self._error, label="refit")

    def _on_center_dragged(self, label: str, energy: float) -> None:
        cur = self.current()
        if cur is None:
            return
        pair = self._manual_specs(cur[0])
        if pair is None:
            return
        _state, specs = pair
        for s in specs:
            if s.label == label:
                s.center = energy
        self.log(f"{label}: centre moved to {energy:.3f} eV")
        if self.settings.auto_refit.isChecked():
            self.refit(specs)

    def _on_component_locked(self, label: str, field: str, vary: bool) -> None:
        """Fix or free a component's centre (``vary_center``) or widths (``vary_width``)
        and refit so the other parameters adapt."""
        cur = self.current()
        if cur is None:
            return
        pair = self._manual_specs(cur[0])
        if pair is None:
            return
        _state, specs = pair
        for s in specs:
            if s.label == label:
                setattr(s, field, vary)
        what = "centre" if field == "vary_center" else "widths"
        self.log(f"{label}: {what} {'free' if vary else 'fixed'}")
        self.refit(specs)

    def link_component(self, label: str, kind: str, target: str) -> bool:
        """Tie the centre / area / widths (``kind``) of component ``label`` to
        component ``target`` at the current offset or ratio, and refit; an empty
        ``target`` removes that link (an empty ``kind`` removes all of them).

        Returns ``False`` (and logs why) when nothing was refitted.
        """
        cur = self.current()
        if cur is None:
            return False
        pair = self._manual_specs(cur[0])
        if pair is None:
            return False
        state, specs = pair
        assert state.result is not None
        spec = next((s for s in specs if s.label == label), None)
        if spec is None or (kind and kind not in LINK_KINDS):
            return False
        if not target:
            kinds = [kind] if kind else list(spec.links())
            if not kinds or not any(getattr(spec, f"{k}_link") for k in kinds):
                return False
            for k in kinds:
                setattr(spec, f"{k}_link", None)
            self.log(f"{label}: {', '.join(kinds)} link removed")
            return self.refit(specs)
        majors = {m.label: m for m in state.result.majors()}
        if target == label or target not in majors or label not in majors:
            self.log(f"{label}: cannot link to {target!r}")
            return False
        own, other = majors[label], majors[target]
        if kind == "center":
            link = ComponentLink(target, round(own.center - other.center, 4))
        elif kind == "area":
            if other.area <= 0 or own.area <= 0:
                self.log(f"{label}: an area link needs both areas above zero")
                return False
            link = ComponentLink(target, float(f"{own.area / other.area:.4g}"))
        else:
            link = ComponentLink(target)
        previous = getattr(spec, f"{kind}_link")
        setattr(spec, f"{kind}_link", link)
        try:
            check_link_cycles(specs)
        except FitError as exc:
            setattr(spec, f"{kind}_link", previous)
            self.log(f"{label}: {exc}")
            return False
        self.log(f"{label}: {kind} linked to {link.describe(kind)}")
        return self.refit(specs)

    def edit_links_dialog(self, label: str) -> LinkDialog | None:
        """Right-click > Edit link values…: type the offset / ratio of a centre or area
        link and the tolerance within which the fit may choose it."""
        cur = self.current()
        state = self.session.results.get(cur[0]) if cur is not None else None
        if state is None or state.result is None:
            return None
        spec = next((s for s in state.result.specs if s.label == label), None)
        links = {k: v for k, v in (spec.links() if spec else {}).items() if k != "width"}
        if not links:
            self.log(f"{label}: no centre or area link to edit (right-click > Link … to)")
            return None
        dlg = LinkDialog(label, links, self)
        if not self.runner.synchronous and dlg.exec() == QDialog.DialogCode.Accepted:
            self.set_link_values(label, dlg.links())
        return dlg

    def set_link_values(self, label: str, links: dict[str, ComponentLink]) -> bool:
        """Replace links of component ``label`` (validated like a recipe's) and refit."""
        cur = self.current()
        if cur is None:
            return False
        pair = self._manual_specs(cur[0])
        if pair is None:
            return False
        _state, specs = pair
        spec = next((s for s in specs if s.label == label), None)
        if spec is None:
            return False
        try:
            checked = {
                k: ComponentLink.parse(k, v.to_list(k), owner=label) for k, v in links.items()
            }
            previous = spec.links()
            spec.set_links(dict(checked))
            check_link_cycles(specs)
        except FitError as exc:
            self.log(f"{label}: {exc}")
            return False
        if all(previous.get(k) == v for k, v in checked.items()):
            return False
        self.log(f"{label}: " + "; ".join(f"{k} = {v.describe(k)}" for k, v in checked.items()))
        return self.refit(specs)

    def _on_component_edited(self, label: str, field: str, value: float) -> None:
        cur = self.current()
        if cur is None:
            return
        pair = self._manual_specs(cur[0])
        if pair is None:
            return
        _state, specs = pair
        for s in specs:
            if s.label == label:
                setattr(s, field, value)
        self.refit(specs)

    def add_component(self) -> None:
        cur = self.current()
        if cur is None:
            return
        pair = self._manual_specs(cur[0])
        if pair is None:
            return
        state, specs = pair
        result = state.result
        sel = state.selection
        assert result is not None and sel is not None
        c = sel.region.constraints
        guess = residual_peak(
            result.x,
            result.residual,
            1.0,
            [s.center for s in specs],
            c.min_separation,
            c.edge_margin,
        )
        center = guess.center if guess is not None else float(result.x[len(result.x) // 2])
        n = len(specs) + 1
        new = ComponentSpec(
            label=f"{sel.region.name} #{n}",
            center=center,
            area=max(result.y_net.max(), 1.0) * 0.1,
            doublet=sel.region.doublet,
        )
        new.fwhm_g = float(sum(s.fwhm_g for s in specs) / len(specs))
        new.fwhm_l = specs[0].fwhm_l
        self.log(f"added component at {center:.2f} eV")
        self.refit(specs + [new])

    def remove_component(self) -> None:
        cur = self.current()
        if cur is None:
            return
        pair = self._manual_specs(cur[0])
        if pair is None:
            return
        _state, specs = pair
        label = self.components.selected_parent()
        if label is None or len(specs) < 2:
            self.log("select a component row to remove (at least one must remain)")
            return
        specs = [s for s in specs if s.label != label]
        for s in specs:  # links to the removed component go with it
            for kind, link in s.links().items():
                if link.target == label:
                    setattr(s, f"{kind}_link", None)
        self.log(f"removed {label}")
        self.refit(specs)

    def _show_model(self, index: int) -> None:
        cur = self.current()
        if cur is None:
            return
        state = self.session.results.get(cur[0])
        if state is None or state.selection is None:
            return
        cands = state.selection.candidates
        if not 0 <= index < len(cands):
            return
        cand = cands[index]
        if cand.result is state.result:
            self._display_state(cur[0], state)
            return
        title = f"{cur[1].display_name} - candidate n={cand.n_components} ({cand.variant})"
        self.plot.show_result(cand.result, title, draggable=False)
        region = state.selection.region if state.selection is not None else None
        self.components.show_result(
            cand.result, region.element if region else None, region.line if region else None
        )
        status, _reason = withhold(cand.result, "ok" if cand.physical_ok else "needs_review")
        self.diagnostics.display(cand.result, state.selection, status)

    # ------------------------------------------------------------- identification
    def valence_band_edge(
        self,
        edge_window: tuple[float, float] | None = None,
        figure: str | Path | None = None,
    ) -> VBEdge | None:
        """Valence-band maximum of the selected spectrum by linear extrapolation of the
        leading edge (:func:`~xps_autofit.automation.valence_band.find_vb_edge`); the
        plot shows both lines and the VBM, ``figure`` also writes the export figure.

        A ``report: vbm`` region of the recipe in use that covers the spectrum gives
        the energy range and the edge window (an explicit ``edge_window`` wins)."""
        cur = self.current()
        if cur is None:
            self.log("select a valence-band spectrum first")
            return None
        key, item = cur
        spectrum = item.spectrum
        energy_range = None
        recipe = self.session.recipe
        if recipe is not None:
            from ..automation.batch_fitting import match_regions

            vb = next((r for _s, r in match_regions([spectrum], recipe) if r.report == "vbm"), None)
            if vb is not None:
                energy_range = vb.range
                edge_window = edge_window or vb.vbm_edge_window
                self.log(f"valence-band edge with the recipe region {vb.name!r}")
        try:
            edge = find_vb_edge(
                spectrum, energy_range=energy_range, edge_window=edge_window or (0.2, 0.6)
            )
        except (VBEdgeError, ValueError) as exc:
            self.log(f"{item.display_name}: no valence-band edge ({exc})")
            return None
        self.vb_edges[key] = edge
        self.plot.show_vb_edge(spectrum, edge, f"{item.display_name} - valence band")
        err = f" ± {edge.vbm_err:.3f}" if edge.vbm_err is not None else ""
        spread = (
            f", ± {edge.window_spread:.3f} with the edge window"
            if edge.window_spread is not None
            else ""
        )
        self.log(
            f"{item.display_name}: VBM {edge.vbm:.3f}{err} eV{spread}; edge "
            f"{edge.edge.lo:.2f}-{edge.edge.hi:.2f} eV, baseline {edge.baseline.lo:.2f}-"
            f"{edge.baseline.hi:.2f} eV, first band maximum {edge.band_maximum:.2f} eV"
        )
        for n in edge.notes:
            self.log(f"  {n}")
        self.statusBar().showMessage(f"VBM {edge.vbm:.2f}{err} eV", 8000)
        if figure is not None:
            from ..export.plots import plot_vb_edge

            plot_vb_edge(spectrum, edge, figure, title=item.display_name)
            self.log(f"VBM figure: {figure}")
        return edge

    def ups_dialog(self) -> UPSDialog | None:
        """Analysis > UPS…: photon energy and Fermi level, then :meth:`ups_analysis`."""
        cur = self.current()
        if cur is None:
            self.log("select a UPS spectrum first")
            return None
        hv, _note = ups_photon_energy(cur[1].spectrum, None)
        dlg = UPSDialog(hv, 0.0, self)
        if not self.runner.synchronous and dlg.exec() == QDialog.DialogCode.Accepted:
            self.ups_analysis(**dlg.values())
        return dlg

    def ups_analysis(
        self,
        photon_energy: float | None = None,
        fermi_level: float = 0.0,
        valence: bool = True,
        figure: str | Path | None = None,
    ) -> UPSResult | None:
        """Work function from the secondary-electron cutoff of the selected spectrum
        and, with ``valence``, its valence edge and ionization energy
        (:func:`~xps_autofit.automation.ups.find_ups`); the plot shows the spectrum on
        its Fermi-referenced axis with both sets of lines."""
        cur = self.current()
        if cur is None:
            self.log("select a UPS spectrum first")
            return None
        key, item = cur
        try:
            res = find_ups(
                item.spectrum,
                photon_energy=photon_energy,
                fermi_level=fermi_level,
                valence=valence,
            )
        except (EdgeError, ValueError) as exc:
            self.log(f"{item.display_name}: no secondary-electron cutoff ({exc})")
            return None
        self.ups_results[key] = res
        self.plot.show_ups(res, f"{item.display_name} - UPS")
        err = f" ± {res.cutoff_err:.3f}" if res.cutoff_err is not None else ""
        self.log(
            f"{item.display_name}: work function {res.work_function:.3f}{err} eV (h nu "
            f"{res.photon_energy:.3f} eV, cutoff {res.cutoff:.3f} eV, inflection "
            f"{res.inflection:.3f} eV)"
        )
        status = f"Φ {res.work_function:.2f} eV"
        if res.valence is not None and res.ionization_energy is not None:
            ie_err = res.ionization_energy_err
            e2 = f" ± {ie_err:.3f}" if ie_err is not None else ""
            self.log(
                f"  VBM {res.valence.vbm:.3f} eV, ionization energy "
                f"{res.ionization_energy:.3f}{e2} eV"
            )
            status += f", IE {res.ionization_energy:.2f} eV"
        for n in res.notes:
            self.log(f"  {n}")
        self.statusBar().showMessage(status, 8000)
        if figure is not None:
            self.save_ups_figure(figure)
        return res

    def save_ups_figure_dialog(self) -> None:
        cur = self.current()
        if cur is None:
            self.log("select a UPS spectrum first")
            return
        default = Path(str(self.settings_store.value("export_dir", str(Path.home()))))
        name = default / f"{Path(cur[1].path).stem}_ups.png"
        path, _ = QFileDialog.getSaveFileName(
            self, "Save UPS figure", str(name), "Images (*.png *.svg *.pdf)"
        )
        if path:
            self.save_ups_figure(path)

    def save_ups_figure(self, path: str | Path) -> Path | None:
        """The selected spectrum's UPS figure (read with the defaults first when it has
        not been); the format follows the extension (PNG if none)."""
        cur = self.current()
        if cur is None:
            self.log("select a UPS spectrum first")
            return None
        key, item = cur
        res = self.ups_results.get(key)
        if res is None:
            res = self.ups_analysis()
        if res is None:
            return None
        from ..export.plots import plot_ups

        p = Path(path)
        if p.suffix.lower() not in (".png", ".svg", ".pdf"):
            p = p.with_suffix(".png")
        plot_ups(res, p, title=item.display_name)
        self.settings_store.setValue("export_dir", str(p.parent))
        self.log(f"UPS figure: {p}")
        return p

    def reels_analysis(
        self, background: str = "auto", figure: str | Path | None = None
    ) -> REELSResult | None:
        """Band gap of the selected REELS spectrum
        (:func:`~xps_autofit.automation.reels.find_reels`); the plot shows the onset on
        the energy-loss axis with its lines and the threshold fit."""
        cur = self.current()
        if cur is None:
            self.log("select a REELS spectrum first")
            return None
        key, item = cur
        try:
            res = find_reels(item.spectrum, background=background)
        except (REELSError, ValueError) as exc:
            self.log(f"{item.display_name}: no band gap ({exc})")
            return None
        self.reels_results[key] = res
        self.plot.show_reels(res, f"{item.display_name} - REELS")
        first, *rest = res.describe()
        self.log(f"{item.display_name}: {first}")
        for line in rest + res.notes:
            self.log(f"  {line}")
        status = f"Eg {res.band_gap:.2f} eV"
        if res.threshold is not None:
            status += f" (threshold fit {res.threshold.band_gap:.2f} eV)"
        self.statusBar().showMessage(status, 8000)
        if figure is not None:
            self.save_reels_figure(figure)
        return res

    def save_reels_figure_dialog(self) -> None:
        cur = self.current()
        if cur is None:
            self.log("select a REELS spectrum first")
            return
        default = Path(str(self.settings_store.value("export_dir", str(Path.home()))))
        name = default / f"{Path(cur[1].path).stem}_reels.png"
        path, _ = QFileDialog.getSaveFileName(
            self, "Save REELS figure", str(name), "Images (*.png *.svg *.pdf)"
        )
        if path:
            self.save_reels_figure(path)

    def save_reels_figure(self, path: str | Path) -> Path | None:
        """The selected spectrum's REELS figure (read with the defaults first when it
        has not been); the format follows the extension (PNG if none)."""
        cur = self.current()
        if cur is None:
            self.log("select a REELS spectrum first")
            return None
        key, item = cur
        res = self.reels_results.get(key)
        if res is None:
            res = self.reels_analysis()
        if res is None:
            return None
        from ..export.plots import plot_reels

        p = Path(path)
        if p.suffix.lower() not in (".png", ".svg", ".pdf"):
            p = p.with_suffix(".png")
        plot_reels(res, p, title=item.display_name)
        self.settings_store.setValue("export_dir", str(p.parent))
        self.log(f"REELS figure: {p}")
        return p

    def gap_choices(self) -> list[tuple[str, Value]]:
        """Band gaps read in the app (REELS action): the linear onset and the threshold
        fit of each."""
        out: list[tuple[str, Value]] = []
        for key, res in self.reels_results.items():
            item = self.session.items.get(key)
            if item is None:
                continue
            err = f" ± {res.band_gap_err:.3f}" if res.band_gap_err is not None else ""
            out.append(
                (
                    f"{item.display_name}: REELS gap {res.band_gap:.3f}{err} eV",
                    Value(res.band_gap, res.band_gap_err, item.display_name),
                )
            )
            t = res.threshold
            if t is not None:
                e2 = f" ± {t.band_gap_err:.3f}" if t.band_gap_err is not None else ""
                out.append(
                    (
                        f"{item.display_name}: REELS threshold fit {t.band_gap:.3f}{e2} eV",
                        Value(t.band_gap, t.band_gap_err, f"{item.display_name} (fit)"),
                    )
                )
        return out

    def core_level_choices(self) -> list[tuple[str, Value]]:
        """Centres of every fitted component in the session, for the band-offset dialog."""
        out: list[tuple[str, Value]] = []
        for key, item in self.session.items.items():
            state = self.session.results.get(key)
            result = state.result if state is not None else None
            if result is None:
                continue
            for c in result.majors():
                err = f" ± {c.center_err:.3f}" if c.center_err is not None else ""
                text = f"{item.display_name} · {c.label}: {c.center:.3f}{err} eV"
                out.append((text, Value(c.center, c.center_err, f"{item.display_name}:{c.label}")))
        return out

    def vbm_choices(self) -> list[tuple[str, Value]]:
        """Valence-band maxima found in the app (VBM and UPS actions)."""
        out: list[tuple[str, Value]] = []
        found = [(k, "VBM", e) for k, e in self.vb_edges.items()] + [
            (k, "UPS VBM", r.valence) for k, r in self.ups_results.items() if r.valence
        ]
        for key, what, edge in found:
            item = self.session.items.get(key)
            if item is None:
                continue
            err = f" ± {edge.vbm_err:.3f}" if edge.vbm_err is not None else ""
            text = f"{item.display_name}: {what} {edge.vbm:.3f}{err} eV"
            out.append((text, Value(edge.vbm, edge.vbm_err, item.display_name)))
        return out

    def band_offset_dialog(self) -> BandOffsetDialog:
        """Analysis > Band offset (Kraut)…: pick or type the six values (and the gaps)."""
        dlg = BandOffsetDialog(
            self.core_level_choices(), self.vbm_choices(), self.gap_choices(), self
        )
        if not self.runner.synchronous and dlg.exec() == QDialog.DialogCode.Accepted:
            self.band_offset(**dlg.values())
        return dlg

    def band_offset(self, **values: Any) -> BandOffset | None:
        """Kraut band offsets (:func:`~xps_autofit.automation.band_offset.kraut_offset`
        keyword arguments); the result goes to the log and the status bar."""
        try:
            res = kraut_offset(**values)
        except (BandOffsetError, TypeError) as exc:
            self.log(f"band offset: {exc}")
            return None
        self.band_offset_result = res
        for line in res.describe():
            self.log(line)
        status = f"ΔEv {res.valence_offset:+.2f} eV"
        if res.conduction_offset is not None:
            status += f", ΔEc {res.conduction_offset:+.2f} eV ({res.alignment})"
        self.statusBar().showMessage(status, 10000)
        return res

    def save_band_diagram_dialog(self) -> None:
        if self.band_offset_result is None:
            self.log("compute a band offset first (Analysis > Band offset)")
            return
        default = Path(str(self.settings_store.value("export_dir", str(Path.home()))))
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Save band diagram",
            str(default / "band_alignment.png"),
            "Images (*.png *.svg *.pdf)",
        )
        if path:
            self.save_band_diagram(path)

    def save_band_diagram(self, path: str | Path) -> Path | None:
        if self.band_offset_result is None:
            self.log("compute a band offset first (Analysis > Band offset)")
            return None
        from ..export.plots import plot_band_alignment

        p = Path(path)
        if p.suffix.lower() not in (".png", ".svg", ".pdf"):
            p = p.with_suffix(".png")
        plot_band_alignment(self.band_offset_result, p)
        self.settings_store.setValue("export_dir", str(p.parent))
        self.log(f"band diagram: {p}")
        return p

    def identify_current(self, tolerance: float = 1.5, min_confidence: float = 0.3) -> bool:
        """Identify the elements in the selected spectrum (meant for surveys)."""
        cur = self.current()
        if cur is None:
            self.log("select a survey spectrum first")
            return False
        key, item = cur
        spectrum = item.spectrum
        lo, hi = spectrum.range
        if hi - lo < 100:
            self.log(
                f"{item.display_name}: {hi - lo:.0f} eV wide; identification is meant for "
                "surveys but runs anyway"
            )

        def job() -> tuple[Identification, SurveyQuant]:
            ident = identify_elements(spectrum, tolerance=tolerance, min_confidence=min_confidence)
            recipe = self.session.recipe
            corr = recipe.quantification if recipe is not None else None
            return ident, quantify_survey(spectrum, ident, correction=corr)

        def done(found_and_quant: tuple[Identification, SurveyQuant]) -> None:
            ident, quant = found_and_quant
            self.last_identification = ident
            self.survey_quant[key] = quant
            found = ", ".join(f"{c.element} ({c.confidence:.2f})" for c in ident.candidates)
            self.log(
                f"{item.display_name}: {len(ident.peaks)} peaks; elements: "
                + (found or "none above the confidence threshold")
            )
            for n in ident.notes:
                self.log(f"  {n}")
            marks: list[tuple[str, float]] = []
            for c in ident.candidates:
                for m in c.matched:
                    if m.peak is not None and m.line.kind == "photoelectron":
                        marks.append((m.label, m.peak.energy))
            if key == self._current_key:
                self.plot.show_spectrum(spectrum, f"{item.display_name} - identified elements")
                self.plot.mark_lines(marks[:24])
            if quant.lines:
                self.log(
                    "  survey composition (rough): "
                    + ", ".join(f"{q.element} {q.atomic_percent:.1f} %" for q in quant.lines)
                )
            if key == self._current_key:
                self._refresh_composition()
            self.lamp.set_state("ok", "IDENTIFIED")
            if not self.runner.synchronous:
                TableDialog(
                    f"Elements in {item.display_name}", pd.DataFrame(ident.rows()), None, self
                ).exec()

        return self.runner.start(job, done, self._error, label="identify elements")

    # ------------------------------------------------------------- uncertainty
    def run_uncertainty(self, n: int | None = None) -> bool:
        cur = self.current()
        if cur is None:
            self.log("select a fitted spectrum first")
            return False
        key, item = cur
        state = self.session.results.get(key)
        if state is None or state.result is None or state.selection is None:
            self.log("run AUTO FIT first; the bootstrap resamples a fitted model")
            return False
        if n is None:
            n, ok = QInputDialog.getInt(
                self, "Bootstrap uncertainties", "Replicates (Poisson or residual):", 100, 8, 5000
            )
            if not ok:
                return False
        sel = state.selection
        result = state.result
        count = int(n)

        def job() -> BootstrapResult:
            return bootstrap(sel.spectrum, result, n=count, seed=sel.seed)

        def done(boot: BootstrapResult) -> None:
            self.session.set_bootstrap(key, boot)
            self.tabs.setCurrentWidget(self.diagnostics)
            worst = max(
                (
                    (v["area"]["std"] / max(abs(v["area"]["p50"]), 1e-9), label)
                    for label, v in boot.summary.items()
                    if "area" in v
                ),
                default=(0.0, ""),
            )
            self.log(
                f"bootstrap {boot.n_succeeded}/{boot.n_requested} ({boot.mode}): largest relative "
                f"area spread {100 * worst[0]:.1f} % ({worst[1]})"
            )

        return self.runner.start(job, done, self._error, label="bootstrap")

    def copy_current_table(self) -> None:
        widget = self.tabs.currentWidget()
        if isinstance(widget, (ComponentsTable, ModelTable, CompositionPanel)):
            text = widget.copy_to_clipboard(selected_only=False)
            self.log(f"copied {len(text.splitlines()) - 1} rows to the clipboard")
        else:
            from PySide6.QtWidgets import QApplication

            QApplication.clipboard().setText(self.diagnostics.toPlainText())
            self.log("copied the diagnostics readout to the clipboard")

    def save_vbm_figure_dialog(self) -> None:
        cur = self.current()
        if cur is None:
            self.log("select a valence-band spectrum first")
            return
        default = Path(str(self.settings_store.value("export_dir", str(Path.home()))))
        name = default / f"{Path(cur[1].path).stem}_vbm.png"
        path, _ = QFileDialog.getSaveFileName(
            self, "Save VBM figure", str(name), "Images (*.png *.svg *.pdf)"
        )
        if path:
            self.save_vbm_figure(path)

    def save_vbm_figure(self, path: str | Path) -> Path | None:
        """The selected spectrum's valence-band figure (the edge is found first when
        it has not been yet); the format follows the extension (PNG if none)."""
        cur = self.current()
        if cur is None:
            self.log("select a valence-band spectrum first")
            return None
        key, item = cur
        edge = self.vb_edges.get(key) or self.valence_band_edge()
        if edge is None:
            return None
        from ..export.plots import plot_vb_edge

        p = Path(path)
        if p.suffix.lower() not in (".png", ".svg", ".pdf"):
            p = p.with_suffix(".png")
        plot_vb_edge(item.spectrum, edge, p, title=item.display_name)
        self.settings_store.setValue("export_dir", str(p.parent))
        self.log(f"VBM figure: {p}")
        return p

    def save_plot_dialog(self) -> None:
        cur = self.current()
        if cur is None:
            return
        default = str(Path(str(self.settings_store.value("last_dir", str(Path.home())))))
        name = Path(default) / f"{Path(cur[1].path).stem}_plot.png"
        path, _ = QFileDialog.getSaveFileName(self, "Save plot image", str(name), "PNG (*.png)")
        if path:
            self.save_plot(path)

    def save_plot(self, path: str | Path) -> Path:
        p = Path(path)
        self.plot.export_png(str(p))
        self.log(f"saved plot image: {p}")
        return p

    # ------------------------------------------------------------------ display
    def _on_result_changed(self, key: str) -> None:
        state = self.session.results[key]
        self.tree.set_status(key, state.status)
        if key == self._current_key:
            self._display_state(key, state)
        elif self._current_key is not None and key in self.session.siblings(self._current_key):
            self._refresh_composition()

    def _refresh_composition(self) -> None:
        """Composition of the current file from every fitted region in it."""
        cur = self.current()
        if cur is None:
            self.composition.show_result(None, "")
            return
        key, item = cur
        quant = self.session.composition(key)
        survey = self.survey_quant.get(key)
        if quant is None and survey is not None:
            # a survey without fitted regions: show the survey estimate instead
            self.composition.show_result(
                survey.to_quant_result(), f"{item.display_name} (survey estimate)"
            )
            return
        self.composition.show_result(
            quant, f"{item.path.name}: {len(self.session.siblings(key))} spectrum/spectra"
        )

    def _display_state(self, key: str, state: RegionState) -> None:
        item = self.session.items[key]
        result = state.result
        if result is None:
            return
        sel = state.selection
        self.plot.show_result(result, self._title_for(item, state))
        region = sel.region if sel is not None else None
        self.components.show_result(
            result, region.element if region else None, region.line if region else None
        )
        self.models.show_selection(sel)
        shown = state.as_selection()
        notes = shown.notes if shown is not None else state.notes
        self.diagnostics.display(result, sel, state.status, state.bootstrap, notes)
        self._refresh_composition()
        self.lamp.set_state(state.status)

    # ------------------------------------------------------------------ export / batch
    def export_dialog(self) -> None:
        cur = self.current()
        if cur is None:
            self.log("nothing to export")
            return
        fallback = str(cur[1].path.parent / "xps_autofit_results")
        default = Path(str(self.settings_store.value("export_dir", fallback)))
        dlg = ExportDialog(default, self)
        if dlg.exec() != ExportDialog.DialogCode.Accepted:
            return
        v = dlg.values()
        self.settings_store.setValue("export_dir", str(v["output_dir"]))
        self.export_current(v["output_dir"], v["formats"], v["bootstrap"])

    def export_current(
        self, output_dir: Path, formats: tuple[str, ...], bootstrap: int = 0
    ) -> bool:
        cur = self.current()
        if cur is None:
            return False
        key, item = cur
        state = self.session.results.get(key)
        sel = state.as_selection() if state is not None else None
        if sel is None or sel.best is None:
            self.log("fit the spectrum before exporting")
            return False
        best = sel.best
        options = RunOptions(Path(output_dir), formats=tuple(formats), bootstrap=bootstrap)
        spectrum = item.spectrum
        path = item.path

        def job() -> dict[str, str]:
            extra: dict[str, Any] = {"status": sel.status}
            if bootstrap > 0:
                from ..core.uncertainty import bootstrap as run_bootstrap

                extra["bootstrap"] = run_bootstrap(
                    sel.spectrum, best.result, n=bootstrap, seed=sel.seed
                ).to_dict()
            return write_region_outputs(path, spectrum, sel, options, extra)

        def done(outputs: dict[str, str]) -> None:
            for fmt, p in outputs.items():
                self.log(f"exported {fmt}: {p}")
            self.lamp.set_state(state.status if state else "ok")

        return self.runner.start(job, done, self._error, label="export")

    # ------------------------------------------------------------- RSF library
    def rsf_library_dialog(self) -> None:
        default = Path(str(self.settings_store.value("last_dir", str(Path.home()))))
        path, _ = QFileDialog.getOpenFileName(
            self, "RSF library", str(default), "RSF library (*.csv *.yaml *.yml)"
        )
        if path:
            self.load_rsf_library_file(path)

    def load_rsf_library_file(self, path: str | Path, persist: bool = True) -> RsfLibrary | None:
        """Use an instrument RSF library for the Composition tab and the series.

        Its factors replace the recipe's (and the Scofield table's) where it has the
        region's line; the choice is remembered.  ``None`` (and a log line) when the
        file cannot be read.
        """
        try:
            library = load_rsf_library(path)
        except RsfLibraryError as exc:
            self.log(f"RSF library not loaded: {exc}")
            return None
        self.session.rsf_library = library
        if persist:
            self.settings_store.setValue("quant/rsf_library", str(Path(path)))
        self.log(f"{library.describe()} from {Path(path).name}")
        self._refresh_composition()
        return library

    def clear_rsf_library(self) -> None:
        self.session.rsf_library = None
        self.settings_store.remove("quant/rsf_library")
        self.log("RSF library cleared: recipe factors, then the Scofield table")
        self._refresh_composition()

    # -------------------------------------------------------- composition series
    def composition_series_frame(self, order: str = "natural") -> pd.DataFrame:
        """One row per loaded file: the composition of its fitted regions (as in the
        Composition tab), or the survey estimate of a survey that was identified."""
        items: list[tuple[str, Any]] = []
        seen: set[Path] = set()
        for key in self.session.order:
            item = self.session.items[key]
            if item.path in seen:
                continue
            seen.add(item.path)
            quant = self.session.composition(key)
            if quant is None:
                survey = next(
                    (
                        self.survey_quant[k]
                        for k in self.session.siblings(key)
                        if k in self.survey_quant
                    ),
                    None,
                )
                quant = survey.to_quant_result() if survey is not None else None
            items.append((item.path.stem, quant))
        return composition_series(items, order=order)

    def composition_series_dialog(self) -> SeriesDialog | None:
        frame = self.composition_series_frame()
        n_ok = int(frame["status"].isin(("OK", WITHHELD)).sum()) if len(frame.index) else 0
        if n_ok < 1:
            self.log(
                "no file has a composition yet: fit the regions (FIT ALL) or IDENTIFY a survey"
            )
            return None
        self.log(f"composition series: {len(frame.index)} file(s), {n_ok} with a composition")
        n_held = int((frame["status"] == WITHHELD).sum())
        if n_held:
            self.log(f"{n_held} of these withheld: an area has no standard error")
        dlg = SeriesDialog(
            frame, export=lambda origin: self.export_series_dialog(origin), parent=self
        )
        if not self.runner.synchronous:
            dlg.exec()
        return dlg

    def export_series_dialog(self, origin: bool) -> None:
        default = Path(str(self.settings_store.value("export_dir", str(Path.home()))))
        name = "composition_series_origin.csv" if origin else "composition_series.csv"
        path, _ = QFileDialog.getSaveFileName(
            self, "Export composition series", str(default / name), "CSV (*.csv)"
        )
        if path:
            self.export_series(path, origin=origin, open_after=origin)

    def export_series(
        self,
        path: str | Path,
        origin: bool = False,
        open_after: bool = False,
        opener: Callable[[Path], str] | None = None,
    ) -> Path:
        """Write the composition series as plain CSV or as CSV for Origin."""
        frame = self.composition_series_frame()
        p = Path(path)
        if origin:
            write_origin_csv(p, series_origin_columns(frame))
        else:
            frame.to_csv(p, index=False)
        self.settings_store.setValue("export_dir", str(p.parent))
        self.log(f"composition series: {p}")
        if open_after:
            (opener or open_in_origin)(p)
        return p

    # ------------------------------------------------------------------ report
    def export_report_dialog(self) -> None:
        cur = self.current()
        if cur is None:
            self.log("select a spectrum of the file to report on")
            return
        default = Path(str(self.settings_store.value("export_dir", str(Path.home()))))
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Export report",
            str(default / f"{cur[1].path.stem}_report.pdf"),
            "PDF (*.pdf)",
        )
        if path:
            self.export_report(path)

    def export_report(self, path: str | Path) -> Path | None:
        """PDF of the current file: every fitted region of it and its composition."""
        from ..export.report import ReportREELS, ReportRegion, ReportUPS, ReportVB, write_report

        cur = self.current()
        if cur is None:
            self.log("select a spectrum of the file to report on")
            return None
        key, item = cur
        regions: list[ReportRegion] = []
        bands = [
            ReportVB(
                "VB",
                self.session.items[k].spectrum,
                self.vb_edges[k],
                self.session.items[k].display_name,
            )
            for k in self.session.siblings(key)
            if k in self.vb_edges
        ]
        ups = [
            ReportUPS("UPS", self.ups_results[k], self.session.items[k].display_name)
            for k in self.session.siblings(key)
            if k in self.ups_results
        ]
        reels = [
            ReportREELS("REELS", self.reels_results[k], self.session.items[k].display_name)
            for k in self.session.siblings(key)
            if k in self.reels_results
        ]
        for k in self.session.siblings(key):
            st = self.session.results.get(k)
            if st is None or st.result is None or st.selection is None:
                continue
            sel = st.as_selection()
            best = sel.best if sel is not None else None
            region = st.selection.region
            assignments = {}
            for c in st.result.majors():
                found = suggest_assignments(region.element, region.line, c.center)
                if found:
                    assignments[c.label] = f"{found[0]['species']} ({found[0]['energy']:.1f})"
            regions.append(
                ReportRegion(
                    name=region.name,
                    result=st.result,
                    status=st.status,
                    variant=best.variant if best is not None else "",
                    grade=best.grade.letter if best is not None and best.grade else None,
                    spectrum_name=self.session.items[k].display_name,
                    notes=list(st.notes),
                    assignments=assignments,
                )
            )
        if not regions and not bands and not ups and not reels:
            self.log("nothing to report: fit the regions of this file first")
            return None
        recipe = self.session.recipe
        p = Path(path)
        if p.suffix.lower() != ".pdf":
            p = p.with_suffix(".pdf")
        write_report(
            p,
            regions,
            self.session.composition(key),
            sample=item.path.stem,
            source=str(item.path),
            recipe=recipe.name if recipe is not None else "manual settings",
            valence_bands=bands,
            ups=ups,
            reels=reels,
            charge_note=marked_charge(item.spectrum.history) or "",
        )
        self.settings_store.setValue("export_dir", str(p.parent))
        extra = f", {len(bands)} valence band(s)" if bands else ""
        extra += f", {len(ups)} UPS reading(s)" if ups else ""
        extra += f", {len(reels)} REELS band gap(s)" if reels else ""
        self.log(f"report: {p} ({len(regions)} region(s){extra})")
        return p

    # ------------------------------------------------------------------ Origin
    def export_origin_dialog(self) -> None:
        cur = self.current()
        if cur is None and not self._compare_keys:
            self.log("select a spectrum (or several for the comparison view) first")
            return
        stem = (
            "comparison"
            if self._compare_keys
            else re.sub(r"[^A-Za-z0-9._-]+", "_", cur[1].path.stem if cur else "spectrum")
        )
        default = Path(str(self.settings_store.value("export_dir", str(Path.home()))))
        path, _ = QFileDialog.getSaveFileName(
            self, "Export for Origin", str(default / f"{stem}{ORIGIN_SUFFIX}"), "CSV (*.csv)"
        )
        if path:
            self.export_for_origin(path, open_after=True)

    def export_for_origin(
        self,
        path: str | Path,
        open_after: bool = False,
        opener: Callable[[Path], str] | None = None,
    ) -> list[Path]:
        """Write what is on screen as CSV that Origin opens as a labelled workbook.

        The fit: binding energy, raw, background, envelope, components (on the
        background) and residual, plus ``…_components.csv`` with the parameter
        table.  The comparison view: X/Y pairs per spectrum.  A spectrum without a
        fit: energy and intensity.  With ``open_after`` the curves file is opened in
        Origin when it is installed (else in the default program).
        """
        p = Path(path)
        if not p.name.lower().endswith(".csv"):
            p = p.with_name(p.name + ".csv")
        written: list[Path] = []
        if self._compare_keys:
            entries = [
                (self.session.items[k].display_name, self.session.items[k].spectrum)
                for k in self._compare_keys
                if k in self.session.items
            ]
            written.append(write_origin_csv(p, overlay_columns(entries)))
        else:
            cur = self.current()
            if cur is None:
                self.log("select a spectrum first")
                return []
            key, item = cur
            state = self.session.results.get(key)
            if state is not None and state.result is not None:
                written.append(write_origin_csv(p, fit_columns(state.result)))
                stem = p.name[: -len(ORIGIN_SUFFIX)] if p.name.endswith(ORIGIN_SUFFIX) else p.stem
                table = p.with_name(f"{stem}{ORIGIN_COMPONENTS_SUFFIX}")
                written.append(write_origin_csv(table, component_columns(state.result)))
            else:
                written.append(write_origin_csv(p, spectrum_columns(item.spectrum)))
        self.settings_store.setValue("export_dir", str(p.parent))
        for w in written:
            self.log(f"Origin file: {w}")
        if open_after and written:
            how = (opener or open_in_origin)(written[0])
            self.log(
                "opened in Origin"
                if how == "origin"
                else "Origin was not found (Windows only; set XPS_AUTOFIT_ORIGIN to its "
                "path); opened with the default program - drag the file into Origin"
            )
        return written

    def batch_dialog(self) -> None:
        default = Path(str(self.settings_store.value("last_dir", str(Path.home()))))
        dlg = BatchDialog(default, self)
        dlg.add_paths(sorted({str(it.path) for it in self.session.items.values()}))
        if self.session.recipe is not None:
            idx = dlg.recipe.findData(self.session.recipe.name)
            if idx >= 0:
                dlg.recipe.setCurrentIndex(idx)
        if dlg.exec() != BatchDialog.DialogCode.Accepted:
            return
        v = dlg.values()
        self.run_batch(
            v["paths"],
            v["recipe"],
            v["output_dir"],
            v["formats"],
            v["charge_correct"],
            v["regions"],
        )

    def run_batch(
        self,
        paths: list[str],
        recipe_name: str,
        output_dir: Path,
        formats: tuple[str, ...],
        charge_correct: bool = True,
        regions: list[str] | None = None,
    ) -> bool:
        try:
            recipe = load_recipe(recipe_name)
        except Exception:
            self._error(traceback.format_exc())
            return False
        options = RunOptions(
            Path(output_dir),
            formats=tuple(formats),
            charge_correct=charge_correct,
            region_filter=regions,
        )

        def job() -> Any:
            return run_batch(paths, recipe, options)

        def done(batch: Any) -> None:
            n_regions = sum(len(f.regions) for f in batch.files)
            self.log(
                f"batch: {len(batch.files)} files, {n_regions} regions, "
                f"{batch.n_ok} ok -> {output_dir}"
            )
            summary = batch.summary_paths.get("summary_regions")
            frame = pd.read_csv(summary) if summary and Path(summary).exists() else pd.DataFrame()
            self.lamp.set_state("ok", "BATCH DONE")
            self._last_batch = (frame, Path(output_dir))
            if not self.runner.synchronous:
                TableDialog("Batch summary", frame, Path(output_dir), self).exec()

        return self.runner.start(job, done, self._error, label=f"batch ({len(paths)} inputs)")
