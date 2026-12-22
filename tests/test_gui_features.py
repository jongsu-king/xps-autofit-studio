"""Desktop features added in 0.3: diagnostics readout, bootstrap action, drag-and-drop,
recent files, copyable tables, model picking by row, background mode in the panel."""

from __future__ import annotations

import os
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6")
pytest.importorskip("pyqtgraph")

from PySide6.QtWidgets import QApplication  # noqa: E402

from tests.qt_helpers import dispose_window  # noqa: E402
from xps_autofit.gui.main_window import MainWindow  # noqa: E402
from xps_autofit.gui.panels import diagnostics_text  # noqa: E402
from xps_autofit.gui.theme import apply_theme  # noqa: E402
from xps_autofit.synthetic import example_dataset  # noqa: E402


@pytest.fixture(scope="module")
def app():
    app = QApplication.instance() or QApplication([])
    apply_theme(app)
    return app


@pytest.fixture(scope="module")
def data_dir(tmp_path_factory) -> Path:
    d = tmp_path_factory.mktemp("gui_data2")
    example_dataset(d, seed=9)
    return d


@pytest.fixture
def window(app):
    win = MainWindow(synchronous_jobs=True)
    win.settings_store.setValue("recent_files", [])
    win.show()
    app.processEvents()
    yield win
    dispose_window(win)
    app.processEvents()


def _fitted(window, app, data_dir, name="p3ht_aged_S2p.csv", recipe="p3ht"):
    keys = window.load_files([str(data_dir / name)])
    window.use_recipe(recipe)
    window.select_key(keys[0])
    assert window.auto_fit()
    app.processEvents()
    return keys[0]


def test_diagnostics_readout_and_model_rows(window, app, data_dir):
    key = _fitted(window, app, data_dir)
    text = window.diagnostics.toPlainText()
    assert "Durbin-Watson" in text and "MODEL" in text and "shirley/voigt" in text
    assert "CONVERGED" in text
    # the Models tab lists the variant and the Durbin-Watson value per candidate
    headers = [window.models.horizontalHeaderItem(c).text() for c in range(7)]
    assert headers[1] == "Model" and headers[4] == "DW"
    assert window.models.item(0, 1).text() == "shirley/voigt"
    # clicking a non-selected candidate shows it without changing the stored result
    state = window.session.results[key]
    best_n = state.result.majors()
    other = next(
        i for i, c in enumerate(state.selection.candidates) if c.result is not state.result
    )
    window.models.cellClicked.emit(other, 0)
    app.processEvents()
    assert "candidate" in window.diagnostics.toPlainText() or window.components.rowCount() > 0
    assert state.result.majors() == best_n


def test_bootstrap_action_fills_the_readout(window, app, data_dir):
    key = _fitted(window, app, data_dir)
    assert window.run_uncertainty(8)
    app.processEvents()
    boot = window.session.results[key].bootstrap
    assert boot is not None and boot.n_succeeded == 8
    text = window.diagnostics.toPlainText()
    assert "BOOTSTRAP" in text and "8/8 replicates" in text
    assert window.tabs.currentWidget() is window.diagnostics
    # a manual refit clears the bootstrap, since it belongs to the previous model
    window.add_component()
    app.processEvents()
    assert window.session.results[key].bootstrap is None


def test_drop_folder_and_recent_files(window, app, data_dir):
    keys = window.load_dropped([str(data_dir)])
    assert len(keys) >= 5
    recent = window.recent_files()
    assert recent and all(Path(p).exists() for p in recent)
    assert window.menu_recent.isEnabled()
    assert window.load_dropped([str(data_dir / "truth.json")]) == []
    assert "no supported" in window.log_panel.toPlainText()


def test_copy_table_to_clipboard(window, app, data_dir):
    _fitted(window, app, data_dir)
    text = window.components.copy_to_clipboard(selected_only=False)
    lines = text.splitlines()
    assert lines[0].startswith("Component\tCentre (eV)")
    assert len(lines) == window.components.rowCount() + 1
    assert "thiophene C-S-C" in text
    assert QApplication.clipboard().text() == text


def test_cursor_readout_and_reset_view(window, app, data_dir):
    _fitted(window, app, data_dir)
    window.plot.cursorMoved.emit(164.25, 12345.0)
    app.processEvents()
    assert "164.250" in window.cursor_label.text()
    window.plot.reset_view()  # must not raise with a result displayed


def test_background_mode_and_shape_round_trip_in_panel(window, app, data_dir):
    keys = window.load_files([str(data_dir / "p3ht_fresh_S2p.csv")])
    window.select_key(keys[0])
    window.settings.element.setCurrentText("S")
    window.settings.line.setCurrentText("2p")
    window.settings.bg_mode.setCurrentText("active")
    window.settings.shape.setCurrentText("doniach_sunjic")
    assert window.settings.asym_hi.isEnabled()
    window.settings.asym_hi.setValue(0.2)
    region = window.settings.region_spec(window.session.items[keys[0]].spectrum)
    assert region.background.mode == "active" and region.shape == "doniach_sunjic"
    assert region.constraints.asym == (0.0, 0.2)
    window.settings.load_region(region)
    assert window.settings.bg_mode.currentText() == "active"
    window.settings.shape.setCurrentText("voigt")
    assert not window.settings.asym_hi.isEnabled()
    window.settings.max_n.setValue(1)
    assert window.auto_fit()
    app.processEvents()
    state = window.session.results[keys[0]]
    assert state.result.background.info["mode"] == "active"
    assert "active" in window.diagnostics.toPlainText()


def test_remove_spectrum_and_save_plot(window, app, data_dir, tmp_path):
    key = _fitted(window, app, data_dir)
    out = window.save_plot(tmp_path / "plot.png")
    assert out.exists() and out.stat().st_size > 1000
    window.remove_current_spectrum()
    app.processEvents()
    assert key not in window.session.items
    assert window.diagnostics.toPlainText().startswith("No fit yet")


def test_diagnostics_text_without_result():
    assert diagnostics_text(None, None).startswith("No fit yet")


def test_valence_band_edge_in_the_app(window, app, tmp_path):
    from xps_autofit.synthetic import synthesize_valence_band

    spec, truth = synthesize_valence_band(vbm=1.5, seed=2)
    path = tmp_path / "vb.csv"
    rows = [f"{a:.3f},{int(b)}" for a, b in zip(spec.energy, spec.intensity)]
    path.write_text("Binding Energy (eV),Counts\n" + "\n".join(rows) + "\n", encoding="utf-8")
    assert window.valence_band_edge() is None  # nothing selected
    keys = window.load_files([str(path)])
    window.select_key(keys[0])
    figure = tmp_path / "vb_vbm.png"
    edge = window.valence_band_edge(figure=figure)
    app.processEvents()
    assert edge is not None and abs(edge.vbm - truth["vbm"]) < 0.05
    assert window.vb_edges[keys[0]] is edge
    assert figure.stat().st_size > 10_000
    log = window.log_panel.toPlainText()
    assert f"VBM {edge.vbm:.3f}" in log and "first band maximum" in log
    names = [item.name() for item in window.plot.main.listDataItems()]
    assert names == ["Raw", "Baseline", "Leading edge"]
    assert window.act_vbm.shortcut().toString() == "Ctrl+Shift+V"
    # Save VBM figure…: the format follows the extension
    svg = window.save_vbm_figure(tmp_path / "vb_fig.svg")
    assert svg is not None and svg.read_text().startswith("<?xml")
    assert window.save_vbm_figure(tmp_path / "vb_fig").suffix == ".png"
    assert window.act_vbm_figure in window.menuBar().actions()[2].menu().actions()
    # the PDF report of the file carries the valence band (summary + one page)
    pdf = window.export_report(tmp_path / "vb_report.pdf")
    raw = pdf.read_bytes()
    assert raw.count(b"/Type /Page") - raw.count(b"/Type /Pages") == 2
    assert "1 valence band(s)" in window.log_panel.toPlainText()
    # a spectrum without a fit does not keep the last fit's residual scale
    assert window.plot.resid.getViewBox().viewRange()[1] == pytest.approx([-1.0, 1.0])
    # a spectrum without an edge is reported, not drawn
    window.plot.show_spectrum(spec, "")
    flat = tmp_path / "flat.csv"
    flat.write_text(
        "Binding Energy (eV),Counts\n" + "\n".join(f"{e:.3f},50" for e in spec.energy) + "\n",
        encoding="utf-8",
    )
    k2 = window.load_files([str(flat)])
    window.select_key(k2[0])
    assert window.valence_band_edge() is None
    assert "no valence-band edge" in window.log_panel.toPlainText()
    # a recipe's report: vbm region gives the range and the edge window
    import yaml

    recipe_path = tmp_path / "oxide_vb.yaml"
    recipe_path.write_text(
        yaml.safe_dump(
            {
                "name": "oxide_vb",
                "regions": [
                    {
                        "name": "VB",
                        "range": [-2.0, 10.0],
                        "fit": False,
                        "report": "vbm",
                        "vbm_edge_window": [0.3, 0.7],
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    window.use_recipe_file(recipe_path)
    window.select_key(keys[0])
    edge = window.valence_band_edge()
    assert edge is not None and edge.edge_window == (0.3, 0.7)
    assert edge.baseline.lo >= -2.0 and abs(edge.vbm - truth["vbm"]) < 0.05
    assert "recipe region 'VB'" in window.log_panel.toPlainText()
    # removing the spectrum forgets its edge
    window.remove_current_spectrum()
    assert keys[0] not in window.vb_edges


def test_ups_and_band_offset_in_the_app(window, app, data_dir, tmp_path):
    from xps_autofit.automation.band_offset import Value
    from xps_autofit.gui.dialogs import BandOffsetDialog, UPSDialog
    from xps_autofit.synthetic import synthesize_ups

    spec, truth = synthesize_ups(work_function=4.5, vbm=0.9, seed=3)
    path = tmp_path / "film_ups.csv"
    rows = [f"{a:.3f},{int(b)}" for a, b in zip(spec.energy, spec.intensity)]
    path.write_text("Binding Energy (eV),Counts\n" + "\n".join(rows) + "\n", encoding="utf-8")
    assert window.ups_analysis() is None and window.ups_dialog() is None  # nothing selected
    keys = window.load_files([str(path)])
    window.select_key(keys[0])
    dlg = window.ups_dialog()
    assert isinstance(dlg, UPSDialog)
    assert dlg.values() == {"photon_energy": 21.218, "fermi_level": 0.0, "valence": True}
    dlg.set_photon_energy(40.814)
    assert dlg.source.currentIndex() == 1 and not dlg.hv.isEnabled()
    dlg.set_photon_energy(10.2)
    assert dlg.hv.isEnabled() and dlg.values()["photon_energy"] == 10.2
    figure = tmp_path / "film_ups.png"
    res = window.ups_analysis(**{**UPSDialog(None, 0.0).values(), "figure": figure})
    app.processEvents()
    assert res is not None and abs(res.work_function - 4.5) < 0.05
    assert res.valence is not None and keys[0] not in window.vb_edges
    assert figure.stat().st_size > 10_000
    log = window.log_panel.toPlainText()
    assert f"work function {res.work_function:.3f}" in log and "ionization energy" in log
    names = [item.name() for item in window.plot.main.listDataItems()]
    assert names[:3] == ["Raw", "Baseline", "Cutoff edge"] and len(names) == 5
    assert window.save_ups_figure(tmp_path / "ups_fig.svg").read_text().startswith("<?xml")
    assert window.act_ups.shortcut().toString() == "Ctrl+Shift+U"
    pdf = window.export_report(tmp_path / "ups_report.pdf")  # summary + one UPS page
    raw = pdf.read_bytes()
    assert raw.count(b"/Type /Page") - raw.count(b"/Type /Pages") == 2
    menu = window.menuBar().actions()[2].menu().actions()
    for act in (window.act_ups, window.act_ups_figure, window.act_band_offset):
        assert act in menu
    # band offset: core levels from a fit, the VBM from the UPS reading
    assert window.save_band_diagram(tmp_path / "none.png") is None
    _fitted(window, app, data_dir, "cu2o_Cu2p3.txt", "cu2o")
    cores = window.core_level_choices()
    assert cores and all(isinstance(v, Value) for _t, v in cores)
    vbms = window.vbm_choices()
    assert [v.value for _t, v in vbms] == [res.valence.vbm]
    dlg = window.band_offset_dialog()
    assert isinstance(dlg, BandOffsetDialog)
    assert dlg.boxes["a_core"].count() == len(cores)
    text, core = cores[0]
    dlg.set_value("a_core", text)
    interface_a = round(core.value + 0.2, 3)
    dlg.set_value("interface_a", f"{interface_a:.3f}+-0.01")
    dlg.set_value("a_vbm", vbms[0][0])
    dlg.set_value("b_core", "1021.90+-0.02")
    dlg.set_value("b_vbm", "2.90+-0.03")
    dlg.set_value("interface_b", "1021.70")
    dlg.set_value("a_gap", "2.1")
    dlg.set_value("b_gap", "3.3")
    dlg.a_name.setText("Cu2O")
    values = dlg.values()
    assert values["a_core"] == core and values["b_core"] == "1021.90+-0.02"
    offset = window.band_offset(**values)
    assert offset is not None
    expected = (core.value - res.valence.vbm) - (1021.90 - 2.90) - (interface_a - 1021.70)
    assert offset.valence_offset == pytest.approx(expected)
    assert offset.a.name == "Cu2O" and offset.b.name == "B"
    assert "valence-band offset" in window.log_panel.toPlainText()
    assert window.save_band_diagram(tmp_path / "band.svg").read_text().startswith("<?xml")
    assert window.band_offset(**{**values, "b_vbm": "high"}) is None
    assert "neither a number nor a file" in window.log_panel.toPlainText()


def test_reels_band_gap_in_the_app(window, app, tmp_path):
    from xps_autofit.automation.band_offset import Value
    from xps_autofit.automation.reels import find_reels
    from xps_autofit.synthetic import synthesize_reels

    spec, _ = synthesize_reels(2.1, 1.0, seed=3, elastic_fwhm=0.6)
    path = tmp_path / "cu2o_reels.csv"
    rows = [f"{a:.4f},{int(b)}" for a, b in zip(spec.energy, spec.intensity)]
    path.write_text("Kinetic Energy (eV),Counts\n" + "\n".join(rows) + "\n", encoding="utf-8")
    assert window.reels_analysis() is None  # nothing selected
    assert window.act_reels.shortcut().toString() == "Ctrl+Shift+G"
    keys = window.load_files([str(path)])
    window.select_key(keys[0])
    figure = tmp_path / "gap.png"
    res = window.reels_analysis(figure=figure)
    app.processEvents()
    assert res is not None and abs(res.band_gap - 2.1) < 0.25
    assert res.band_gap == pytest.approx(find_reels(spec).band_gap, abs=1e-6)
    assert res.primary_energy == pytest.approx(1000.0, abs=0.01)  # through the BE conversion
    assert figure.stat().st_size > 10_000
    assert f"band gap {res.band_gap:.3f}" in window.log_panel.toPlainText()
    names = [item.name() for item in window.plot.main.listDataItems()]
    assert names[:3] == ["Raw", "Baseline", "Onset line"]
    assert names[3].startswith("Threshold fit")
    # the energy-loss axis increases to the right; other views go back to binding energy
    assert not window.plot.main.getViewBox().state["xInverted"]
    assert window.plot._labels[("resid", "bottom")] == "Energy loss (eV)"
    window.plot.show_spectrum(spec.to_binding(1486.6), "")
    assert window.plot.main.getViewBox().state["xInverted"]
    assert window.plot._labels[("resid", "bottom")] == "Binding energy (eV)"
    assert window.save_reels_figure(tmp_path / "gap.svg").read_text().startswith("<?xml")
    pdf = window.export_report(tmp_path / "reels_report.pdf")  # summary + one REELS page
    raw = pdf.read_bytes()
    assert raw.count(b"/Type /Page") - raw.count(b"/Type /Pages") == 2
    menu = window.menuBar().actions()[2].menu().actions()
    assert window.act_reels in menu and window.act_reels_figure in menu
    # the gaps are offered for the conduction-band offset
    gaps = window.gap_choices()
    assert [v.value for _t, v in gaps] == [res.band_gap, res.threshold.band_gap]
    assert all(isinstance(v, Value) for _t, v in gaps)
    dlg = window.band_offset_dialog()
    assert dlg.boxes["a_gap"].count() == 2
    dlg.set_value("a_gap", gaps[0][0])
    for key, text in (
        ("a_core", "932.40"),
        ("a_vbm", "0.40"),
        ("b_core", "1021.90"),
        ("b_vbm", "2.60"),
        ("interface_a", "932.55"),
        ("interface_b", "1021.75"),
    ):
        dlg.set_value(key, text)
    values = dlg.values()
    assert values["a_gap"] == gaps[0][1] and values["b_gap"] is None
    dlg.set_value("b_gap", "3.3")
    offset = window.band_offset(**dlg.values())
    assert offset is not None and offset.a.gap == gaps[0][1]
    assert offset.conduction_offset == pytest.approx(offset.valence_offset + res.band_gap - 3.3)
    window.remove_current_spectrum()
    assert keys[0] not in window.reels_results
