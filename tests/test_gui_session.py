"""Session files: save what is open and fitted, restore it in a fresh window."""

from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6")
pytest.importorskip("pyqtgraph")

from PySide6.QtWidgets import QApplication  # noqa: E402

from tests.qt_helpers import dispose_window  # noqa: E402
from xps_autofit.gui.main_window import MainWindow  # noqa: E402
from xps_autofit.gui.session import Session  # noqa: E402
from xps_autofit.gui.session_file import SESSION_FORMAT, restore_session, save_session  # noqa: E402
from xps_autofit.gui.theme import apply_theme  # noqa: E402
from xps_autofit.recipes import load_recipe  # noqa: E402
from xps_autofit.synthetic import example_dataset  # noqa: E402


@pytest.fixture(scope="module")
def app():
    app = QApplication.instance() or QApplication([])
    apply_theme(app)
    return app


@pytest.fixture(scope="module")
def data_dir(tmp_path_factory) -> Path:
    d = tmp_path_factory.mktemp("gui_session")
    example_dataset(d, seed=17)
    return d


def _window(app):
    win = MainWindow(synchronous_jobs=True)
    win.show()
    app.processEvents()
    return win


def test_session_round_trip(app, data_dir, tmp_path):
    win = _window(app)
    try:
        keys = win.load_files(
            [str(data_dir / "p3ht_aged_multi.vms"), str(data_dir / "p3ht_fresh_S2p.csv")]
        )
        assert len(keys) == 3
        win.use_recipe("p3ht")
        win.select_key(keys[0])
        win.fit_all(keys[:2])  # both regions of the VAMAS file; the CSV stays unfitted
        app.processEvents()
        assert all(win.session.state(k).result is not None for k in keys[:2])
        # user edits that must survive: a title, a component name, a charge shift
        assert win.rename_spectrum(keys[0], "P3HT aged, sulfur")
        old_label = win.session.state(keys[0]).result.majors()[0].label
        assert win.rename_component(old_label, "thiophene (renamed)")
        win.session.shift_file(keys[2], 0.4, "simulated charge correction")
        before = {k: win.session.state(k).result.params for k in keys[:2]}
        status_before = {k: win.session.state(k).status for k in keys[:2]}
        energy_before = win.session.items[keys[2]].spectrum.energy.copy()
        path = win.save_session(tmp_path / "work")
        assert path.suffix == ".xpsession" and path.exists()
        data = json.loads(path.read_text(encoding="utf-8"))
        assert data["format"] == SESSION_FORMAT and data["recipe"]["name"] == "p3ht"
        assert [e["name"] for e in data["spectra"]][0] == "P3HT aged, sulfur"
        assert data["spectra"][2]["shift_eV"] == pytest.approx(0.4)
        assert "result" in data["spectra"][0] and "result" not in data["spectra"][2]
    finally:
        dispose_window(win)

    fresh = _window(app)
    try:
        restored = fresh.open_session(path)
        assert restored == keys
        assert fresh.session.recipe is not None and fresh.session.recipe.name == "p3ht"
        assert fresh.session.items[keys[0]].display_name == "P3HT aged, sulfur"
        assert np.allclose(fresh.session.items[keys[2]].spectrum.energy, energy_before)
        for k in keys[:2]:
            st = fresh.session.state(k)
            assert st.result is not None and st.status == status_before[k]
            for name, p in before[k].items():
                assert st.result.params[name]["value"] == pytest.approx(p["value"], rel=1e-9)
            assert st.selection is not None and len(st.selection.candidates) == 1
            assert "restored from a session file" in st.notes[-1]
        labels = [c.label for c in fresh.session.state(keys[0]).result.majors()]
        assert "thiophene (renamed)" in labels
        assert fresh.session.state(keys[2]).result is None
        assert fresh._current_key == keys[0]
        assert fresh.tree.topLevelItemCount() == 2
        # the composition of the file is available again (both regions fitted)
        assert fresh.session.composition(keys[0]) is not None
        text = fresh.log_panel.toPlainText()
        assert "3 spectra, 2 fits restored" in text
    finally:
        dispose_window(fresh)


def test_session_restore_tolerates_missing_files_and_bad_input(app, data_dir, tmp_path):
    win = _window(app)
    try:
        keys = win.load_files([str(data_dir / "p3ht_aged_S2p.csv")])
        win.use_recipe("p3ht")
        win.select_key(keys[0])
        assert win.auto_fit()
        app.processEvents()
        path = save_session(tmp_path / "one.xpsession", win.session)
        data = json.loads(path.read_text(encoding="utf-8"))
        data["spectra"].append({"path": str(tmp_path / "gone.csv"), "index": 0, "name": "x"})
        data["spectra"].append(dict(data["spectra"][0], index=7))  # no such spectrum in the file
        (tmp_path / "edited.xpsession").write_text(json.dumps(data), encoding="utf-8")
    finally:
        dispose_window(win)

    fresh = _window(app)
    try:
        restored = fresh.open_session(tmp_path / "edited.xpsession")
        assert restored == keys
        text = fresh.log_panel.toPlainText()
        assert "missing file" in text and "spectrum 8 not found" in text
        assert fresh.session.state(keys[0]).result is not None
        # opening the same session again does not duplicate anything
        assert fresh.open_session(tmp_path / "edited.xpsession") == keys
        assert len(fresh.session.order) == 1
        # not a session file
        (tmp_path / "bad.xpsession").write_text(json.dumps({"format": 99}), encoding="utf-8")
        assert fresh.open_session(tmp_path / "bad.xpsession") == []
        assert "cannot open session" in fresh.log_panel.toPlainText()
        (tmp_path / "broken.xpsession").write_text("{", encoding="utf-8")
        assert fresh.open_session(tmp_path / "broken.xpsession") == []
        # a spectrum that already has a fit keeps it unless asked otherwise
        report = restore_session(path, fresh.session)
        assert report.keys == keys and report.kept == keys and report.restored == []
        assert any("kept the fit" in m for m in report.messages)
        report = restore_session(path, fresh.session, replace_fits=True)
        assert report.restored == keys and report.kept == []
        # an exported project file is not a session file
        project = fresh.export_current(tmp_path / "exp", ("json",))
        assert project
        project_json = next((tmp_path / "exp").glob("*.json"))
        assert fresh.open_session(project_json) == []
        assert "exported project file" in fresh.log_panel.toPlainText()
        # malformed entries are skipped, not fatal
        data = json.loads(path.read_text(encoding="utf-8"))
        data["spectra"].append({"path": 12, "index": "x"})
        data["spectra"].append("nonsense")
        (tmp_path / "odd.xpsession").write_text(json.dumps(data), encoding="utf-8")
        assert fresh.open_session(tmp_path / "odd.xpsession") == keys
        assert "malformed spectrum entry" in fresh.log_panel.toPlainText()
        data["spectra"] = {}
        (tmp_path / "odd2.xpsession").write_text(json.dumps(data), encoding="utf-8")
        assert fresh.open_session(tmp_path / "odd2.xpsession") == []
        # a recipe file that disappears does not crash the recipe box
        from xps_autofit.recipes import load_recipe, save_recipe

        yaml_path = tmp_path / "temp_recipe.yaml"
        save_recipe(load_recipe("p3ht"), yaml_path)
        fresh.use_recipe_file(yaml_path)
        assert fresh.session.recipe is not None and fresh.session.recipe.source == str(yaml_path)
        yaml_path.unlink()
        fresh.use_recipe("cu2o")
        fresh.use_recipe_file(yaml_path)
        assert fresh.session.recipe is None
        assert "cannot load recipe" in fresh.log_panel.toPlainText()
        assert fresh.settings.recipe_combo.currentIndex() == 0
    finally:
        dispose_window(fresh)


def test_withheld_fit_is_shown_and_survives_a_session(app, data_dir, tmp_path):
    """A fit without standard errors shows WITHHELD (lamp, sample tree, Diagnostics,
    Models preview) and comes back as such from a session file."""
    from tests.test_withheld import narrow_recipe
    from xps_autofit.automation.model_selection import select_model

    win = _window(app)
    try:
        keys = win.load_files([str(data_dir / "p3ht_aged_multi.vms")])
        key = next(k for k in keys if "C 1s" in win.session.items[k].display_name)
        win.select_key(key)
        spec = win.session.items[key].spectrum
        region = narrow_recipe().region("C 1s")
        win.session.set_selection(key, select_model(spec, region, fixed_n=4, n_starts=1))
        app.processEvents()
        assert win.session.state(key).status == "withheld"
        assert win.lamp.label.text() == "WITHHELD"
        assert "WITHHELD" in win.diagnostics.toPlainText()
        assert "no standard error for the area of" in win.diagnostics.toPlainText()
        # with the other region fitted normally the composition is withheld as a whole
        other = next(k for k in keys if k != key)
        s2p = select_model(
            win.session.items[other].spectrum, narrow_recipe().region("S 2p"), fixed_n=2, n_starts=1
        )
        assert s2p.status == "ok"
        win.use_recipe("p3ht")
        win.session.set_selection(other, s2p)
        app.processEvents()
        quant = win.session.composition(key)
        assert quant.status == "WITHHELD"
        assert {e.label: e.withheld for e in quant.entries} == {"C 1s": True, "S 2p": False}
        assert "WITHHELD. atomic % from 2 region(s)" in win.composition.status.text()
        frame = win.composition_series_frame()
        assert list(frame["status"]) == ["WITHHELD"] and frame["C at%"].notna().all()
        dialog = win.composition_series_dialog()
        assert dialog is not None and len(dialog.curves) == 2
        assert "1 of these withheld" in win.log_panel.toPlainText()
        dialog.close()
        dialog.deleteLater()
        # a manual refit does not hide the missing errors
        win.session.set_manual(key, win.session.state(key).result, [])
        app.processEvents()
        assert win.session.state(key).status == "withheld"
        assert win.session.composition(key).status == "WITHHELD"
        assert win.session.undo(key)
        path = save_session(tmp_path / "held", win.session)
    finally:
        dispose_window(win)
        app.processEvents()
    win2 = _window(app)
    try:
        restore_session(path, win2.session)
        win2.select_key(key)
        app.processEvents()
        assert win2.session.state(key).status == "withheld"
        assert win2.lamp.label.text() == "WITHHELD"
    finally:
        dispose_window(win2)
        app.processEvents()


def test_manual_refit_without_errors_is_withheld(app, data_dir, tmp_path):
    """A manual refit that ends on its limits is WITHHELD everywhere; fixing the widths
    gives standard errors and the MANUAL FIT label back."""
    from tests.test_withheld import narrow_recipe
    from xps_autofit.automation.model_selection import select_model

    win = _window(app)
    try:
        keys = win.load_files([str(data_dir / "p3ht_aged_multi.vms")])
        key = next(k for k in keys if "C 1s" in win.session.items[k].display_name)
        win.select_key(key)
        spec = win.session.items[key].spectrum
        region = narrow_recipe().region("C 1s")
        win.session.set_selection(key, select_model(spec, region, fixed_n=4, n_starts=1))
        assert win.refit()
        app.processEvents()
        state = win.session.state(key)
        assert state.manual is not None and state.status == "withheld"
        assert win.lamp.label.text() == "WITHHELD"
        assert state.notes[0].startswith("withheld: no standard error for the area of")
        assert "manual refit: " in win.log_panel.toPlainText()
        assert "; withheld: no standard error" in win.log_panel.toPlainText()
        sel = state.as_selection()
        assert sel.status == "withheld" and sel.notes[0] == state.notes[0]
        assert "manual refit after user edits" in sel.notes

        labels = [c.label for c in state.result.majors()]
        for label in labels:
            assert win.components.set_lock(label, "vary_width", True)
            app.processEvents()
        state = win.session.state(key)
        assert state.result.areas_without_errors() == [] and state.status == "manual"
        assert win.lamp.label.text() == "MANUAL FIT"
        sel = state.as_selection()
        # the reason for the automatic fit stays on record, but not as one of this result
        assert not any(n.startswith("withheld") for n in sel.notes)
        assert any(n.startswith("before the edits: withheld") for n in sel.notes)
        assert "before the edits: withheld" in win.diagnostics.toPlainText()
        assert all(win.session.undo(key) for _ in labels)
        assert win.session.state(key).status == "withheld"
    finally:
        dispose_window(win)
        app.processEvents()


@pytest.mark.parametrize("old_status", ["ok", "manual"])
def test_older_session_with_missing_errors_opens_as_withheld(app, data_dir, tmp_path, old_status):
    """Files written before ``withheld`` existed call such a fit ok or manual."""
    from tests.test_withheld import narrow_recipe
    from xps_autofit.automation.model_selection import select_model

    session = Session()
    keys = session.load_paths([data_dir / "p3ht_aged_multi.vms"])
    key = next(k for k in keys if "C 1s" in session.items[k].display_name)
    region = narrow_recipe().region("C 1s")
    fit = select_model(session.items[key].spectrum, region, fixed_n=4, n_starts=1)
    session.set_selection(key, fit)
    path = save_session(tmp_path / "old", session)
    data = json.loads(path.read_text(encoding="utf-8"))
    entry = next(e for e in data["spectra"] if "result" in e)
    entry["result"].update(status=old_status, notes=["an old note"])
    path.write_text(json.dumps(data), encoding="utf-8")
    fresh = Session()
    restore_session(path, fresh)
    state = fresh.state(key)
    assert state.status == "withheld"
    assert state.notes[0].startswith("withheld: no standard error")
    assert "an old note" in state.notes


def test_charge_alignment_on_a_withheld_reference(app, data_dir, tmp_path, monkeypatch):
    """ALIGN still shifts the file, says that the reference is withheld, and the mark
    stays in the record until the file is aligned on a position with a standard error."""
    from tests.test_withheld import narrow_recipe
    from xps_autofit.automation.model_selection import select_model
    from xps_autofit.core.preprocessing import CHARGE_WITHHELD, marked_charge
    from xps_autofit.export import report

    def fit(win, key, recipe):
        spectrum = win.session.items[key].spectrum
        sel = select_model(spectrum, recipe.region("C 1s"), fixed_n=4, n_starts=1)
        win.session.set_selection(key, sel)
        win.select_key(key)
        app.processEvents()

    win = _window(app)
    monkeypatch.setattr(win, "fit_all", lambda keys: len(keys))  # refits are tested elsewhere
    try:
        keys = win.load_files([str(data_dir / "p3ht_aged_multi.vms")])
        key = next(k for k in keys if "C 1s" in win.session.items[k].display_name)
        fit(win, key, narrow_recipe())
        assert win.align_charge(284.7, "C-C/C-H")
        assert f"charge correction {CHARGE_WITHHELD}" in win.log_panel.toPlainText()
        for k in keys:  # every spectrum of the file carries the mark
            assert marked_charge(win.session.items[k].spectrum.history)
        path = save_session(tmp_path / "aligned", win.session)
    finally:
        dispose_window(win)
        app.processEvents()

    win = _window(app)
    monkeypatch.setattr(win, "fit_all", lambda keys: len(keys))
    notes = []
    monkeypatch.setattr(
        report, "write_report", lambda *args, **kwargs: notes.append(kwargs["charge_note"])
    )
    try:
        restore_session(path, win.session)
        history = win.session.items[key].spectrum.history
        assert marked_charge(history), "the mark survives saving and reopening"
        fit(win, key, load_recipe("p3ht"))
        win.export_report(tmp_path / "a.pdf")
        # aligning again on a normal fit removes it, even when nothing has to move
        center = win.session.state(key).result.majors()[0].center
        assert not win.align_charge(center, "C-C/C-H")
        assert "the earlier mark is removed" in win.log_panel.toPlainText()
        assert marked_charge(win.session.items[key].spectrum.history) is None
        assert win.session.state(key).result is not None, "the fit stays"
        win.export_report(tmp_path / "b.pdf")
        assert notes[0].endswith(CHARGE_WITHHELD) and notes[1] == ""
    finally:
        dispose_window(win)
        app.processEvents()


def test_model_preview_marks_candidates_without_errors(app, data_dir):
    """A row of the Models tab that has no standard errors is not shown as converged."""
    from tests.test_withheld import narrow_recipe
    from xps_autofit.automation.model_selection import select_model

    win = _window(app)
    try:
        keys = win.load_files([str(data_dir / "p3ht_aged_multi.vms")])
        key = next(k for k in keys if "C 1s" in win.session.items[k].display_name)
        win.select_key(key)
        spec, recipe = win.session.items[key].spectrum, narrow_recipe()
        sel = select_model(spec, recipe.region("C 1s"), fixed_n=4, n_starts=1)
        free = select_model(spec, load_recipe("p3ht").region("C 1s"), fixed_n=4, n_starts=1)
        assert free.status == "ok"
        free.candidates.append(sel.best)
        win.session.set_selection(key, free)
        app.processEvents()
        assert "CONVERGED" in win.diagnostics.toPlainText()
        win._show_model(1)
        assert "WITHHELD" in win.diagnostics.toPlainText()
    finally:
        dispose_window(win)
        app.processEvents()
