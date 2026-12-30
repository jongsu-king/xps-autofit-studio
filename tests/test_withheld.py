"""Results without standard errors are reported as ``withheld``, not as ``ok``."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

import xps_autofit.automation.model_selection as ms
from xps_autofit.automation.batch_fitting import RunOptions, run_batch
from xps_autofit.automation.model_selection import Candidate, select_model, withhold
from xps_autofit.automation.series import composition_series, sample_labels, series_origin_columns
from xps_autofit.cli import _print_report
from xps_autofit.core.constraints import Violation
from xps_autofit.core.preprocessing import CHARGE_WITHHELD, charge_correct, withheld_charge
from xps_autofit.core.quantification import (
    NOT_CALCULABLE,
    WITHHELD,
    atomic_percent,
    atomic_percent_samples,
)
from xps_autofit.export.plots import plot_series
from xps_autofit.export.project import load_project
from xps_autofit.export.report import composition_rows
from xps_autofit.readers.vamas_reader import write_vamas
from xps_autofit.recipes import load_recipe
from xps_autofit.synthetic import p3ht_c1s, p3ht_s2p, synthesize


def narrow_recipe():
    """P3HT recipe whose C 1s width limit is below the true widths: every width ends on
    the limit and the fit has no covariance."""
    recipe = load_recipe("p3ht")
    region = recipe.region("C 1s")
    region.constraints = replace(region.constraints, fwhm_g=(0.4, 0.8))
    return recipe


@pytest.fixture(scope="module")
def c1s():
    return synthesize(p3ht_c1s(), seed=1)[0]


@pytest.fixture(scope="module")
def held(c1s):
    return select_model(c1s, narrow_recipe().region("C 1s"), fixed_n=4, n_starts=1)


def test_no_standard_errors_is_withheld(held):
    result = held.best.result
    assert not result.stats.errorbars and held.best.physical_ok
    assert held.status == "withheld"
    assert result.areas_without_errors() == [c.label for c in result.majors()]
    # the reason comes first: the app's log and Diagnostics tab show the first notes only
    assert held.notes[0].startswith("withheld: no standard error for the area of ")
    assert all(label in held.notes[0] for label in result.areas_without_errors())
    assert "C-O: fwhm_g 0.800" in held.notes[1]
    assert held.to_dict()["status"] == "withheld"


def test_only_status_and_notes_change(c1s, held, monkeypatch):
    monkeypatch.setattr(ms, "withhold", lambda best, status: (status, []))
    before = select_model(c1s, narrow_recipe().region("C 1s"), fixed_n=4, n_starts=1)
    assert before.status == "ok"
    old, new = before.to_dict(include_arrays=True), held.to_dict(include_arrays=True)
    assert old.pop("status") != new.pop("status")
    assert new.pop("notes")[2:] == old.pop("notes")
    assert repr(old) == repr(new)


def test_standard_errors_leave_the_status_alone(c1s, c1s_region):
    sel = select_model(c1s, c1s_region, fixed_n=4, n_starts=1)
    assert sel.best.result.stats.errorbars and sel.best.result.areas_without_errors() == []
    assert sel.status == "ok" and not any("standard error" in n for n in sel.notes)


@pytest.mark.parametrize(
    ("before", "after"),
    [("ok", "withheld"), ("ambiguous", "withheld"), ("needs_review", "needs_review")],
)
def test_which_statuses_are_replaced(held, before, after):
    status, notes = withhold(held.best, before)
    assert status == after
    assert "no standard error for the area of" in notes[0]
    assert notes[0].startswith("withheld") == (after == "withheld")


def test_one_missing_area_error_is_enough(c1s, c1s_region):
    best = select_model(c1s, c1s_region, fixed_n=4, n_starts=1).best
    first, *others = best.result.components
    partial = replace(best.result, components=[replace(first, area_err=None), *others])
    cand = Candidate(4, partial, [], [], "aicc", best.criterion_value)
    assert partial.areas_without_errors() == [first.label]
    assert withhold(cand, "ok")[0] == "withheld"


def test_failed_physics_stays_needs_review(c1s, monkeypatch):
    fail = [Violation("too_close", "too close")]
    monkeypatch.setattr(ms, "check_physical", lambda *a, **k: (fail, []))
    sel = select_model(c1s, narrow_recipe().region("C 1s"), fixed_n=4, n_starts=1)
    assert sel.status == "needs_review"
    assert sel.notes[0].startswith("no standard error for the area of ")


def test_batch_and_command_line_show_it(c1s, tmp_path, capsys):
    spectrum = c1s.copy()
    spectrum.metadata.update({"species": "C", "transition": "1s"})
    path = write_vamas(tmp_path / "s.vms", [spectrum])
    out = tmp_path / "out"
    options = RunOptions(out, formats=("json", "csv"), fixed_n=4, n_starts=1)
    batch = run_batch([path], narrow_recipe(), options)
    region = batch.files[0].regions[0]
    assert region.status == "withheld" and batch.n_ok == 0
    assert region.n_components == 4 and region.outputs  # the values are still written
    for table in ("summary_regions.csv", "summary_components.csv"):
        assert set(pd.read_csv(out / table)["status"]) == {"withheld"}
    _print_report(batch)
    text = capsys.readouterr().out
    assert "[    withheld] C 1s" in text
    assert "note: withheld: no standard error for the area of" in text


# ------------------------------------------------------------------ composition
AREAS = [("C 1s", "C", "1s", 3000.0, 1.0), ("S 2p", "S", "2p", 1677.0, 1.677)]


def test_composition_with_a_withheld_area():
    plain, held = atomic_percent(AREAS), atomic_percent(AREAS, withheld=["C 1s"])
    assert plain.status == "OK" and plain.calculated
    assert held.status == WITHHELD and held.calculated
    # the shares are the same; the mark and the reason are added
    assert [e.atomic_percent for e in held.entries] == [e.atomic_percent for e in plain.entries]
    assert [e.withheld for e in held.entries] == [True, False]
    assert held.note == "area without standard error: C 1s; " + plain.note
    assert composition_rows(held) == composition_rows(plain)
    # a missing sensitivity factor remains the more serious finding
    no_rsf = [AREAS[0], ("Bi 4f", "Bi", "4f", 5.0, None)]
    assert atomic_percent(no_rsf, withheld=["C 1s"]).status == NOT_CALCULABLE


def test_bootstrap_does_not_lift_the_mark():
    """Replicates still give intervals, but how well they cover such fits is untested."""
    held = atomic_percent(AREAS, withheld=["S 2p"])
    rng = np.random.default_rng(0)
    samples = {"C 1s": rng.normal(3000, 30, 50), "S 2p": rng.normal(1677, 30, 50)}
    assert atomic_percent_samples(held, samples) == 50
    assert held.entries[0].atomic_percent_std is not None and held.status == WITHHELD


def test_series_keeps_and_names_withheld_samples(tmp_path):
    clean = [("a1", atomic_percent(AREAS)), ("a2", atomic_percent(AREAS))]
    mixed = [clean[0], ("a2", atomic_percent(AREAS, withheld=["C 1s"])), ("a3", None)]
    frame = composition_series(mixed)
    assert list(frame["status"]) == ["OK", WITHHELD, "no fit"]
    assert frame.loc[1, "C at%"] == frame.loc[0, "C at%"]
    assert sample_labels(frame) == ["a1", "a2\n(withheld)", "a3"]
    fig = plot_series(frame)
    assert [t.get_text() for t in fig.axes[0].get_xticklabels()] == sample_labels(frame)
    columns = series_origin_columns(frame)
    assert columns[-1].long_name == "Status" and columns[-1].values[1] == WITHHELD
    # nothing is added to a series without withheld samples
    assert series_origin_columns(composition_series(clean))[-1].long_name == "Sample"


def test_batch_composition_uses_the_mark(c1s, tmp_path, capsys):
    s2p = synthesize(p3ht_s2p(True), seed=12)[0]
    carbon = c1s.copy()
    carbon.metadata.update({"species": "C", "transition": "1s"})
    s2p.metadata.update({"species": "S", "transition": "2p"})
    paths = [write_vamas(tmp_path / f"{name}.vms", [carbon, s2p]) for name in ("a1", "a2")]

    def run(recipe, folder):
        options = RunOptions(tmp_path / folder, formats=("csv", "png", "report"), n_starts=1)
        return run_batch(paths, recipe, options)

    held = run(narrow_recipe(), "held")
    assert [r.status for r in held.files[0].regions] == ["withheld", "ok"]
    assert [f.quantification.status for f in held.files] == [WITHHELD] * 2
    table = pd.read_csv(tmp_path / "held" / "summary_quantification.csv")
    assert set(table["status"]) == {WITHHELD}
    assert table["note"].str.startswith("area without standard error: C 1s; ").all()
    assert np.allclose(table.groupby("file")["atomic_percent"].sum(), 100.0)
    # withheld samples still make a series
    series = pd.read_csv(tmp_path / "held" / "summary_series.csv")
    assert list(series["status"]) == [WITHHELD] * 2
    assert (tmp_path / "held" / "composition_series.png").exists()
    _print_report(held)
    text = capsys.readouterr().out
    assert "quantification: WITHHELD (area without standard error: C 1s;" in text
    assert text.count("(area without standard error)") == 2  # C 1s of each file, not S 2p

    free = run(load_recipe("p3ht"), "free")
    assert [f.quantification.status for f in free.files] == ["OK"] * 2


# ------------------------------------------------------------------ charge correction
def test_charge_correction_record_carries_the_mark(c1s):
    plain, _ = charge_correct(c1s, 285.1, 284.8, "C 1s C-C")
    held, _ = charge_correct(c1s, 285.1, 284.8, "C 1s C-C", withheld=True)
    assert np.array_equal(plain.energy, held.energy), "the shift itself is the same"
    reason = "charge correction: C 1s C-C 285.100 -> 284.800 eV"
    assert plain.history[-1]["reason"] == reason and withheld_charge(plain.history) is None
    assert withheld_charge(held.history) == f"{reason}; {CHARGE_WITHHELD}"
    # other shifts do not hide it; a later correction with a standard error replaces it
    assert withheld_charge(held.shift(0.1, "manual").history) is not None
    assert withheld_charge(charge_correct(held, 284.9, 284.8, "C 1s")[0].history) is None


def test_batch_marks_a_withheld_charge_reference(c1s, tmp_path, capsys):
    s2p = synthesize(p3ht_s2p(True), seed=12)[0]
    s2p.metadata.update({"species": "S", "transition": "2p"})
    carbon = c1s.copy()
    carbon.metadata.update({"species": "C", "transition": "1s"})
    path = write_vamas(tmp_path / "a1.vms", [carbon, s2p])

    def run(recipe, folder, **kwargs):
        options = RunOptions(tmp_path / folder, formats=("csv", "json"), n_starts=1, **kwargs)
        batch = run_batch([path], recipe, options)
        project = load_project(tmp_path / folder / "a1__S_2p.json")
        table = pd.read_csv(tmp_path / folder / "summary_regions.csv")
        return batch, project, table

    held, project, table = run(narrow_recipe(), "held")
    file = held.files[0]
    assert file.charge_shift_eV is not None and file.charge_shift_status == "withheld"
    # S 2p itself is fitted normally; its energies still depend on the reference
    assert [r.status for r in file.regions] == ["withheld", "ok"]
    assert list(table["charge_shift_status"]) == ["withheld"] * 2
    assert project["charge_shift_status"] == "withheld"
    assert withheld_charge(project["original_spectrum"]["history"])
    _print_report(held)
    text = capsys.readouterr().out
    assert f"! charge correction {CHARGE_WITHHELD}" in text
    assert "! at the limit of the allowed range in the reference fit: " in text

    free, project, table = run(load_recipe("p3ht"), "free")
    assert free.files[0].charge_shift_status == "ok"
    assert list(table["charge_shift_status"]) == ["ok"] * 2
    assert withheld_charge(project["original_spectrum"]["history"]) is None
    assert not any("standard error" in m for m in free.files[0].messages)

    off, _project, table = run(narrow_recipe(), "off", charge_correct=False)
    assert off.files[0].charge_shift_status is None and table["charge_shift_status"].isna().all()
