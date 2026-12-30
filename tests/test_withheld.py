"""Results without standard errors are reported as ``withheld``, not as ``ok``."""

from __future__ import annotations

from dataclasses import replace

import pandas as pd
import pytest

import xps_autofit.automation.model_selection as ms
from xps_autofit.automation.batch_fitting import RunOptions, run_batch
from xps_autofit.automation.model_selection import Candidate, select_model, withhold
from xps_autofit.cli import _print_report
from xps_autofit.core.constraints import Violation
from xps_autofit.readers.vamas_reader import write_vamas
from xps_autofit.recipes import load_recipe
from xps_autofit.synthetic import p3ht_c1s, synthesize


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
    assert held.best.without_errors == [c.label for c in result.majors()]
    # the reason comes first: the app's log and Diagnostics tab show the first notes only
    assert held.notes[0].startswith("withheld: no standard error for the area of ")
    assert all(label in held.notes[0] for label in held.best.without_errors)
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
    assert sel.best.result.stats.errorbars and sel.best.without_errors == []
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
    assert withhold(cand, "ok")[0] == "withheld" and cand.without_errors == [first.label]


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
