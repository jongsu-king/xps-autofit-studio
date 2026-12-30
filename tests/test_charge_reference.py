"""Which line the charge correction uses, on charged samples in particular."""

from __future__ import annotations

import pandas as pd
import pytest

from xps_autofit.automation.batch_fitting import RunOptions, run_batch
from xps_autofit.automation.charge_reference import pick_reference
from xps_autofit.cli import _print_report
from xps_autofit.core.fitting import Component
from xps_autofit.core.preprocessing import CHARGE_REVIEW, charge_issue, marked_charge
from xps_autofit.readers.vamas_reader import write_vamas
from xps_autofit.recipes import load_recipe
from xps_autofit.synthetic import p3ht_c1s, p3ht_s2p, synthesize

NAME, VALUE = "C-C/C-H", 284.8


def lines(*items, shift=0.0):
    return [
        Component(label, "voigt", False, label, area, center + shift, 1.0, 1.0)
        for label, center, area in items
    ]


@pytest.fixture(scope="module")
def region():
    return load_recipe("p3ht").region("C 1s")


def test_the_named_line_is_used_when_the_recipe_explains_the_largest(region):
    normal = lines((NAME, 284.9, 50.0), ("C-S/C-N", 285.7, 15.0), ("C 1s #1", 283.9, 5.0))
    assert pick_reference(normal, region, NAME, VALUE) == (normal[0], "")
    # the largest line may be another one of the recipe
    oxidised = lines((NAME, 284.9, 20.0), ("C-O", 286.5, 60.0))
    assert pick_reference(oxidised, region, NAME, VALUE) == (oxidised[0], "")
    assert pick_reference([], region, NAME, VALUE) == (None, "")


def test_a_neighbour_that_took_the_name_is_not_used(region):
    """A fit of a sample charged by -0.5 eV: C-C at 284.31 eV has no name, and C-S at
    285.11 eV lies in the C-C window."""
    charged = lines(
        (NAME, 285.11, 13241),
        ("C 1s #1", 284.31, 50820),
        ("C=O", 288.3, 2066),
        ("C-O", 285.93, 5897),
    )
    comp, doubt = pick_reference(charged, region, NAME, VALUE)
    assert comp is charged[1]
    assert "C-C/C-H at 285.11 eV leaves part" in doubt and "the line at 284.31 eV" in doubt


def test_the_name_on_the_largest_line_is_checked_too(region):
    """Oxidised sample charged by -1.5 eV: C-O took the name and is the largest line."""
    charged = lines((NAME, 284.91, 28820), ("C 1s #1", 283.39, 23626), ("C 1s #2", 287.3, 7949))
    comp, doubt = pick_reference(charged, region, NAME, VALUE)
    assert comp is charged[1] and "fits the recipe best" in doubt


def test_a_small_line_with_the_name_is_doubted(region):
    """Measured PVP moved by +0.3 eV: a shoulder in the C-C window of a line at 285.23 eV.
    A small line without the name is never proposed."""
    fit = lines(("C-S/C-N", 285.23, 23659), ("C=O", 287.47, 4160), (NAME, 284.55, 1935))
    comp, doubt = pick_reference(fit, region, NAME, VALUE)
    assert comp is fit[2] and "only 7% of the area" in doubt
    fit = lines(("C 1s #1", 283.93, 23194), ("C-O", 286.17, 4198), ("C 1s #2", 283.25, 1764))
    assert pick_reference(fit, region, NAME, VALUE)[0] is fit[0]


def test_without_the_named_line_the_pattern_decides(region):
    """The largest line is not always the reference: here it is C-O, charged by +1 eV."""
    charged = lines(("C-O", 285.8, 20.0), ("C 1s #1", 287.4, 60.0), ("O-C=O", 289.8, 9.0))
    comp, doubt = pick_reference(charged, region, NAME, VALUE)
    assert comp is charged[0] and doubt.startswith("no line in the window of C-C/C-H")


def test_nothing_to_compare_with_keeps_the_simple_choice(region):
    two = lines(("a", 284.0, 60.0), ("b", 284.9, 20.0))
    assert pick_reference(two, region, None, VALUE) == (two[0], "")
    assert pick_reference(two, region, "b", VALUE) == (two[1], ""), "not a line of the recipe"


def test_issue_of_a_reference():
    assert charge_issue(0.01) == ""
    assert charge_issue(None).startswith("withheld")
    assert charge_issue(None, "why") == charge_issue(0.01, "why") == "needs review: why"


@pytest.mark.parametrize("shift, status", [(-0.7, "needs_review"), (0.2, "ok")])
def test_batch_on_a_charged_sample(tmp_path, capsys, shift, status):
    spectra = []
    for spec, species, line in ((p3ht_c1s(), "C", "1s"), (p3ht_s2p(True), "S", "2p")):
        spectrum = synthesize(spec, seed=11)[0].shift(shift, "charging")
        spectrum.metadata.update({"species": species, "transition": line})
        spectra.append(spectrum)
    path = write_vamas(tmp_path / "charged.vms", spectra)
    options = RunOptions(tmp_path / "out", formats=("csv", "report"), n_starts=2)
    batch = run_batch([path], load_recipe("p3ht"), options)
    file = batch.files[0]
    assert file.charge_shift_eV == pytest.approx(-shift, abs=0.1)
    assert file.charge_shift_status == status
    table = pd.read_csv(tmp_path / "out" / "summary_regions.csv")
    assert set(table["charge_shift_status"]) == {status}
    s2p = next(r for r in file.regions if r.region == "S 2p")
    main = max(s2p.selection.best.result.majors(), key=lambda c: c.area)
    assert main.center == pytest.approx(164.0, abs=0.1) and main.label == "thiophene C-S-C"
    _print_report(batch)
    marked = f"! charge correction {CHARGE_REVIEW}" in capsys.readouterr().out
    assert marked is (status == "needs_review")


def test_mark_of_a_doubtful_line():
    entry = {"step": "shift", "reason": "charge correction: x 1 -> 2 eV; needs review: why"}
    assert marked_charge([entry]) == entry["reason"]
    assert marked_charge([{"step": "shift", "reason": "charge correction: x 1 -> 2 eV"}]) is None
