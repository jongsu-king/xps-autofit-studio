"""REELS band gap from the onset of the loss spectrum."""

from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pytest

from xps_autofit.automation.band_offset import BandOffsetError, kraut_offset, parse_value
from xps_autofit.automation.reels import REELSError, find_reels
from xps_autofit.cli import main
from xps_autofit.core.spectrum import Spectrum
from xps_autofit.synthetic import synthesize_reels


def _csv(path: Path, spec: Spectrum, header: str = "Kinetic Energy (eV),Counts") -> Path:
    rows = [f"{a:.4f},{int(b)}" for a, b in zip(spec.energy, spec.intensity)]
    path.write_text(header + "\n" + "\n".join(rows) + "\n", encoding="utf-8")
    return path


@pytest.mark.parametrize("gap", [1.8, 2.1, 3.3, 5.0])
def test_band_gap_of_a_linear_onset(gap):
    # an onset that starts linearly (n = 1) under a 0.6 eV elastic peak: the linear
    # extrapolation reads 0.1-0.2 eV low (the onset bends over), the threshold fit closer
    spec, truth = synthesize_reels(gap, 1.0, seed=4, elastic_fwhm=0.6)
    res = find_reels(spec)
    assert -0.25 < res.band_gap - gap < -0.05
    assert res.band_gap_err is not None and res.band_gap_err < 0.1
    assert res.threshold is not None
    assert abs(res.threshold.band_gap - gap) < 0.15
    assert 0.5 < res.threshold.exponent < 0.8
    assert res.background == "mirror" and res.notes == []
    assert res.elastic_fwhm == pytest.approx(0.6, abs=0.03)
    assert res.primary_energy == pytest.approx(truth["primary_energy"], abs=0.01)
    assert res.loss_maximum == pytest.approx(21.7, abs=1.0)
    # the line starts on the first grid point at least 0.3 eV above the gap
    assert 0.0 <= res.edge.lo - (res.band_gap + 0.3) < 0.051
    d = res.to_dict()
    assert d["band_gap_eV"] == res.band_gap and d["onset_exponent"] == res.threshold.exponent
    json.dumps(d)  # serialisable
    assert res.describe()[0].startswith(f"band gap {res.band_gap:.3f}")


def test_axes_give_the_same_gap():
    spec, _ = synthesize_reels(3.3, 1.0, seed=2, elastic_fwhm=0.6)
    on_kinetic = find_reels(spec)
    # a reader's kinetic-to-binding conversion (Al K-alpha assumed) and an energy-loss axis
    on_binding = find_reels(spec.to_binding(1486.6))
    loss = Spectrum(1000.0 - spec.energy, spec.intensity, intensity_unit="counts")
    on_loss = find_reels(loss)
    assert on_binding.band_gap == pytest.approx(on_kinetic.band_gap, abs=1e-6)
    assert on_loss.band_gap == pytest.approx(on_kinetic.band_gap, abs=1e-6)
    assert on_binding.primary_energy == pytest.approx(1000.0, abs=0.01)
    assert on_loss.primary_energy is None
    # arbitrary units: no counting statistics, the noise is estimated
    arb = Spectrum(spec.energy, spec.intensity / 7.0, axis="kinetic", intensity_unit="arbitrary")
    res = find_reels(arb)
    assert abs(res.band_gap - on_kinetic.band_gap) < 0.05 and res.band_gap_err is not None


def test_backgrounds_windows_and_notes():
    spec, _ = synthesize_reels(3.3, 1.0, seed=2, elastic_fwhm=0.6)
    # a gain side shorter than two elastic widths: no subtraction, no threshold fit
    short, _ = synthesize_reels(3.3, 1.0, seed=2, elastic_fwhm=0.6, lo=-1.0)
    res = find_reels(short)
    assert res.background == "none" and res.threshold is None
    assert abs(res.band_gap - 3.3) < 0.3
    assert any("not subtracted" in n for n in res.notes)
    assert any("no threshold fit" in n for n in res.notes)
    with pytest.raises(REELSError, match="gain side reaches"):
        find_reels(short, background="mirror")
    # fixed windows
    fixed = find_reels(spec, onset_window=(3.5, 4.5), baseline_window=(1.5, 3.0))
    assert 3.5 <= fixed.edge.lo < 3.55 and 4.45 < fixed.edge.hi <= 4.5
    assert (fixed.baseline.lo, fixed.baseline.hi) == (1.5, 3.0)
    assert fixed.window_spread is None and abs(fixed.band_gap - 3.3) < 0.3
    assert find_reels(spec, threshold=False).threshold is None
    # a curved (square-root) onset: the two readings differ and that is noted
    curved, _ = synthesize_reels(3.3, 0.5, seed=1, elastic_fwhm=0.6)
    res = find_reels(curved)
    assert res.threshold is not None and abs(res.threshold.band_gap - 3.3) < 0.1
    assert res.band_gap < 3.0 and any("onset is curved" in n for n in res.notes)
    # a gap within the elastic peak's reach
    small, _ = synthesize_reels(1.0, 1.0, seed=2, elastic_fwhm=0.8)
    assert any("resolution limit" in n for n in find_reels(small).notes)
    # an asymmetric elastic peak is noted
    x = spec.energy
    skew = spec.intensity + 6e4 * np.exp(-0.5 * ((x - 999.55) / 0.3) ** 2)
    assert any("asymmetric" in n for n in find_reels(Spectrum(x, skew, axis="kinetic")).notes)


def test_reels_errors():
    spec, _ = synthesize_reels(3.3, 1.0, seed=2, elastic_fwhm=0.6)
    with pytest.raises(REELSError, match="background must be"):
        find_reels(spec, background="linear")
    with pytest.raises(REELSError, match="onset_offset"):
        find_reels(spec, onset_offset=-0.1)
    with pytest.raises(REELSError, match="no complete elastic peak"):
        find_reels(spec.crop(990.0, 1000.1))  # cut at the elastic peak
    with pytest.raises(REELSError, match="too few"):
        find_reels(spec.crop(999.0, 1001.0))
    # an elastic peak and nothing after it
    x = spec.energy
    rng = np.random.default_rng(0)
    bare = 20 + 1e5 * np.exp(-4 * np.log(2) * ((x - 1000.0) / 0.6) ** 2)
    with pytest.raises(REELSError, match="no loss onset"):
        find_reels(Spectrum(x, rng.poisson(bare).astype(float), axis="kinetic"))


def test_reels_command_line_and_kraut_gap(tmp_path, capsys):
    spec, _ = synthesize_reels(2.1, 1.0, seed=5, elastic_fwhm=0.6, name="Cu2O REELS")
    f = _csv(tmp_path / "cu2o_reels.csv", spec)
    assert main(["reels", str(f), "--plot", str(tmp_path / "fig")]) == 0
    out = capsys.readouterr().out
    gap = float(re.search(r"band gap (\d+\.\d+)", out).group(1))
    assert abs(gap - 2.1) < 0.25 and "threshold fit" in out and "beam 1000.0 eV" in out
    assert (tmp_path / "fig" / "cu2o_reels_reels.png").stat().st_size > 10_000
    assert main(["reels", str(f), "--json", "--no-threshold"]) == 0
    text = capsys.readouterr().out
    data = json.loads(text)
    assert data[0]["band_gap_fit_eV"] is None and data[0]["background"] == "mirror"
    gap_json = tmp_path / "cu2o_reels.json"
    gap_json.write_text(text, encoding="utf-8")
    # the gap for Kraut's conduction-band offset
    value = parse_value(str(gap_json), "gap")
    assert value.value == data[0]["band_gap_eV"] and value.source.startswith("cu2o_reels.json")
    offset = kraut_offset(932.4, 0.4, 1021.9, 2.6, 932.55, 1021.75, a_gap=str(gap_json), b_gap=3.3)
    assert offset.conduction_offset == pytest.approx(
        offset.valence_offset + value.value - 3.3, abs=1e-9
    )
    two = tmp_path / "two.json"
    two.write_text(json.dumps([data[0], {**data[0], "spectrum": "other"}]), encoding="utf-8")
    with pytest.raises(BandOffsetError, match="several band gaps"):
        parse_value(str(two), "gap")
    assert parse_value(f"{two}:other", "gap").value == data[0]["band_gap_eV"]
    with pytest.raises(BandOffsetError, match="neither a number nor a reels JSON"):
        parse_value("wide", "gap")
    args = [
        "band-offset",
        "--a-core", "932.40", "--a-vbm", "0.40", "--b-core", "1021.90", "--b-vbm", "2.60",
        "--interface-a-core", "932.55", "--interface-b-core", "1021.75",
        "--a-gap", str(gap_json), "--b-gap", "3.3", "--json",
    ]  # fmt: skip
    assert main(args) == 0
    assert json.loads(capsys.readouterr().out)["a"]["gap"]["source"].startswith("cu2o_reels")
    flat = _csv(tmp_path / "flat.csv", Spectrum(spec.energy, np.full_like(spec.energy, 9.0)))
    assert main(["reels", str(flat)]) == 1


def test_reels_region_in_a_batch(tmp_path):
    import pandas as pd

    from xps_autofit.automation.batch_fitting import RunOptions, run_batch
    from xps_autofit.core.region import RegionSpec
    from xps_autofit.recipes import recipe_from_dict

    data = tmp_path / "reels"
    data.mkdir()
    gaps = {"film_1": 2.1, "film_2": 3.3}
    for i, (stem, gap) in enumerate(gaps.items(), start=1):
        spec, _ = synthesize_reels(gap, 1.0, seed=i, elastic_fwhm=0.6)
        _csv(data / f"{stem}.csv", spec)
    _csv(data / "film_flat.csv", Spectrum(spec.energy, np.full_like(spec.energy, 30.0)))
    recipe = recipe_from_dict(
        {
            "name": "reels_films",
            "regions": [
                {
                    "name": "REELS",
                    "fit": False,
                    "report": "reels",
                    "notes": "1 keV beam",
                }
            ],
        }
    )
    region = recipe.region("REELS")
    d = region.to_dict()
    assert d["reels_background"] == "auto" and "ups_photon_energy" not in d
    assert RegionSpec.from_dict(d) == region
    out = tmp_path / "out"
    run_batch([data], recipe, RunOptions(out, formats=("csv", "png", "report")))
    rows = pd.read_csv(out / "summary_regions.csv").set_index("sample")
    for stem, gap in gaps.items():
        assert rows.loc[stem, "status"] == "reported"
        assert abs(rows.loc[stem, "reels_band_gap_eV"] - gap) < 0.25
        assert abs(rows.loc[stem, "reels_band_gap_fit_eV"] - gap) < 0.15
        assert rows.loc[stem, "reels_background"] == "mirror"
        assert (out / f"{stem}__REELS_reels.png").exists()
        raw = (out / f"{stem}_report.pdf").read_bytes()
        assert raw.count(b"/Type /Page") - raw.count(b"/Type /Pages") == 2
    assert rows.loc["film_flat", "status"] == "failed"
    assert "no band gap" in rows.loc["film_flat", "messages"]
    for bad in ({"report": "reels"}, {"report": "reels", "fit": False, "reels_background": "x"}):
        with pytest.raises(ValueError):
            RegionSpec.from_dict({"name": "REELS", **bad})
