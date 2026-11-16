"""UPS work function / ionization energy and Kraut band offsets."""

from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pytest

from xps_autofit.automation.band_offset import (
    BandOffsetError,
    Value,
    kraut_offset,
    parse_value,
)
from xps_autofit.automation.edges import EdgeError, fit_rising_edge
from xps_autofit.automation.ups import HE_I_EV, UPSError, find_ups
from xps_autofit.automation.valence_band import find_vb_edge
from xps_autofit.cli import main
from xps_autofit.core.spectrum import Spectrum
from xps_autofit.synthetic import synthesize_ups, synthesize_valence_band


def _csv(path: Path, spec: Spectrum, header: str = "Binding Energy (eV),Counts") -> Path:
    rows = [f"{a:.4f},{int(b)}" for a, b in zip(spec.energy, spec.intensity)]
    path.write_text(header + "\n" + "\n".join(rows) + "\n", encoding="utf-8")
    return path


def test_mirrored_edge_reads_the_same_edge():
    spec, _ = synthesize_valence_band(vbm=1.5, seed=2)
    x, y = spec.energy, spec.intensity
    direct = find_vb_edge(spec)
    # the same spectrum on a reversed axis: the edge now falls to the baseline
    mirrored = fit_rising_edge(-x[::-1], y[::-1], np.sqrt(y[::-1]), mirror=True, what="VBM")
    assert mirrored.position == pytest.approx(-direct.vbm, abs=1e-9)
    assert mirrored.err == pytest.approx(direct.vbm_err, rel=1e-9)
    assert mirrored.maximum == pytest.approx(-direct.band_maximum, abs=1e-9)
    assert mirrored.edge.slope == pytest.approx(-direct.edge.slope)
    assert mirrored.edge(-2.0) == pytest.approx(direct.edge(2.0))
    assert (mirrored.baseline.lo, mirrored.baseline.hi) == pytest.approx(
        (-direct.baseline.hi, -direct.baseline.lo)
    )
    with pytest.raises(EdgeError, match="ends on the edge"):
        fit_rising_edge(-x[::-1][:200], y[::-1][:200], None, mirror=True)  # BE > 2


@pytest.mark.parametrize("wf", [3.8, 4.4, 5.1])
def test_work_function_and_ionization_energy(wf):
    for seed in (1, 2, 3):
        spec, truth = synthesize_ups(work_function=wf, vbm=0.8, seed=seed, resolution_fwhm=0.1)
        res = find_ups(spec)
        assert res.photon_energy == HE_I_EV
        # linear extrapolation reads the work function about R/3 low (docstring)
        assert -0.05 < res.work_function - wf < 0.0
        assert res.cutoff_err is not None and res.cutoff_err < 0.02
        assert res.inflection < res.cutoff < res.edge.hi + 0.5
        assert res.valence is not None
        assert res.valence.vbm == pytest.approx(0.8, abs=0.04)
        assert res.ionization_energy == pytest.approx(truth["ionization_energy"], abs=0.06)
        assert res.ionization_energy_err is not None
        assert not res.notes
        d = res.to_dict()
        assert d["work_function_eV"] == res.work_function
        assert d["ionization_energy_eV"] == res.ionization_energy
        assert d["valence"]["vbm_eV"] == res.valence.vbm


def test_resolution_moves_the_cutoff():
    lows = []
    for seed in (1, 2, 3):
        spec, _ = synthesize_ups(work_function=4.4, seed=seed, resolution_fwhm=0.3)
        lows.append(4.4 - find_ups(spec).work_function)
    assert all(0.06 < d < 0.15 for d in lows)


def test_coarse_steps_widen_the_cutoff_window():
    for seed in (1, 2, 3):
        spec, _ = synthesize_ups(work_function=4.4, seed=seed, step=0.05)
        res = find_ups(spec)
        assert any("widened to 0.1-0.9" in n for n in res.notes)
        assert -0.06 < res.work_function - 4.4 < 0.0
    spec, _ = synthesize_ups(work_function=4.4, seed=1, step=0.1, resolution_fwhm=0.02)
    with pytest.raises(UPSError, match="too coarse"):
        find_ups(spec)


def test_axes_references_and_notes():
    spec, truth = synthesize_ups(work_function=4.6, vbm=1.0, seed=4)
    ref = find_ups(spec)
    # a sample biased by -5 V and an axis that puts the Fermi edge at -5 eV
    shifted = Spectrum(spec.energy - 5.0, spec.intensity, name="biased")
    res = find_ups(shifted, fermi_level=-5.0, photon_energy=HE_I_EV)
    assert res.work_function == pytest.approx(ref.work_function, abs=1e-9)
    assert res.to_dict()["fermi_level_eV"] == -5.0
    # a kinetic-energy spectrum with the Fermi edge measured at 26.218 eV
    ke = Spectrum(26.218 - spec.energy, spec.intensity, axis="kinetic", name="kinetic")
    res = find_ups(ke, fermi_level=26.218, photon_energy=HE_I_EV)
    assert res.work_function == pytest.approx(ref.work_function, abs=1e-6)
    assert res.spectrum is not None and res.spectrum.axis == "binding"
    # without a photon energy He I is assumed and said
    bare = Spectrum(spec.energy, spec.intensity)
    res = find_ups(bare)
    assert res.photon_energy == HE_I_EV and any("He I" in n for n in res.notes)
    # a wrong photon energy gives an implausible work function and a note
    res = find_ups(spec, photon_energy=40.814)
    assert any("outside" in n for n in res.notes)
    # the valence edge can be skipped; a metal's edge sits at the Fermi level
    res = find_ups(spec, valence=False)
    assert res.valence is None and res.ionization_energy is None
    metal, _ = synthesize_ups(work_function=5.1, vbm=0.0, seed=5)
    res = find_ups(metal)
    assert any("metallic" in n for n in res.notes)


def test_ups_errors():
    spec, truth = synthesize_ups(work_function=4.4, seed=1)
    with pytest.raises(UPSError, match="ends on the edge"):
        find_ups(spec.crop(-2.0, truth["cutoff"] - 0.05))  # cut off before the baseline
    with pytest.raises(UPSError):
        find_ups(Spectrum(spec.energy, np.full_like(spec.energy, 50.0)))
    res = find_ups(spec, valence_range=(-2.0, -1.8))
    assert res.valence is None and any("too few" in n for n in res.notes)


def test_ups_command_line(tmp_path, capsys):
    spec, truth = synthesize_ups(work_function=4.4, vbm=0.8, seed=6)
    f = _csv(tmp_path / "p3ht_ups.csv", spec)
    assert main(["ups", str(f), "--plot", str(tmp_path / "fig")]) == 0
    out = capsys.readouterr().out
    wf = float(re.search(r"work function (\d+\.\d+)", out).group(1))
    assert wf == pytest.approx(4.4, abs=0.05)
    assert "ionization energy" in out and "He I" not in out  # the reader got He I
    assert (tmp_path / "fig" / "p3ht_ups_ups.png").stat().st_size > 10_000
    assert main(["ups", str(f), "--json", "--no-valence"]) == 0
    data = json.loads(capsys.readouterr().out)
    assert data[0]["ionization_energy_eV"] is None
    assert data[0]["photon_energy_eV"] == HE_I_EV
    flat = _csv(tmp_path / "flat.csv", Spectrum(spec.energy, np.full_like(spec.energy, 9.0)))
    assert main(["ups", str(flat)]) == 1


def test_kraut_offsets_and_alignment():
    # Cu2O on ZnO with literature-like numbers: Cu2O's VBM 2.2 eV above ZnO's
    res = kraut_offset(
        "932.40+-0.02",
        "0.30±0.03",
        "1021.90,0.02",
        Value(2.90, 0.03),
        932.60,
        "1021.70+-0.02",
        a_gap=2.1,
        b_gap="3.3+-0.1",
        a_name="Cu2O",
        b_name="ZnO",
    )
    assert res.a.distance == pytest.approx(932.10)
    assert res.core_difference == pytest.approx(-89.10)
    assert res.valence_offset == pytest.approx(2.20)
    assert res.valence_offset_err == pytest.approx(np.sqrt(2 * 0.02**2 + 2 * 0.03**2 + 0.02**2))
    assert res.conduction_offset == pytest.approx(1.00)
    assert res.conduction_offset_err == pytest.approx(np.hypot(res.valence_offset_err, 0.1))
    assert res.alignment == "staggered (type II)"
    assert res.interface_vbm == pytest.approx((0.50, 2.70))
    assert any("interface Cu2O core" in n for n in res.notes)  # 932.60 has no error
    text = "\n".join(res.describe())
    assert "lies 2.200 eV above" in text and "staggered" in text
    d = res.to_dict()
    assert d["valence_offset_eV"] == res.valence_offset and d["method"] == "Kraut"
    # the other alignments
    straddling = kraut_offset(100.0, 1.0, 200.0, 1.5, 100.0, 198.5, a_gap=3.0, b_gap=1.0)
    assert straddling.valence_offset == pytest.approx(-1.0)
    assert straddling.alignment == "straddling (type I)"
    broken = kraut_offset(100.0, 1.0, 200.0, 1.0, 100.0, 197.0, a_gap=0.5, b_gap=0.5)
    assert broken.alignment == "broken gap (type III)"
    no_gaps = kraut_offset(100.0, 1.0, 200.0, 1.0, 100.0, 200.0, a_gap=1.0)
    assert no_gaps.conduction_offset is None and no_gaps.alignment is None
    assert any("both band gaps" in n for n in no_gaps.notes)


def test_kraut_inputs(tmp_path):
    assert parse_value("932.4") == Value(932.4)
    assert parse_value("-0.25+/-0.01") == Value(-0.25, 0.01)
    with pytest.raises(BandOffsetError, match="neither"):
        parse_value("Cu 2p")
    with pytest.raises(BandOffsetError, match="neither a number nor a reels JSON"):
        kraut_offset(100, 1, 200, 1, 100, 200, a_gap="wide")
    with pytest.raises(BandOffsetError, match="below the VBM"):
        kraut_offset(1.0, 2.0, 200, 1, 100, 200)
    project = {
        "selection": {
            "best": {
                "fit": {
                    "components": [
                        {"label": "Cu(I)", "center": 932.41, "center_err": 0.004, "area": 9.0},
                        {"label": "Cu(I) (minor)", "center": 952.3, "area": 4.0, "is_minor": True},
                        {"label": "Cu(II)", "center": 934.0, "center_err": 0.03, "area": 2.0},
                    ]
                }
            }
        }
    }
    pj = tmp_path / "cu2o.json"
    pj.write_text(json.dumps(project), encoding="utf-8")
    assert parse_value(str(pj)).value == 932.41  # the largest component
    v = parse_value(f"{pj}:cu(ii)")
    assert (v.value, v.err, v.source) == (934.0, 0.03, "cu2o.json:Cu(II)")
    with pytest.raises(BandOffsetError, match="no component"):
        parse_value(f"{pj}:Cu(0)")
    vbm = tmp_path / "vbm.json"
    vbm.write_text(
        json.dumps(
            [{"spectrum": "a", "vbm_eV": 0.31, "vbm_err": 0.02}, {"spectrum": "b", "vbm_eV": 2.9}]
        ),
        encoding="utf-8",
    )
    assert parse_value(f"{vbm}:a", "vbm") == Value(0.31, 0.02, "vbm.json:a")
    with pytest.raises(BandOffsetError, match="several VBMs"):
        parse_value(str(vbm), "vbm")
    with pytest.raises(BandOffsetError, match="not a project"):
        parse_value(str(vbm))


def test_band_offset_command_line(tmp_path, capsys):
    # VBMs from the vbm command's JSON, core levels from project files
    vb_a, _ = synthesize_valence_band(vbm=0.4, seed=1)
    vb_b, _ = synthesize_valence_band(vbm=2.6, seed=2)
    fa = _csv(tmp_path / "a_vb.csv", vb_a)
    fb = _csv(tmp_path / "b_vb.csv", vb_b)
    for f in (fa, fb):
        assert main(["vbm", str(f), "--json"]) == 0
        f.with_suffix(".json").write_text(capsys.readouterr().out, encoding="utf-8")

    def project(name: str, center: float) -> str:
        p = tmp_path / f"{name}.json"
        comp = {"label": name, "center": center, "center_err": 0.01, "area": 1.0}
        p.write_text(json.dumps({"selection": {"best": {"fit": {"components": [comp]}}}}))
        return str(p)

    args = [
        "band-offset",
        "--a-core", project("A", 932.40),
        "--a-vbm", str(fa.with_suffix(".json")),
        "--b-core", project("B", 1021.90),
        "--b-vbm", str(fb.with_suffix(".json")),
        "--interface-a-core", "932.55+-0.01",
        "--interface-b-core", "1021.75+-0.01",
        "--a-gap", "2.1",
        "--b-gap", "3.3",
        "--a-name", "Cu2O",
        "--b-name", "ZnO",
    ]  # fmt: skip
    assert main([*args, "--plot", str(tmp_path / "band.png")]) == 0
    out = capsys.readouterr().out
    assert "valence-band offset" in out and "staggered" in out
    assert (tmp_path / "band.png").stat().st_size > 10_000
    assert main([*args, "--json"]) == 0
    data = json.loads(capsys.readouterr().out)
    # (932.40 - 0.4) - (1021.90 - 2.6) - (932.55 - 1021.75) = 1.9 with the true VBMs
    assert data["valence_offset_eV"] == pytest.approx(1.9, abs=0.06)
    assert data["a"]["vbm"]["source"].startswith("a_vb.json")
    assert main([*args[:2], "nothing", *args[3:]]) == 1
    assert "neither a number nor a file" in capsys.readouterr().out


def test_ups_region_in_a_batch(tmp_path):
    import pandas as pd

    from xps_autofit.automation.batch_fitting import RunOptions, run_batch
    from xps_autofit.core.region import RegionSpec
    from xps_autofit.recipes import recipe_from_dict

    data = tmp_path / "ups"
    data.mkdir()
    truths = {}
    for i, wf in enumerate((4.2, 4.8), start=1):
        spec, truth = synthesize_ups(work_function=wf, vbm=0.6 + 0.2 * i, seed=i)
        _csv(data / f"film_{i}.csv", spec)
        truths[f"film_{i}"] = truth
    _csv(data / "film_flat.csv", Spectrum(spec.energy, np.full_like(spec.energy, 30.0)))
    recipe = recipe_from_dict(
        {
            "name": "ups_films",
            "regions": [
                {
                    "name": "UPS",
                    "range": [-2.0, 19.0],
                    "fit": False,
                    "report": "ups",
                    "ups_photon_energy": 21.218,
                    "notes": "He I, sample at -5 V, axis referenced to Au",
                }
            ],
        }
    )
    region = recipe.region("UPS")
    d = region.to_dict()
    assert d["ups_photon_energy"] == 21.218 and d["ups_fermi_level"] == 0.0
    assert RegionSpec.from_dict(d) == region
    out = tmp_path / "out"
    batch = run_batch([data], recipe, RunOptions(out, formats=("csv", "png", "report")))
    rows = pd.read_csv(out / "summary_regions.csv").set_index("sample")
    for stem, truth in truths.items():
        assert rows.loc[stem, "status"] == "reported"
        assert abs(rows.loc[stem, "ups_work_function_eV"] - truth["work_function"]) < 0.05
        assert abs(rows.loc[stem, "ups_ionization_energy_eV"] - truth["ionization_energy"]) < 0.06
        assert rows.loc[stem, "ups_photon_energy_eV"] == 21.218
        assert (out / f"{stem}__UPS_ups.png").exists()
        raw = (out / f"{stem}_report.pdf").read_bytes()
        assert raw.count(b"/Type /Page") - raw.count(b"/Type /Pages") == 2
    assert rows.loc["film_flat", "status"] == "failed"
    assert "no secondary-electron cutoff" in rows.loc["film_flat", "messages"]
    reports = {f.sample: f for f in batch.files}
    assert reports["film_1"].regions[0].ups["work_function_eV"] < 4.2
    for bad in ({"report": "ups"}, {"report": "ups", "fit": False, "ups_photon_energy": -1}):
        with pytest.raises(ValueError):
            RegionSpec.from_dict({"name": "UPS", "range": [-2, 19], **bad})
