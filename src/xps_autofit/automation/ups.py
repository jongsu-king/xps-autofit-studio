"""UPS: work function and ionization energy from the secondary-electron cutoff.

On a binding-energy axis referenced to the Fermi level (``E_F = 0``), the spectrum of
the slowest electrons ends at the secondary-electron cutoff ``E_cut``: no electron
leaves the sample with less kinetic energy than the vacuum level allows.  With the
photon energy ``h nu``

* work function ``Phi = h nu - E_cut``;
* ionization energy (semiconductors, organic films) ``IE = h nu - (E_cut - E_VBM)``
  ``= Phi + E_VBM``, with ``E_VBM`` the valence-band maximum (HOMO onset) read from
  the same spectrum.

The cutoff is read like the VBM (:mod:`.edges`): a straight line through the steep
falling edge meets a straight line through the flat baseline beyond the cutoff.  The
inflection point of the edge (steepest descent of the smoothed spectrum) is reported
alongside.  Broadening moves both: on synthetic spectra (Chung-Everhart secondaries,
Gaussian resolution ``R``) the extrapolated cutoff lies about ``R / 3`` beyond the true
onset (work function 0.02 eV low at ``R`` = 0.1 eV, 0.05 eV at 0.2 eV, 0.1 eV at
0.3 eV, with 0.02 eV steps) and the inflection 0.04-0.11 eV inside it.  When the
default edge window holds fewer than 4 points (a steep cutoff sampled at 0.05 eV) it
is widened to 0.1-0.9 and noted; the wider window reads another 0.015 eV lower.

The sample is normally biased (-5 to -10 V) so that its cutoff clears the analyser's;
the binding-energy axis must then be referenced to the Fermi edge of a metal measured
under the same bias.  ``fermi_level`` is that edge on the axis of the spectrum as read:
the binding energy where it appears (the axis is shifted by it), or its kinetic energy
for a kinetic-energy spectrum (``BE = E_F - KE``).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from ..core.spectrum import Spectrum
from .edges import EdgeError, EdgeFit, Line, fit_rising_edge, smooth
from .valence_band import VBEdge, find_vb_edge, sorted_arrays

HE_I_EV = 21.218
"""He I alpha photon energy (eV)."""
HE_II_EV = 40.814
"""He II alpha photon energy (eV)."""

PLAUSIBLE_WORK_FUNCTION = (1.5, 8.0)
WIDE_EDGE_WINDOW = (0.1, 0.9)
"""Cutoff edge window used when the default one holds fewer than 4 points."""


class UPSError(EdgeError):
    """The spectrum has no usable secondary-electron cutoff."""


@dataclass
class UPSResult:
    photon_energy: float
    cutoff: float
    """Binding energy (eV, Fermi level = 0) of the secondary-electron cutoff."""
    cutoff_err: float | None
    window_spread: float | None
    """Half the range of cutoffs from edge windows shifted by +/- 0.1."""
    inflection: float
    """Binding energy of the steepest descent of the cutoff edge."""
    edge: Line
    baseline: Line
    """The two lines on the binding-energy axis of :attr:`spectrum`."""
    se_maximum: float
    """Energy of the secondary-electron maximum the edge falls from."""
    edge_window: tuple[float, float] | None
    valence: VBEdge | None
    """The valence-band edge (HOMO onset) of the same spectrum, when found."""
    fermi_level: float = 0.0
    spectrum_name: str = ""
    notes: list[str] = field(default_factory=list)
    spectrum: Spectrum | None = field(default=None, repr=False)
    """The spectrum on the Fermi-referenced binding-energy axis the lines refer to."""

    @property
    def work_function(self) -> float:
        return self.photon_energy - self.cutoff

    @property
    def ionization_energy(self) -> float | None:
        if self.valence is None:
            return None
        return self.photon_energy - (self.cutoff - self.valence.vbm)

    @property
    def ionization_energy_err(self) -> float | None:
        if self.valence is None or self.cutoff_err is None or self.valence.vbm_err is None:
            return None
        return float(np.hypot(self.cutoff_err, self.valence.vbm_err))

    def to_dict(self) -> dict[str, Any]:
        return {
            "spectrum": self.spectrum_name,
            "photon_energy_eV": self.photon_energy,
            "fermi_level_eV": self.fermi_level,
            "cutoff_eV": self.cutoff,
            "cutoff_err": self.cutoff_err,
            "window_spread_eV": self.window_spread,
            "inflection_eV": self.inflection,
            "work_function_eV": self.work_function,
            "work_function_err": self.cutoff_err,
            "vbm_eV": None if self.valence is None else self.valence.vbm,
            "vbm_err": None if self.valence is None else self.valence.vbm_err,
            "ionization_energy_eV": self.ionization_energy,
            "ionization_energy_err": self.ionization_energy_err,
            "se_maximum_eV": self.se_maximum,
            "edge_window": list(self.edge_window) if self.edge_window else None,
            "edge": self.edge.to_dict(),
            "baseline": self.baseline.to_dict(),
            "valence": None if self.valence is None else self.valence.to_dict(),
            "notes": self.notes,
        }


def ups_photon_energy(spectrum: Spectrum, photon_energy: float | None) -> tuple[float, str]:
    """The photon energy to use and a note when it was assumed."""
    if photon_energy is not None:
        return float(photon_energy), ""
    assumed = any(h.get("step") == "assumed_photon_energy" for h in spectrum.history)
    if spectrum.photon_energy is not None and not assumed:
        return float(spectrum.photon_energy), ""
    return HE_I_EV, f"photon energy not given: He I {HE_I_EV} eV assumed"


def steepest_descent(
    x: np.ndarray, y: np.ndarray, smooth_eV: float, start: float, stop: float
) -> float:
    """Energy of the steepest descent of the smoothed spectrum between ``start`` and
    ``stop + 0.5`` eV, refined between grid points by a parabola."""
    xs, ys = smooth(x, y, smooth_eV)
    slope = np.gradient(ys, xs)
    idx = np.nonzero((xs >= start) & (xs <= stop + 0.5))[0]
    if idx.size < 3:
        return stop
    k = int(idx[np.argmin(slope[idx])])
    if 0 < k < xs.size - 1:
        a, b, c = slope[k - 1], slope[k], slope[k + 1]
        den = a - 2 * b + c
        if den > 0:
            return float(xs[k] + 0.5 * (a - c) / den * (xs[k + 1] - xs[k]))
    return float(xs[k])


def fermi_referenced(spectrum: Spectrum, photon_energy: float, fermi_level: float) -> Spectrum:
    """The spectrum on a binding-energy axis with the Fermi level at 0."""
    if spectrum.axis == "kinetic":
        if fermi_level:
            out = spectrum.copy()
            out.energy = fermi_level - spectrum.energy
            out.axis = "binding"
            out.photon_energy = photon_energy
            out.history.append(
                {"step": "kinetic_to_binding", "fermi_kinetic_energy_eV": float(fermi_level)}
            )
            return Spectrum(**{k: v for k, v in out.__dict__.items()})
        return spectrum.to_binding(photon_energy)
    if fermi_level:
        return spectrum.shift(-fermi_level, reason="Fermi level")
    return spectrum


def find_ups(
    spectrum: Spectrum,
    *,
    photon_energy: float | None = None,
    fermi_level: float = 0.0,
    cutoff_range: tuple[float, float] | None = None,
    edge_window: tuple[float, float] = (0.2, 0.6),
    edge: tuple[float, float] | None = None,
    baseline: tuple[float, float] | None = None,
    smooth_eV: float = 0.1,
    valence: bool = True,
    valence_range: tuple[float, float] | None = None,
    valence_window: tuple[float, float] = (0.2, 0.6),
) -> UPSResult:
    """Secondary-electron cutoff, work function and (with ``valence``) the valence-band
    edge and ionization energy of a UPS spectrum (module docstring).

    ``cutoff_range`` limits the cutoff search (binding energies after the Fermi-level
    reference); by default it is the range from the secondary-electron maximum (the
    largest smoothed intensity in the upper half of the spectrum) to the end.  The
    valence edge is searched in ``valence_range``, by default from the start of the
    spectrum to 40 % of the way to the cutoff.
    """
    hv, hv_note = ups_photon_energy(spectrum, photon_energy)
    spec = fermi_referenced(spectrum, hv, fermi_level)
    notes = [hv_note] if hv_note else []
    x_all, y_all, s_all = sorted_arrays(spec)
    if x_all.size < 20:
        raise UPSError(f"{x_all.size} points are too few for a UPS spectrum")
    if cutoff_range is not None:
        lo, hi = sorted(cutoff_range)
    else:
        xs, ys = smooth(x_all, y_all, 0.3)
        upper = xs >= xs[0] + 0.5 * (xs[-1] - xs[0])
        i_top = int(np.argmax(np.where(upper, ys, -np.inf)))
        lo, hi = float(xs[i_top]) - 1.0, float(x_all[-1])
    sel = (x_all >= lo) & (x_all <= hi)

    def cutoff_fit(window: tuple[float, float], min_points: int) -> EdgeFit:
        return fit_rising_edge(
            x_all[sel],
            y_all[sel],
            None if s_all is None else s_all[sel],
            edge_window=window,
            edge=edge,
            baseline=baseline,
            smooth_eV=smooth_eV,
            mirror=True,
            base_width_eV=0.5,
            what="cutoff",
            min_spread_note=0.05,
            min_edge_points=min_points,
        )

    try:
        fit = cutoff_fit(edge_window, 4)
    except EdgeError as exc:
        # a steep cutoff sampled coarsely leaves few points in the window: widen it
        if edge is not None or "points on the edge" not in str(exc):
            raise UPSError(f"secondary-electron cutoff: {exc}") from None
        try:
            fit = cutoff_fit(WIDE_EDGE_WINDOW, 3)
        except EdgeError:
            raise UPSError(
                f"secondary-electron cutoff: {exc}; also with the window "
                f"{WIDE_EDGE_WINDOW[0]}-{WIDE_EDGE_WINDOW[1]} (energy step too coarse for "
                "the edge)"
            ) from None
        notes.append(
            f"few points on the cutoff edge at this energy step: edge window widened to "
            f"{WIDE_EDGE_WINDOW[0]}-{WIDE_EDGE_WINDOW[1]}"
        )
    notes.extend(fit.notes)
    inflection = steepest_descent(x_all[sel], y_all[sel], smooth_eV, fit.maximum, fit.position)

    vb: VBEdge | None = None
    if valence:
        v_range = valence_range or (
            float(x_all[0]),
            float(x_all[0]) + 0.4 * (fit.position - x_all[0]),
        )
        try:
            vb = find_vb_edge(spec, energy_range=v_range, edge_window=valence_window)
        except (EdgeError, ValueError) as exc:
            notes.append(f"no valence-band edge in {v_range[0]:.2f}-{v_range[1]:.2f} eV ({exc})")
        else:
            if abs(vb.vbm) < 0.2:
                notes.append(
                    f"the valence edge is at the Fermi level ({vb.vbm:.2f} eV): a metallic "
                    "sample, whose ionization energy is its work function"
                )
    result = UPSResult(
        photon_energy=hv,
        cutoff=fit.position,
        cutoff_err=fit.err,
        window_spread=fit.window_spread,
        inflection=inflection,
        edge=fit.edge,
        baseline=fit.baseline,
        se_maximum=fit.maximum,
        edge_window=fit.edge_window,
        valence=vb,
        fermi_level=float(fermi_level),
        spectrum_name=spectrum.name,
        notes=notes,
        spectrum=spec,
    )
    lo_wf, hi_wf = PLAUSIBLE_WORK_FUNCTION
    if not lo_wf <= result.work_function <= hi_wf:
        notes.append(
            f"work function {result.work_function:.2f} eV is outside {lo_wf}-{hi_wf} eV: "
            "check the photon energy and the Fermi level of the axis"
        )
    return result
