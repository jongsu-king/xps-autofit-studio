"""Valence-band maximum (VBM) by linear extrapolation of the leading edge.

The usual reading of a valence-band spectrum: a straight line through the leading
edge (the steep rise from the baseline towards the first band maximum) meets a
straight line through the baseline below the edge; the binding energy of the
intersection is the VBM.

Automatic windows, on a binding-energy axis increasing into the band:

* the first band maximum is the lowest-energy maximum of the smoothed spectrum whose
  prominence is at least a fifth of the full rise;
* the edge is the stretch below that maximum whose smoothed intensity lies between
  ``edge_window`` fractions (default 0.2-0.6) of the rise from the baseline level
  (median of the lowest-energy twentieth of the points, which must be flat) to the
  maximum;
* the baseline runs from the lowest energy up to the foot of the edge (where the
  smoothed intensity first exceeds 5 % of the rise), less one smoothing width.

Both lines are fitted to the raw points (Poisson weights for counts), the VBM error
comes from their covariances, and ``window_spread`` is half the range of VBMs given
by edge windows shifted by +/- 0.1 at either end, a measure of how linear the edge
is.  Explicit ``edge`` and ``baseline`` energy ranges override the automatic choice.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from ..core.spectrum import Spectrum
from .edges import EdgeError, Line, fit_rising_edge

__all__ = ["Line", "VBEdge", "VBEdgeError", "find_vb_edge"]


class VBEdgeError(EdgeError):
    """The spectrum has no usable leading edge (or the windows are inconsistent)."""


@dataclass
class VBEdge:
    vbm: float
    """Binding energy (eV) where the edge line meets the baseline line."""
    vbm_err: float | None
    """Standard error from the two line fits."""
    window_spread: float | None
    """Half the range of VBMs from edge windows shifted by +/- 0.1 (automatic windows)."""
    edge: Line
    baseline: Line
    band_maximum: float
    """Energy of the first band maximum the edge rises to."""
    edge_window: tuple[float, float] | None
    spectrum_name: str = ""
    notes: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return {
            "spectrum": self.spectrum_name,
            "vbm_eV": self.vbm,
            "vbm_err": self.vbm_err,
            "window_spread_eV": self.window_spread,
            "band_maximum_eV": self.band_maximum,
            "edge_window": list(self.edge_window) if self.edge_window else None,
            "edge": self.edge.to_dict(),
            "baseline": self.baseline.to_dict(),
            "notes": self.notes,
        }


def sorted_arrays(spec: Spectrum) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    """Energy, intensity and Poisson sigma (or None) on an ascending axis."""
    order = np.argsort(spec.energy)
    x = np.asarray(spec.energy, dtype=float)[order]
    y = np.asarray(spec.intensity, dtype=float)[order]
    sigma_all = spec.sigma
    sigma = None if sigma_all is None else np.asarray(sigma_all, dtype=float)[order]
    return x, y, sigma


def find_vb_edge(
    spectrum: Spectrum,
    *,
    energy_range: tuple[float, float] | None = None,
    edge_window: tuple[float, float] = (0.2, 0.6),
    edge: tuple[float, float] | None = None,
    baseline: tuple[float, float] | None = None,
    smooth_eV: float = 0.3,
) -> VBEdge:
    """VBM of a binding-energy valence-band spectrum (see the module docstring)."""
    if spectrum.axis != "binding":
        raise VBEdgeError("the valence-band edge needs a binding-energy axis")
    spec = spectrum.crop(*energy_range) if energy_range else spectrum
    x, y, sigma = sorted_arrays(spec)
    try:
        fit = fit_rising_edge(
            x,
            y,
            sigma,
            edge_window=edge_window,
            edge=edge,
            baseline=baseline,
            smooth_eV=smooth_eV,
            what="VBM",
        )
    except VBEdgeError:
        raise
    except EdgeError as exc:
        raise VBEdgeError(str(exc)) from None
    return VBEdge(
        vbm=fit.position,
        vbm_err=fit.err,
        window_spread=fit.window_spread,
        edge=fit.edge,
        baseline=fit.baseline,
        band_maximum=fit.maximum,
        edge_window=fit.edge_window,
        spectrum_name=spectrum.name,
        notes=fit.notes,
    )
