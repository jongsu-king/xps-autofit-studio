"""Spectral edges by linear extrapolation: a line through the edge meets a line
through the flat baseline beside it.

This is the reading behind the valence-band maximum (the leading edge rises from the
baseline at low binding energy), the secondary-electron cutoff of a UPS spectrum (the
edge falls to the baseline at high binding energy) and similar onsets.
:func:`fit_rising_edge` works on an edge that rises from the baseline as the energy
increases; ``mirror=True`` reads one that falls to the baseline (the energy axis is
reversed internally and the result mapped back).

Automatic windows, in the frame where the edge rises:

* the baseline level is the median of the first points of the range (a twentieth of
  them, at least 5, or those within ``base_width_eV``), which must be flat;
* the edge rises to the first maximum of the smoothed spectrum whose prominence is at
  least a fifth of the full rise;
* the edge is the stretch below that maximum whose smoothed intensity lies between the
  ``edge_window`` fractions of the rise from the baseline level to the maximum;
* the baseline runs from the start of the range to the foot of the edge (5 % of the
  rise), less one smoothing width.

Both lines are fitted to the raw points (Poisson weights for counts); the error of the
intersection comes from their covariances, and ``window_spread`` is half the range of
intersections given by edge windows shifted by +/- 0.1 at either end, a measure of how
straight the edge is.  Explicit ``edge`` and ``baseline`` energy ranges override the
automatic choice.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from ..core.preprocessing import uniform_grid


class EdgeError(ValueError):
    """The spectrum has no usable edge (or the windows are inconsistent)."""


@dataclass
class Line:
    slope: float
    intercept: float
    cov: np.ndarray = field(repr=False)
    """Covariance of ``(slope, intercept)``."""
    lo: float
    hi: float
    """Energy range of the points the line was fitted to."""
    n: int

    def __call__(self, x: np.ndarray | float) -> np.ndarray | float:
        return self.slope * np.asarray(x) + self.intercept

    def to_dict(self) -> dict[str, Any]:
        return {
            "slope": self.slope,
            "intercept": self.intercept,
            "range_eV": [self.lo, self.hi],
            "n_points": self.n,
        }

    def mirrored(self) -> Line:
        """The same line on the reversed axis ``x -> -x``."""
        cov = self.cov.copy()
        cov[0, 1] = cov[1, 0] = -self.cov[0, 1]
        return Line(-self.slope, self.intercept, cov, -self.hi, -self.lo, self.n)


@dataclass
class EdgeFit:
    position: float
    """Energy where the edge line meets the baseline line."""
    err: float | None
    """Standard error from the two line fits."""
    window_spread: float | None
    """Half the range of positions from edge windows shifted by +/- 0.1."""
    edge: Line
    baseline: Line
    maximum: float
    """Energy of the first maximum the edge rises to."""
    edge_window: tuple[float, float] | None
    notes: list[str] = field(default_factory=list)


def fit_line(x: np.ndarray, y: np.ndarray, sigma: np.ndarray | None) -> tuple[float, float, Any]:
    """Weighted straight line ``y = m x + b``; returns ``m, b`` and their covariance."""
    w = None if sigma is None else 1.0 / np.maximum(sigma, 1e-12)
    a = np.vstack([x, np.ones_like(x)]).T
    if w is not None:
        aw, yw = a * w[:, None], y * w
    else:
        aw, yw = a, y
    coef, *_ = np.linalg.lstsq(aw, yw, rcond=None)
    resid = yw - aw @ coef
    dof = max(x.size - 2, 1)
    scale = float(resid @ resid) / dof
    if w is not None:
        scale = max(scale, 1.0)  # Poisson weights: never claim more than counting allows
    cov = np.linalg.pinv(aw.T @ aw) * scale
    return float(coef[0]), float(coef[1]), cov


def intersect(edge: Line, base: Line) -> tuple[float, float | None]:
    """Where a rising ``edge`` meets ``base``, with its standard error."""
    dm = edge.slope - base.slope
    if dm <= 0:
        raise EdgeError("the edge does not rise above the baseline")
    x0 = (base.intercept - edge.intercept) / dm
    # d x0 / d (m_e, b_e, m_b, b_b)
    g_e = np.array([-x0 / dm, -1.0 / dm])
    g_b = np.array([x0 / dm, 1.0 / dm])
    var = float(g_e @ edge.cov @ g_e + g_b @ base.cov @ g_b)
    return float(x0), (float(np.sqrt(var)) if np.isfinite(var) and var >= 0 else None)


def smooth(x: np.ndarray, y: np.ndarray, smooth_eV: float) -> tuple[np.ndarray, np.ndarray]:
    """Savitzky-Golay smoothing on a uniform grid (no smoothing below 5 points)."""
    from scipy.signal import savgol_filter

    xu, yu, step = uniform_grid(x, y)
    window = int(round(smooth_eV / step)) | 1
    if window >= 5 and window < xu.size:
        yu = savgol_filter(yu, window, polyorder=2)
    return xu, yu


def fit_rising_edge(
    x: np.ndarray,
    y: np.ndarray,
    sigma: np.ndarray | None,
    *,
    edge_window: tuple[float, float] = (0.2, 0.6),
    edge: tuple[float, float] | None = None,
    baseline: tuple[float, float] | None = None,
    smooth_eV: float = 0.3,
    mirror: bool = False,
    base_width_eV: float | None = None,
    what: str = "edge",
    min_spread_note: float = 0.0,
    min_edge_points: int = 4,
) -> EdgeFit:
    """Edge of ``y(x)`` (``x`` ascending) by linear extrapolation (module docstring).

    ``mirror=True`` reads an edge that falls to the baseline at the high-energy end;
    ``edge`` and ``baseline`` are always energy ranges on the axis given, and the
    result is on that axis.  ``what`` names the intersection in notes ("VBM", ...);
    a window spread above three standard errors is noted when it also exceeds
    ``min_spread_note`` eV.
    """
    if x.size < 20:
        raise EdgeError(f"{x.size} points are too few for an edge")
    lo_f, hi_f = edge_window
    if not 0.0 <= lo_f < hi_f <= 1.0:
        raise EdgeError("edge_window needs 0 <= low < high <= 1")

    def to_user(v: float) -> float:
        return -v if mirror else v

    def range_in(r: tuple[float, float] | None) -> tuple[float, float] | None:
        if r is None:
            return None
        lo, hi = sorted(r)
        return (-hi, -lo) if mirror else (lo, hi)

    def show(lo: float, hi: float) -> str:
        a, b = sorted((to_user(lo), to_user(hi)))
        return f"{a:.2f}-{b:.2f} eV"

    if mirror:
        x, y = -x[::-1], y[::-1]
        sigma = None if sigma is None else sigma[::-1]
    edge_r, base_r = range_in(edge), range_in(baseline)
    notes: list[str] = []

    xs, ys = smooth(x, y, smooth_eV)
    n_base = max(5, xs.size // 20)
    if base_width_eV is not None:
        n_base = max(5, int(np.searchsorted(xs, xs[0] + base_width_eV)))
    n_base = min(n_base, xs.size - 1)
    base0 = float(np.median(ys[:n_base]))
    top = float(np.max(ys))
    rise = top - base0
    if rise <= 0:
        raise EdgeError("no rise above the baseline")
    if ys[n_base - 1] - ys[0] > 0.1 * rise:
        verb = "ends" if mirror else "starts"
        side = "above" if mirror else "below"
        raise EdgeError(
            f"the spectrum {verb} on the edge (it rises {ys[n_base - 1] - ys[0]:.0f} over "
            f"{abs(xs[n_base - 1] - xs[0]):.2f} eV from the "
            f"{'high' if mirror else 'low'}-energy end); include the baseline {side} the edge"
        )
    from scipy.signal import find_peaks

    peaks, _ = find_peaks(ys, prominence=0.2 * rise)
    peaks = peaks[ys[peaks] - base0 > 0.2 * rise]
    i_max = int(peaks[0]) if peaks.size else int(np.argmax(ys))
    maximum = float(xs[i_max])
    amp = float(ys[i_max]) - base0

    def crossing(level: float) -> float:
        """Energy before the maximum where the smoothed rise last crosses
        ``base0 + level * amp`` (scanning back from the maximum)."""
        target = base0 + level * amp
        below = np.nonzero(ys[: i_max + 1] < target)[0]
        if below.size == 0:
            raise EdgeError(
                f"the spectrum {'ends' if mirror else 'starts'} above {level:.0%} of the "
                "rise; widen the range to include the baseline beside the edge"
            )
        k = int(below[-1])
        x1, x2, y1, y2 = xs[k], xs[k + 1], ys[k], ys[k + 1]
        return float(x1 + (target - y1) * (x2 - x1) / (y2 - y1)) if y2 != y1 else float(x1)

    def lines_for(window: tuple[float, float]) -> tuple[Line, Line]:
        e_lo, e_hi = edge_r if edge_r else (crossing(window[0]), crossing(window[1]))
        sel = (x >= e_lo) & (x <= e_hi)
        if sel.sum() < min_edge_points:
            raise EdgeError(f"only {int(sel.sum())} points on the edge ({show(e_lo, e_hi)})")
        m, b, cov = fit_line(x[sel], y[sel], None if sigma is None else sigma[sel])
        edge_line = Line(m, b, cov, float(e_lo), float(e_hi), int(sel.sum()))
        if base_r:
            b_lo, b_hi = base_r
        else:
            b_lo, b_hi = float(x[0]), crossing(0.05) - smooth_eV
        bsel = (x >= b_lo) & (x <= b_hi)
        if bsel.sum() >= 5:
            mb, bb, covb = fit_line(x[bsel], y[bsel], None if sigma is None else sigma[bsel])
        else:
            msg = (
                f"fewer than 5 baseline points in {show(b_lo, b_hi)}; flat baseline at the "
                f"{'high' if mirror else 'low'}-energy level"
            )
            if msg not in notes:
                notes.append(msg)
            mb, bb = 0.0, base0
            spread = float(np.std(y[:n_base])) / np.sqrt(n_base)
            covb = np.diag([0.0, spread**2])
        return edge_line, Line(mb, bb, covb, float(b_lo), float(b_hi), int(bsel.sum()))

    edge_line, base_line = lines_for(edge_window)
    x0, err = intersect(edge_line, base_line)
    spread: float | None = None
    if edge_r is None:
        others = []
        for d_lo, d_hi in ((-0.1, 0.0), (0.1, 0.0), (0.0, -0.1), (0.0, 0.1)):
            w = (lo_f + d_lo, hi_f + d_hi)
            if 0.0 < w[0] < w[1] < 1.0:
                try:
                    others.append(intersect(*lines_for(w))[0])
                except EdgeError:
                    continue
        if others:
            spread = 0.5 * (max(others + [x0]) - min(others + [x0]))
    if not (x[0] <= x0 <= maximum):
        notes.append(f"{what} {to_user(x0):.2f} eV lies outside {show(float(x[0]), maximum)}")
    if spread is not None and err is not None and spread > max(3 * err, min_spread_note):
        notes.append(
            f"the {what} moves by +/- {spread:.2f} eV with the edge window: the edge is not "
            "straight; check the window"
        )
    if mirror:
        edge_line, base_line = edge_line.mirrored(), base_line.mirrored()
    return EdgeFit(
        position=to_user(x0),
        err=err,
        window_spread=spread,
        edge=edge_line,
        baseline=base_line,
        maximum=to_user(maximum),
        edge_window=None if edge_r else (lo_f, hi_f),
        notes=notes,
    )
