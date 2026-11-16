"""REELS: band gap from the onset of the energy-loss spectrum.

In reflection electron energy-loss spectroscopy a primary beam (typically 0.5-2 keV)
is reflected from the surface.  The elastic (zero-loss) peak sits at the primary
energy; an electron that excites a transition across the gap loses at least the band
gap ``Eg``, so the loss spectrum is empty between the elastic peak and ``Eg`` and rises
from there towards the plasmon.  The reading:

1. **Elastic peak**: the largest intensity, its centre (midway between the
   half-maximum crossings) and its FWHM.  The energy loss is ``Delta = E_el - E`` on a
   kinetic-energy axis and ``Delta = E - E_el`` on a binding-energy (or energy-loss)
   axis.
2. **Elastic tail** under the onset: with ``background="mirror"`` (the default when the
   gain side ``Delta < 0`` reaches two FWHM) the gain side, which has no losses, is
   mirrored onto the loss side and subtracted; beyond the measured gain side it is
   continued as ``c + a / Delta^2`` fitted to the outer gain side.  This removes the
   tail of a symmetric elastic peak.
   ``"none"`` keeps the spectrum as it is.
3. **Onset**: the rise to the loss maximum, followed back from the maximum while the
   smoothed residual (spectrum minus elastic tail) stays five standard errors above
   zero.  When that rise runs into the elastic peak (a tail left over, or no
   subtraction) the onset starts at the lowest point between them.
4. **Band gap** by linear extrapolation, the usual reading: a straight line through
   ``onset_width`` (default 1 eV) of the edge meets the level of the gap (the weighted
   mean residual from 2.5 to 0.5 eV below the onset, or around the lowest point) or a
   line fitted over ``baseline_window``.  The window lies on the energy grid; from the
   onset it moves down to the lowest window that still starts ``onset_offset``
   (default 0.3 eV) above the gap it gives, so the result does not depend on where a
   search starts.
5. **Threshold fit** (cross-check): the baseline line plus ``A (Delta - Eg)_+^n``
   convolved with the measured elastic peak (its gain half mirrored, three FWHM each
   side), fitted from one eV below to 2.5 eV above the linear ``Eg`` with ``n`` free in
   0.3-3.  It takes the resolution into account; the exponent describes how the onset
   rises (about 0.5 for direct, 2 for indirect or amorphous gaps).

On synthetic spectra the linear extrapolation reads below the true onset when the
onset is concave and the elastic peak wide, the threshold fit closer to it; the
numbers are in docs/algorithm.md.  An onset within 1.5 elastic FWHM is noted as close
to the resolution limit, and a threshold fit more than 0.3 eV from the linear onset is
noted as a curved onset.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from ..core.spectrum import Spectrum
from .edges import EdgeError, Line, fit_line, intersect, smooth
from .valence_band import sorted_arrays

BACKGROUNDS = ("auto", "mirror", "none")
MIN_GAIN_FWHM = 2.0
"""The gain side must reach this many elastic FWHM for the mirror background."""
KERNEL_FWHM = 3.0
"""The threshold fit uses the elastic peak within this many FWHM of its centre."""
CURVED_ONSET_EV = 0.3


class REELSError(EdgeError):
    """The spectrum has no usable elastic peak or loss onset."""


@dataclass
class ThresholdFit:
    band_gap: float
    band_gap_err: float | None
    exponent: float
    amplitude: float
    window: tuple[float, float]
    curve: np.ndarray = field(repr=False)
    """The model (baseline included) at the losses of :attr:`curve_loss`."""
    curve_loss: np.ndarray = field(repr=False)

    def to_dict(self) -> dict[str, Any]:
        return {
            "band_gap_eV": self.band_gap,
            "band_gap_err": self.band_gap_err,
            "exponent": self.exponent,
            "window_eV": list(self.window),
        }


@dataclass
class REELSResult:
    band_gap: float
    """Band gap (eV) by linear extrapolation of the loss onset."""
    band_gap_err: float | None
    window_spread: float | None
    """Half the range of gaps from onset windows 0.1 eV narrower or wider at either end."""
    edge: Line
    """The onset line on the energy-loss axis (intensity after the background)."""
    baseline: Line
    elastic_position: float
    """The elastic peak on the axis of the spectrum as read (the primary energy on a
    kinetic-energy axis)."""
    elastic_fwhm: float
    primary_energy: float | None
    """Kinetic energy of the elastic peak (the beam energy), when the axis tells it."""
    background: str
    """``"mirror"`` or ``"none"``."""
    loss_maximum: float | None
    """Energy loss of the largest loss intensity (the plasmon, usually)."""
    threshold: ThresholdFit | None
    spectrum_name: str = ""
    notes: list[str] = field(default_factory=list)
    loss: np.ndarray = field(default_factory=lambda: np.zeros(0), repr=False)
    """Energy loss (ascending) of the points below."""
    intensity: np.ndarray = field(default_factory=lambda: np.zeros(0), repr=False)
    elastic_tail: np.ndarray = field(default_factory=lambda: np.zeros(0), repr=False)
    """The subtracted elastic tail (zero without the mirror background)."""

    @property
    def onset_window(self) -> tuple[float, float]:
        return (self.edge.lo, self.edge.hi)

    @property
    def residual(self) -> np.ndarray:
        return self.intensity - self.elastic_tail

    def describe(self) -> list[str]:
        """The gap (linear onset), the threshold fit and the elastic peak, one line each
        (notes apart)."""
        err = f" ± {self.band_gap_err:.3f}" if self.band_gap_err is not None else ""
        lines = [f"band gap {self.band_gap:.3f}{err} eV (linear onset)"]
        t = self.threshold
        if t is not None:
            e2 = f" ± {t.band_gap_err:.3f}" if t.band_gap_err is not None else ""
            lines.append(f"threshold fit {t.band_gap:.3f}{e2} eV, exponent {t.exponent:.2f}")
        beam = f", beam {self.primary_energy:.1f} eV" if self.primary_energy is not None else ""
        top = f", loss maximum {self.loss_maximum:.1f} eV" if self.loss_maximum else ""
        lines.append(
            f"elastic peak FWHM {self.elastic_fwhm:.2f} eV{beam}; background {self.background}; "
            f"onset line {self.edge.lo:.2f}-{self.edge.hi:.2f} eV loss{top}"
        )
        return lines

    def to_dict(self) -> dict[str, Any]:
        t = self.threshold
        return {
            "spectrum": self.spectrum_name,
            "band_gap_eV": self.band_gap,
            "band_gap_err": self.band_gap_err,
            "window_spread_eV": self.window_spread,
            "band_gap_fit_eV": None if t is None else t.band_gap,
            "band_gap_fit_err": None if t is None else t.band_gap_err,
            "onset_exponent": None if t is None else t.exponent,
            "elastic_peak_eV": self.elastic_position,
            "elastic_fwhm_eV": self.elastic_fwhm,
            "primary_energy_eV": self.primary_energy,
            "background": self.background,
            "onset_window_eV": list(self.onset_window),
            "loss_maximum_eV": self.loss_maximum,
            "edge": self.edge.to_dict(),
            "baseline": self.baseline.to_dict(),
            "threshold_fit": None if t is None else t.to_dict(),
            "notes": self.notes,
        }


def _half_width(x: np.ndarray, y: np.ndarray, i: int, direction: int) -> float:
    """Distance from ``x[i]`` to the half-maximum crossing towards ``direction``."""
    half = 0.5 * y[i]
    k = i
    while 0 < k < x.size - 1 and y[k] > half:
        k += direction
    if y[k] > half:
        raise REELSError("the spectrum ends above half the elastic peak")
    j = k - direction
    xa, xb, ya, yb = x[k], x[j], y[k], y[j]
    xh = xa + (half - ya) * (xb - xa) / (yb - ya) if yb != ya else xa
    return float(abs(xh - x[i]))


def _noise(r: np.ndarray) -> float:
    """Robust point-to-point noise of ``r`` (no counting statistics)."""
    d = np.diff(r)
    return float(1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2.0)) or 1.0


def _primary_energy(spectrum: Spectrum, elastic: float) -> float | None:
    """The kinetic energy of the elastic peak: on a kinetic-energy axis the position,
    on a binding-energy axis converted from kinetic energy ``h nu - position``."""
    if spectrum.axis == "kinetic":
        return elastic
    for h in reversed(spectrum.history):
        if h.get("step") == "kinetic_to_binding" and "photon_energy_eV" in h:
            return float(h["photon_energy_eV"]) - elastic
    return None


def _far_tail(gx: np.ndarray, gy: np.ndarray, fwhm: float) -> tuple[float, float, float]:
    """``c + a / Delta^2`` fitted to the outer gain side (a Lorentzian tail on a constant)
    for the mirrored tail beyond the measured gain side; and the scatter about it."""
    outer = gx >= max(2.0 * fwhm, 0.5 * gx[-1])
    if outer.sum() < 5:
        outer = gx >= gx[-1] - 0.5
        c = float(np.mean(gy[outer]))
        return c, 0.0, float(np.std(gy[outer])) / np.sqrt(int(outer.sum()))
    a_mat = np.vstack([np.ones(int(outer.sum())), 1.0 / gx[outer] ** 2]).T
    (c, a), *_ = np.linalg.lstsq(a_mat, gy[outer], rcond=None)
    if a < 0:
        c, a = float(np.mean(gy[outer])), 0.0
    resid = gy[outer] - (c + a / gx[outer] ** 2)
    return float(c), a, float(np.std(resid)) / np.sqrt(int(outer.sum()))


def _smoothed(d: np.ndarray, r: np.ndarray, width: float) -> np.ndarray:
    xu, ru = smooth(d, r, width)
    return np.interp(d, xu, ru)


def find_reels(
    spectrum: Spectrum,
    *,
    energy_range: tuple[float, float] | None = None,
    background: str = "auto",
    onset_offset: float = 0.3,
    onset_width: float = 1.0,
    onset_window: tuple[float, float] | None = None,
    baseline_window: tuple[float, float] | None = None,
    smooth_eV: float = 0.5,
    threshold: bool = True,
) -> REELSResult:
    """Band gap of a REELS spectrum from the onset of its loss spectrum (module
    docstring).

    ``energy_range`` (on the axis of the spectrum) limits the data used; it must hold
    the elastic peak.  ``onset_window`` and ``baseline_window`` (energy-loss ranges) fix
    the two lines instead of the iteration.
    """
    if background not in BACKGROUNDS:
        raise REELSError(f"background must be one of {BACKGROUNDS}, got {background!r}")
    if onset_offset < 0 or onset_width <= 0:
        raise REELSError("onset_offset must be >= 0 and onset_width > 0")
    x, y, s = sorted_arrays(spectrum)
    if energy_range is not None:
        lo, hi = sorted(energy_range)
        keep = (x >= lo) & (x <= hi)
        x, y, s = x[keep], y[keep], None if s is None else s[keep]
    if x.size < 30:
        raise REELSError(f"{x.size} points are too few for a REELS spectrum")
    notes: list[str] = []

    # 1. elastic peak and the energy-loss axis
    xs, ys = smooth(x, y, 0.1)
    i_el = int(np.argmax(ys))
    try:
        left = _half_width(xs, ys, i_el, -1)
        right = _half_width(xs, ys, i_el, +1)
    except REELSError:
        raise REELSError(
            "no complete elastic peak: include the zero-loss peak and both sides of it"
        ) from None
    fwhm = left + right
    if fwhm <= 0:
        raise REELSError("the elastic peak has no width")
    # the mirror needs the centre to a fraction of the step, which the maximum of noisy
    # counts does not give
    elastic = float(xs[i_el] + 0.5 * (right - left))
    kinetic = spectrum.axis == "kinetic"
    loss_half, gain_half = (left, right) if kinetic else (right, left)
    if abs(loss_half - gain_half) > 0.2 * fwhm:
        notes.append(
            f"the elastic peak is asymmetric (half widths {gain_half:.2f} eV gain side, "
            f"{loss_half:.2f} eV loss side): the mirror background assumes a symmetric peak"
        )
    delta = (elastic - x) if kinetic else (x - elastic)
    order = np.argsort(delta)
    d, yy = delta[order], y[order]
    sg = None if s is None else s[order]
    step = float(np.median(np.diff(d)))
    if step > 0.25 * fwhm:
        notes.append(
            f"the energy step ({step:.2f} eV) is coarse for an elastic FWHM of {fwhm:.2f} eV"
        )

    # 2. elastic tail
    gain_reach = float(-d[0])
    mode = background
    if mode == "auto":
        mode = "mirror" if gain_reach >= MIN_GAIN_FWHM * fwhm else "none"
        if mode == "none":
            notes.append(
                f"the gain side reaches {gain_reach:.2f} eV (< {MIN_GAIN_FWHM:g} elastic "
                "FWHM): the elastic tail is not subtracted, so a small gap reads high"
            )
    elif mode == "mirror" and gain_reach < MIN_GAIN_FWHM * fwhm:
        raise REELSError(
            f"the gain side reaches {gain_reach:.2f} eV, less than {MIN_GAIN_FWHM:g} elastic "
            "FWHM: measure beyond the elastic peak or use background 'none'"
        )
    tail = np.zeros_like(d)
    tail_var = np.zeros_like(d)
    if mode == "mirror":
        gain = d < 0
        gx, gy = -d[gain][::-1], yy[gain][::-1]
        loss_side = d > 0
        tail = np.where(loss_side, np.interp(d, gx, gy), yy)
        outside = loss_side & (d > gx[-1])
        if outside.any():
            c, a, far_sd = _far_tail(gx, gy, fwhm)
            tail[outside] = c + a / d[outside] ** 2
        if sg is not None:
            gs = sg[gain][::-1]
            inside = np.interp(d, gx, gs) ** 2
            tail_var = np.where(loss_side, inside, 0.0)
            if outside.any():
                tail_var[outside] = far_sd**2
    resid = yy - tail
    sd = None if sg is None else np.sqrt(sg**2 + tail_var)
    sd_pts = sd if sd is not None else np.full_like(d, _noise(resid[d > fwhm]))
    start = max(fwhm, 2 * step)

    # 3. onset: the rise to the loss maximum, followed back from the maximum while the
    # smoothed residual stays five standard errors above zero
    beyond = d >= start
    if beyond.sum() < 20:
        raise REELSError("too few points beyond the elastic peak")
    rs1 = _smoothed(d, resid, 1.0)
    idx = np.nonzero(beyond)[0]
    i_top = int(idx[np.argmax(rs1[beyond])])
    if d[i_top] - d[idx[0]] < 0.5:
        # the elastic tail (not subtracted) outweighs the losses: the loss maximum
        # follows the lowest point after it
        i_low = int(idx[np.argmin(rs1[beyond])])
        after = idx[idx > i_low]
        if after.size:
            i_top = int(after[np.argmax(rs1[after])])
    loss_max: float | None = float(d[i_top])
    if i_top >= d.size - 3:
        notes.append("the loss maximum lies at the end of the range")
        loss_max = None
    rs = _smoothed(d, resid, smooth_eV)
    n_s = max(int(round(smooth_eV / step)), 1)
    z = rs / (sd_pts / np.sqrt(n_s))
    i_first = int(np.nonzero(beyond)[0][0])
    if i_top - i_first < 5 or z[i_top] <= 5.0:
        raise REELSError(
            "no loss onset above the noise beyond the elastic peak; extend the loss range "
            "or measure longer"
        )
    i_a = i_top
    while i_a > i_first and z[i_a - 1] > 5.0:
        i_a -= 1
    merged = i_a - i_first < max(int(round(0.3 / step)), 2)
    if merged:
        # the rise runs into the elastic tail (a residual tail, or no subtraction): the
        # onset starts from the lowest point between them
        i_floor = i_first + int(np.argmin(rs[i_first : i_top + 1]))
        near = (d >= d[i_floor] - 0.25) & (d <= d[i_floor] + 0.25)
        d_on = float(d[i_floor])
        if d_on - start < 0.2:
            notes.append(
                "no floor between the elastic peak and the onset: the gap is not resolved "
                "from the elastic peak"
            )
        elif mode == "mirror":
            notes.append(
                "the residual after the mirrored elastic peak stays above the noise up to the "
                "onset (an asymmetric elastic peak?): baseline at the lowest point before it"
            )
    else:
        d_on = float(d[i_a])
        near = (d >= max(start, d_on - 2.5)) & (d <= d_on - 0.5)
        if near.sum() < 5:
            near = (d >= start) & (d <= max(d_on - 0.2, start + 2 * step))

    # 4. linear extrapolation onto a flat baseline level (the weighted mean residual of
    # the stretch before the onset), or onto a line over ``baseline_window``
    w = 1.0 / sd_pts[near] ** 2
    floor_level = float(np.sum(w * resid[near]) / np.sum(w))
    floor_var = float(1.0 / np.sum(w))
    floor_line = Line(
        0.0,
        floor_level,
        np.diag([0.0, floor_var]),
        float(d[near][0]),
        float(d[near][-1]),
        int(near.sum()),
    )

    if baseline_window is not None:
        lo_b, hi_b = sorted(baseline_window)
        bsel = (d >= lo_b) & (d <= hi_b)
        if bsel.sum() < 5:
            raise REELSError(f"fewer than 5 points in the baseline ({lo_b:.2f}-{hi_b:.2f} eV)")
        mb, bb, covb = fit_line(d[bsel], resid[bsel], None if sd is None else sd[bsel])
        base_line = Line(mb, bb, covb, float(lo_b), float(hi_b), int(bsel.sum()))
    else:
        base_line = floor_line

    def onset_line(sel: np.ndarray) -> tuple[Line, float, float | None] | None:
        """The line through the points ``sel`` and where it meets the baseline; None
        when it does not rise above the baseline by three standard errors."""
        if sel.sum() < 4:
            return None
        m, b, cov = fit_line(d[sel], resid[sel], None if sd is None else sd[sel])
        line = Line(m, b, cov, float(d[sel][0]), float(d[sel][-1]), int(sel.sum()))
        rise = m - base_line.slope
        if rise <= 0 or rise < 3.0 * float(np.sqrt(max(cov[0, 0], 0.0))):
            return None
        x0, err = intersect(line, base_line)
        return line, x0, err

    i_start = int(np.searchsorted(d, start - 1e-9))
    index = np.arange(d.size)

    def by_index(i0: int, i1: int) -> tuple[Line, float, float | None] | None:
        return onset_line((index >= max(i0, i_start)) & (index <= i1))

    n_on = max(int(round(onset_width / step)), 3)
    i_on: int | None = None
    if onset_window is not None:
        lo_e, hi_e = sorted(onset_window)
        found = onset_line((d >= lo_e) & (d <= hi_e))
        if found is None:
            raise REELSError(f"the loss does not rise over {lo_e:.2f}-{hi_e:.2f} eV")
    else:
        # windows of ``onset_width`` on the grid; one is self-consistent when it starts
        # at least ``onset_offset`` above the gap it gives.  From the detected onset,
        # walk down to the lowest such window of the edge (a shallow line through the
        # rounded foot further down would give a spurious one), or up to the first.
        last = d.size - 1 - n_on

        def consistent(i: int) -> tuple[Line, float, float | None] | None:
            if i < i_start or i > last:
                return None
            r = by_index(i, i + n_on)
            return r if r is not None and d[i] >= r[1] + onset_offset - 1e-9 else None

        i = min(max(int(np.searchsorted(d, d_on)), i_start), last)
        found = consistent(i)
        if found is not None:
            i_on = i
            while (below := consistent(i_on - 1)) is not None:
                found, i_on = below, i_on - 1
        else:
            top = min(last, int(np.searchsorted(d, d_on + 3.0)))
            for j in range(i + 1, top + 1):
                found = consistent(j)
                if found is not None:
                    i_on = j
                    break
        if found is None:
            raise REELSError(
                f"no onset line {onset_offset:g} eV above the gap it gives near {d_on:.2f} eV loss"
            )
    edge_line, eg, eg_err = found
    if eg <= 0:
        raise REELSError(f"the onset extrapolates to {eg:.2f} eV, inside the elastic peak")
    spread: float | None = None
    if i_on is not None:
        k = max(int(round(0.1 / step)), 1)
        others = []
        for a, b in ((-k, 0), (k, 0), (0, -k), (0, k)):
            r = by_index(i_on + a, i_on + n_on + b)
            if r is not None:
                others.append(r[1])
        if others:
            spread = 0.5 * (max(others + [eg]) - min(others + [eg]))
    if eg < 1.5 * fwhm:
        notes.append(
            f"the onset ({eg:.2f} eV) lies within 1.5 elastic FWHM ({fwhm:.2f} eV): close "
            "to the resolution limit, the elastic tail decides the gap"
        )

    # 5. threshold fit with the measured elastic peak as resolution
    thr: ThresholdFit | None = None
    if threshold:
        if gain_reach < KERNEL_FWHM * fwhm:
            notes.append(
                "no threshold fit: it needs the gain side of the elastic peak to "
                f"{KERNEL_FWHM:g} FWHM"
            )
        else:
            try:
                thr = _threshold_fit(d, yy, resid, sd, sd_pts, base_line, eg, fwhm, step)
            except REELSError as exc:
                notes.append(f"threshold fit failed: {exc}")
            else:
                if abs(thr.band_gap - eg) > CURVED_ONSET_EV:
                    notes.append(
                        f"the threshold fit ({thr.band_gap:.2f} eV, exponent "
                        f"{thr.exponent:.2f}) differs from the linear onset by "
                        f"{thr.band_gap - eg:+.2f} eV: the onset is curved"
                    )

    return REELSResult(
        band_gap=float(eg),
        band_gap_err=eg_err,
        window_spread=spread,
        edge=edge_line,
        baseline=base_line,
        elastic_position=elastic,
        elastic_fwhm=float(fwhm),
        primary_energy=_primary_energy(spectrum, elastic),
        background=mode,
        loss_maximum=loss_max,
        threshold=thr,
        spectrum_name=spectrum.name,
        notes=notes,
        loss=d,
        intensity=yy,
        elastic_tail=tail,
    )


def _threshold_fit(
    d: np.ndarray,
    y: np.ndarray,
    resid: np.ndarray,
    sd: np.ndarray | None,
    sd_pts: np.ndarray,
    base: Line,
    eg0: float,
    fwhm: float,
    step: float,
) -> ThresholdFit:
    from scipy.optimize import least_squares

    # the kernel: the gain half of the elastic peak, mirrored, on the uniform grid
    du = np.arange(d[0], d[-1] + step / 2, step)
    yu = np.interp(du, d, y)
    i0 = int(np.argmin(np.abs(du)))
    n_k = int(round(KERNEL_FWHM * fwhm / step))
    if i0 - n_k < 0:
        raise REELSError("the gain side is too short for the resolution")
    half = yu[i0 - n_k : i0 + 1]
    half = np.clip(half - float(np.min(half)), 0.0, None)
    kernel = np.concatenate([half, half[-2::-1]])
    kernel = kernel / kernel.sum()
    pad = n_k + 2

    def fit(window: tuple[float, float], p0: np.ndarray) -> tuple[Any, Any, np.ndarray]:
        lo, hi = window
        sel = (d >= lo) & (d <= hi)
        if sel.sum() < 8:
            raise REELSError(f"only {int(sel.sum())} points in {lo:.2f}-{hi:.2f} eV")
        grid = np.arange(lo - pad * step, hi + (pad + 1) * step, step)
        xi, yi, wi = d[sel], resid[sel], 1.0 / sd_pts[sel]

        def model(p: np.ndarray, at: np.ndarray) -> np.ndarray:
            u = np.clip(grid - p[0], 0.0, None)
            curve = p[1] * np.convolve(u ** p[2], kernel, mode="same")
            return np.asarray(base(at)) + np.interp(at, grid, curve)

        lb, ub = np.array([lo - 0.5, 0.0, 0.3]), np.array([hi, np.inf, 3.0])
        p0 = np.clip(p0, lb + [0.01, 0.0, 0.01], ub - [0.01, 0.0, 0.01])
        res = least_squares(lambda p: (model(p, xi) - yi) * wi, p0, bounds=(lb, ub), x_scale="jac")
        return res, model, xi

    window = (max(0.5 * fwhm, eg0 - 1.0), eg0 + 2.5)
    sel0 = (d >= window[0]) & (d <= window[1])
    rise = float(np.max(resid[sel0] - np.asarray(base(d[sel0]))))
    res, model, xi = fit(window, np.array([eg0, max(rise, 1e-12) / 2.5, 1.0]))
    # once more, centred on the fitted threshold
    window = (max(0.5 * fwhm, float(res.x[0]) - 1.0), float(res.x[0]) + 2.5)
    res, model, xi = fit(window, res.x)
    if not res.success:
        raise REELSError(str(res.message))
    eg, amp, n = (float(v) for v in res.x)
    if n <= 0.31 or n >= 2.99:
        raise REELSError(f"the exponent ran to its bound ({n:.2f}); the onset is not a power law")
    if eg <= window[0] - 0.49:
        raise REELSError("the threshold ran below the fit window")
    err: float | None = None
    dof = max(xi.size - 3, 1)
    scale = float(res.fun @ res.fun) / dof
    if sd is not None:
        scale = max(scale, 1.0)
    try:
        cov = np.linalg.pinv(res.jac.T @ res.jac) * scale
        v = float(cov[0, 0])
        err = float(np.sqrt(v)) if np.isfinite(v) and v >= 0 else None
    except (np.linalg.LinAlgError, ValueError):
        err = None
    sel = (d >= window[0]) & (d <= window[1])
    return ThresholdFit(eg, err, n, amp, window, model(res.x, d[sel]), d[sel])
