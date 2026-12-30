"""Publication-style fit figures (PNG / SVG / PDF via Matplotlib).

Binding energy increases to the left, as is conventional for XPS.  Two figure styles
exist: ``"origin"`` (default) draws the graph the way OriginLab does: white canvas, a
black frame on all four sides with inward ticks, Arial-type labels, no grid, open
black data symbols, a red envelope and a boxed legend, matching the desktop
application's Origin-style plot; ``"classic"`` is the earlier look with a soft grid
and open left/bottom axes.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import TYPE_CHECKING, Any

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.font_manager as fm  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402
from matplotlib.ticker import AutoMinorLocator  # noqa: E402

from ..core.fitting import FitResult  # noqa: E402

if TYPE_CHECKING:
    from ..automation.band_offset import BandOffset
    from ..automation.reels import REELSResult
    from ..automation.ups import UPSResult
    from ..automation.valence_band import VBEdge
    from ..core.spectrum import Spectrum

# Colour-vision-safe categorical order; components take slots in fixed order.
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
INK = "#0b0b0b"
INK_SECONDARY = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
SURFACE = "#fcfcfb"

FIGURE_STYLES = ("origin", "classic")
DEFAULT_FIGURE_STYLE = "origin"
# Arial where it exists (Windows, macOS, Office installs), metric-compatible
# Liberation Sans on Linux, DejaVu Sans as the last resort so no font warning is
# raised.
ORIGIN_FONTS = ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"]

ORIGIN_RC: dict[str, Any] = {
    "font.family": "sans-serif",
    "font.sans-serif": ORIGIN_FONTS,
    "mathtext.fontset": "dejavusans",
    "axes.linewidth": 0.8,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
    "xtick.major.size": 4.0,
    "ytick.major.size": 4.0,
    "xtick.minor.size": 2.0,
    "ytick.minor.size": 2.0,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "legend.frameon": True,
    "legend.fancybox": False,
    "legend.edgecolor": "black",
    "legend.framealpha": 1.0,
}


@dataclass(frozen=True)
class _Look:
    surface: str
    raw: str
    background: str
    envelope: str
    residual: str
    sigma: str
    text: str
    fill_alpha: float


_ORIGIN = _Look(
    surface="#ffffff",
    raw="#000000",
    background="#7f7f7f",
    envelope="#d62728",
    residual="#000000",
    sigma="#d9d9d9",
    text="#000000",
    fill_alpha=0.25,
)
_CLASSIC = _Look(
    surface=SURFACE,
    raw=MUTED,
    background=MUTED,
    envelope=INK,
    residual=INK_SECONDARY,
    sigma=GRID,
    text=INK_SECONDARY,
    fill_alpha=0.18,
)


@lru_cache(maxsize=1)
def origin_font_family() -> str:
    """The first of :data:`ORIGIN_FONTS` installed here (``DejaVu Sans`` at worst).

    Resolved once so that artists can be given a single existing family: a list on
    an artist makes Matplotlib log a warning for every family it skips.
    """
    for name in ORIGIN_FONTS:
        try:
            fm.findfont(fm.FontProperties(family=name), fallback_to_default=False)
        except ValueError:
            continue
        return name
    return "DejaVu Sans"


def _rc(style: str) -> Any:
    """rcParams overrides for a style (typed loosely: Matplotlib's keys are literals)."""
    if style != "origin":
        return {}
    return {**ORIGIN_RC, "font.sans-serif": [origin_font_family(), *ORIGIN_FONTS]}


def _check_style(style: str) -> str:
    if style not in FIGURE_STYLES:
        raise ValueError(f"figure style must be one of {FIGURE_STYLES}, got {style!r}")
    return style


def _style_axes(ax: Any, style: str, surface: str) -> None:
    ax.set_facecolor(surface)
    if style == "origin":
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color("black")
            spine.set_linewidth(0.8)
        ax.tick_params(which="both", direction="in", top=True, right=True, colors="black")
        ax.tick_params(which="major", labelsize=9, length=4, width=0.8)
        ax.tick_params(which="minor", length=2, width=0.6)
        ax.minorticks_on()
        ax.grid(False)
    else:
        ax.grid(True, color=GRID, linewidth=0.6)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.tick_params(colors=INK_SECONDARY, labelsize=8)


def plot_fit(
    result: FitResult,
    path: str | Path | None = None,
    title: str = "",
    dpi: int = 200,
    figsize: tuple[float, float] = (6.4, 5.4),
    show_background: bool = True,
    annotate: bool = True,
    style: str = DEFAULT_FIGURE_STYLE,
) -> Figure:
    """Draw raw data, background, components, envelope and residual.

    ``style`` is ``"origin"`` (publication look, default) or ``"classic"``.
    """
    _check_style(style)
    with plt.rc_context(_rc(style)):
        return _plot_fit(result, path, title, dpi, figsize, show_background, annotate, style)


def _plot_fit(
    result: FitResult,
    path: str | Path | None,
    title: str,
    dpi: int,
    figsize: tuple[float, float],
    show_background: bool,
    annotate: bool,
    style: str,
) -> Figure:
    look = _ORIGIN if style == "origin" else _CLASSIC
    fig, (ax, axr) = plt.subplots(
        2, 1, figsize=figsize, sharex=True, gridspec_kw={"height_ratios": [4, 1], "hspace": 0.05}
    )
    fig.patch.set_facecolor(look.surface)
    draw_fit(fig, ax, axr, result, title, show_background, annotate, style)
    if path is not None:
        fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor=look.surface)
        plt.close(fig)
    return fig


def draw_fit(
    fig: Figure,
    ax: Any,
    axr: Any,
    result: FitResult,
    title: str = "",
    show_background: bool = True,
    annotate: bool = True,
    style: str = DEFAULT_FIGURE_STYLE,
) -> None:
    """Draw a fit into existing axes (``ax`` data, ``axr`` residual, sharing x)."""
    look = _ORIGIN if style == "origin" else _CLASSIC
    # Fonts are set on the artists too, not only through rcParams: a figure returned
    # without saving is drawn after the rc context has ended.
    family = origin_font_family() if style == "origin" else None
    font: dict[str, Any] = {"fontfamily": family} if family else {}
    for a in (ax, axr):
        _style_axes(a, style, look.surface)
        if family:
            a.tick_params(labelfontfamily=family)

    x = result.x
    bg = result.background_total
    ax.plot(
        x,
        result.y,
        "o",
        ms=3.0 if style == "origin" else 2.5,
        mfc="none",
        mec=look.raw,
        mew=0.7,
        label="Raw",
        zorder=2,
    )
    if show_background and (
        result.background.spec.type != "none" or result.settings.refine_linear_background
    ):
        label = f"Background ({result.background.spec.type}"
        label += " + linear)" if result.settings.refine_linear_background else ")"
        ax.plot(x, bg, "--", color=look.background, lw=1.0, label=label, zorder=3)

    majors = result.majors()
    for c in result.components:
        parent_index = next(j for j, m in enumerate(majors) if m.parent == c.parent)
        color = SERIES[parent_index % len(SERIES)]
        if c.values is None:
            continue
        y = c.values + bg
        if c.is_minor:
            ax.plot(x, y, color=color, lw=1.0, ls=":", zorder=4)
        else:
            ax.fill_between(x, bg, y, color=color, alpha=look.fill_alpha, lw=0, zorder=3)
            ax.plot(x, y, color=color, lw=1.2, label=c.label, zorder=4)
            if annotate:
                ax.annotate(
                    f"{c.center:.2f}",
                    (c.center, c.height + bg[int(np.argmin(np.abs(x - c.center)))]),
                    textcoords="offset points",
                    xytext=(0, 4),
                    ha="center",
                    fontsize=7,
                    color=look.text,
                    **font,
                )
    ax.plot(x, result.model, color=look.envelope, lw=1.4, label="Envelope", zorder=5)
    ax.set_ylabel(f"Intensity ({_unit_label(result)})", fontsize=9, color=look.text, **font)
    legend_kwargs: dict[str, Any] = {"loc": "upper left"}
    if style == "origin":
        legend_kwargs.update(
            frameon=True,
            edgecolor="black",
            framealpha=1.0,
            fancybox=False,
            prop={"family": family, "size": 7},
        )
    else:
        legend_kwargs.update(frameon=False, fontsize=7)
    ax.legend(**legend_kwargs)
    if title:
        ax.set_title(title, fontsize=10, color=look.text, loc="left", **font)
    stats = result.stats
    ax.text(
        0.99,
        0.98,
        f"reduced chi-sq = {stats.redchi:.3g}\nAICc = {stats.aicc:.1f}",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=7,
        color=look.text,
        **font,
    )

    axr.axhline(0, color=look.background, lw=0.8)
    if result.sigma is not None:
        axr.fill_between(x, -result.sigma, result.sigma, color=look.sigma, lw=0, label="±1σ")
    axr.plot(x, result.residual, color=look.residual, lw=0.9)
    axr.set_ylabel("Residual", fontsize=8, color=look.text, **font)
    axr.set_xlabel("Binding energy (eV)", fontsize=9, color=look.text, **font)
    axr.invert_xaxis()
    fig.align_ylabels([ax, axr])


def _unit_label(result: FitResult) -> str:
    return "counts" if result.stats.weighted else "a.u."


def plot_candidates(
    selection: Any,
    path: str | Path | None = None,
    dpi: int = 150,
    style: str = DEFAULT_FIGURE_STYLE,
) -> Figure:
    """Information criterion versus component count."""
    _check_style(style)
    look = _ORIGIN if style == "origin" else _CLASSIC
    with plt.rc_context(_rc(style)):
        fig, ax = plt.subplots(figsize=(4.2, 2.8))
        fig.patch.set_facecolor(look.surface)
        _style_axes(ax, style, look.surface)
        ns = [c.n_components for c in selection.candidates]
        vals = [c.criterion_value for c in selection.candidates]
        ok = [c.physical_ok for c in selection.candidates]
        ax.plot(ns, vals, "-", color=look.background, lw=1)
        for n, v, good in zip(ns, vals, ok):
            ax.plot(n, v, "o", color=SERIES[0] if good else SERIES[7], ms=6)
        if selection.best is not None:
            ax.plot(
                selection.best.n_components,
                selection.best.criterion_value,
                "o",
                mfc="none",
                mec=look.text,
                ms=11,
                mew=1.2,
            )
        ax.set_xlabel("Number of components", fontsize=9)
        ax.set_ylabel(
            selection.candidates[0].criterion.upper() if selection.candidates else "criterion",
            fontsize=9,
        )
        ax.set_xticks(ns)
        if style == "origin":
            ax.minorticks_off()
        if path is not None:
            fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor=look.surface)
            plt.close(fig)
        return fig


def plot_series(
    frame: Any,
    path: str | Path | None = None,
    title: str = "",
    dpi: int = 200,
    style: str = DEFAULT_FIGURE_STYLE,
) -> Figure:
    """Atomic percent of every element against the sample order (a depth profile or a
    series), from :func:`xps_autofit.automation.series.composition_series`."""
    from ..automation.series import sample_labels, series_elements

    _check_style(style)
    look = _ORIGIN if style == "origin" else _CLASSIC
    family = origin_font_family() if style == "origin" else None
    font: dict[str, Any] = {"fontfamily": family} if family else {}
    with plt.rc_context(_rc(style)):
        n = len(frame.index)
        fig, ax = plt.subplots(figsize=(max(4.8, 0.55 * n + 2.5), 3.8))
        fig.patch.set_facecolor(look.surface)
        _style_axes(ax, style, look.surface)
        if family:
            ax.tick_params(labelfontfamily=family)
        x = frame["index"].to_numpy(dtype=float)
        for k, el in enumerate(series_elements(frame)):
            y = frame[f"{el} at%"].to_numpy(dtype=float)
            err = frame[f"{el} err"].to_numpy(dtype=float) if f"{el} err" in frame else None
            color = SERIES[k % len(SERIES)]
            ax.errorbar(
                x,
                y,
                yerr=err,
                color=color,
                marker="o",
                ms=5,
                mfc="white" if style == "origin" else color,
                lw=1.2,
                capsize=2.5,
                label=el,
            )
        ax.set_xticks(x)
        labels = [str(s) for s in frame["sample"]]
        rotate = max((len(s) for s in labels), default=0) * n > 60
        ax.set_xticklabels(
            sample_labels(frame), rotation=45 if rotate else 0, ha="right" if rotate else "center"
        )
        ax.set_xlabel("Sample", fontsize=9, color=look.text, **font)
        ax.set_ylabel("Atomic concentration (%)", fontsize=9, color=look.text, **font)
        ax.set_ylim(bottom=0)
        if style == "origin":
            ax.minorticks_off()
            ax.tick_params(axis="y", which="minor", left=True, right=True)
            ax.yaxis.set_minor_locator(AutoMinorLocator())
        legend_kwargs: dict[str, Any] = {"loc": "best"}
        if style == "origin":
            legend_kwargs.update(
                frameon=True, edgecolor="black", fancybox=False, prop={"family": family, "size": 8}
            )
        else:
            legend_kwargs.update(frameon=False, fontsize=8)
        ax.legend(**legend_kwargs)
        if title:
            ax.set_title(title, fontsize=10, color=look.text, loc="left", **font)
        fig.tight_layout()
        if path is not None:
            fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor=look.surface)
            plt.close(fig)
        return fig


def plot_vb_edge(
    spectrum: Spectrum,
    edge: VBEdge,
    path: str | Path | None = None,
    title: str = "",
    dpi: int = 200,
    style: str = DEFAULT_FIGURE_STYLE,
) -> Figure:
    """A valence-band spectrum with the edge and baseline lines of
    :func:`xps_autofit.automation.valence_band.find_vb_edge` and the VBM marked."""
    _check_style(style)
    look = _ORIGIN if style == "origin" else _CLASSIC
    with plt.rc_context(_rc(style)):
        fig, ax = plt.subplots(figsize=(5.2, 3.8))
        draw_vb_edge(fig, ax, spectrum, edge, title, style)
        fig.tight_layout()
        if path is not None:
            fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor=look.surface)
            plt.close(fig)
        return fig


def draw_vb_edge(
    fig: Figure,
    ax: Any,
    spectrum: Spectrum,
    edge: VBEdge,
    title: str = "",
    style: str = DEFAULT_FIGURE_STYLE,
) -> None:
    """Draw the valence-band figure into ``ax`` (used by :func:`plot_vb_edge` and the
    PDF report)."""
    draw_edge(
        fig,
        ax,
        spectrum,
        edge.edge,
        edge.baseline,
        edge.vbm,
        edge.vbm_err,
        "VBM",
        title,
        style,
    )


def value_with_error(value: float, err: float | None) -> str:
    """``4.38 ± 0.02``; three decimals when the error is below 0.01."""
    if err is None:
        return f"{value:.2f}"
    if err < 0.01:
        return f"{value:.3f} ± {err:.3f}"
    return f"{value:.2f} ± {err:.2f}"


def draw_edge(
    fig: Figure,
    ax: Any,
    spectrum: Spectrum,
    edge_line: Any,
    base_line: Any,
    x0: float,
    err: float | None,
    label: str,
    title: str = "",
    style: str = DEFAULT_FIGURE_STYLE,
    *,
    xlim: tuple[float, float] | None = None,
    scale: float = 1.0,
    edge_name: str = "Leading edge",
    legend: bool = True,
) -> None:
    """Raw points, the edge and baseline lines (:class:`~xps_autofit.automation.edges.
    Line`) drawn up to their intersection ``x0`` and a dashed marker labelled
    ``label`` there; ``xlim`` (low, high binding energy) zooms in, ``scale`` sets how
    far the lines run past ``x0`` (1 = 0.8 eV)."""
    _check_style(style)
    look = _ORIGIN if style == "origin" else _CLASSIC
    family = origin_font_family() if style == "origin" else None
    font: dict[str, Any] = {"fontfamily": family} if family else {}
    x = np.asarray(spectrum.energy, dtype=float)
    y = np.asarray(spectrum.intensity, dtype=float)
    if xlim is not None:
        keep = (x >= min(xlim)) & (x <= max(xlim))
        if keep.sum() >= 2:
            x, y = x[keep], y[keep]
    fig.patch.set_facecolor(look.surface)
    _style_axes(ax, style, look.surface)
    if family:
        ax.tick_params(labelfontfamily=family)
    ax.plot(
        x,
        y,
        "o",
        ms=2.6,
        mfc="none" if style == "origin" else look.raw,
        mec=look.raw,
        mew=0.6,
        label="Raw",
    )
    # +1: the edge lies at higher binding energy than x0 (valence band), -1: lower
    side = 1.0 if 0.5 * (edge_line.lo + edge_line.hi) > x0 else -1.0
    k = scale
    if side > 0:
        b_start = min(base_line.lo, x0) - 0.3 * k
        e_end = edge_line.hi + 0.6 * k
    else:
        b_start = max(base_line.hi, x0) + 0.3 * k
        e_end = edge_line.lo - 0.6 * k
    xb = np.linspace(b_start, x0 + side * 0.8 * k, 50)
    xe = np.linspace(x0 - side * 0.1 * k, e_end, 50)
    ax.plot(xb, base_line(xb), color=SERIES[1], lw=1.3, label="Baseline")
    ax.plot(xe, edge_line(xe), color=SERIES[0], lw=1.3, label=edge_name)
    ax.axvline(x0, color=look.text, lw=0.8, ls="--")
    ax.annotate(
        f"{label} {value_with_error(x0, err)} eV",
        (x0, float(base_line(x0))),
        xytext=(8 * side, 40),
        textcoords="offset points",
        ha="left" if side > 0 else "right",
        fontsize=8,
        color=look.text,
        arrowprops={"arrowstyle": "-", "color": look.text, "lw": 0.6},
        **font,
    )
    ax.set_xlim(float(x.max()), float(x.min()))  # binding energy decreasing to the right
    span = float(np.max(y) - np.min(y))
    ax.set_ylim(float(np.min(y)) - 0.05 * span, float(np.max(y)) + 0.08 * span)
    ax.set_xlabel("Binding energy (eV)", fontsize=9, color=look.text, **font)
    unit = spectrum.intensity_unit or "counts"
    ax.set_ylabel(f"Intensity ({unit})", fontsize=9, color=look.text, **font)
    if style == "origin":
        ax.xaxis.set_minor_locator(AutoMinorLocator())
        ax.yaxis.set_minor_locator(AutoMinorLocator())
    if legend:
        legend_kwargs: dict[str, Any] = {"loc": "upper right" if side > 0 else "upper left"}
        if style == "origin":
            legend_kwargs.update(
                frameon=True,
                edgecolor="black",
                fancybox=False,
                prop={"family": family, "size": 8},
            )
        else:
            legend_kwargs.update(frameon=False, fontsize=8)
        ax.legend(**legend_kwargs)
    if title:
        ax.set_title(title, fontsize=10, color=look.text, loc="left", **font)


def ups_windows(result: UPSResult) -> tuple[tuple[float, float], tuple[float, float] | None]:
    """Binding-energy windows of the two UPS panels: the cutoff and the valence edge."""
    spec = result.spectrum
    assert spec is not None
    lo, hi = spec.range
    cut = (max(lo, min(result.se_maximum - 1.0, result.cutoff - 2.0)), hi)
    vb = None
    if result.valence is not None:
        vb = (lo, min(hi, result.valence.vbm + 5.0))
    return cut, vb


def draw_ups(
    fig: Figure,
    ax_cut: Any,
    ax_vb: Any,
    result: UPSResult,
    title: str = "",
    style: str = DEFAULT_FIGURE_STYLE,
) -> None:
    """The secondary-electron cutoff (``ax_cut``) and the valence edge (``ax_vb``) of
    :func:`xps_autofit.automation.ups.find_ups`."""
    spec = result.spectrum
    if spec is None:
        raise ValueError("the UPS result carries no spectrum")
    cut, vb = ups_windows(result)
    draw_edge(
        fig,
        ax_cut,
        spec,
        result.edge,
        result.baseline,
        result.cutoff,
        result.cutoff_err,
        "cutoff",
        f"{title + ': ' if title else ''}work function "
        f"{value_with_error(result.work_function, result.cutoff_err)} eV",
        style,
        xlim=cut,
        scale=0.4,
        edge_name="Cutoff edge",
    )
    if result.valence is None:
        ax_vb.axis("off")
        ax_vb.text(0.5, 0.5, "no valence-band edge found", ha="center", transform=ax_vb.transAxes)
        return
    v = result.valence
    ie = result.ionization_energy
    assert ie is not None
    ie_txt = value_with_error(ie, result.ionization_energy_err)
    draw_edge(
        fig,
        ax_vb,
        spec,
        v.edge,
        v.baseline,
        v.vbm,
        v.vbm_err,
        "VBM",
        f"ionization energy {ie_txt} eV",
        style,
        xlim=vb,
    )


def plot_ups(
    result: UPSResult,
    path: str | Path | None = None,
    title: str = "",
    dpi: int = 200,
    style: str = DEFAULT_FIGURE_STYLE,
) -> Figure:
    """Two panels: the cutoff with its lines and the work function, the valence edge
    with its lines and the ionization energy."""
    _check_style(style)
    look = _ORIGIN if style == "origin" else _CLASSIC
    with plt.rc_context(_rc(style)):
        fig, (ax_cut, ax_vb) = plt.subplots(1, 2, figsize=(9.6, 3.8))
        draw_ups(fig, ax_cut, ax_vb, result, title, style)
        fig.tight_layout()
        if path is not None:
            fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor=look.surface)
            plt.close(fig)
        return fig


def reels_onset_window(result: REELSResult) -> tuple[float, float]:
    """Energy-loss range of the onset panel."""
    d = result.loss
    lo = max(float(d[0]), result.band_gap - 2.5, result.elastic_fwhm)
    hi = min(float(d[-1]), result.edge.hi + 2.5)
    return lo, hi


def _legend(ax: Any, style: str, loc: str) -> None:
    family = origin_font_family() if style == "origin" else None
    kwargs: dict[str, Any] = {"loc": loc}
    if style == "origin":
        kwargs.update(
            frameon=True, edgecolor="black", fancybox=False, prop={"family": family, "size": 8}
        )
    else:
        kwargs.update(frameon=False, fontsize=8)
    ax.legend(**kwargs)


def draw_reels(
    fig: Figure,
    ax_all: Any,
    ax_on: Any,
    result: REELSResult,
    title: str = "",
    style: str = DEFAULT_FIGURE_STYLE,
) -> None:
    """The loss spectrum with the subtracted elastic tail on a log scale (``ax_all``)
    and the onset with its lines and the threshold fit (``ax_on``) of
    :func:`xps_autofit.automation.reels.find_reels`."""
    _check_style(style)
    look = _ORIGIN if style == "origin" else _CLASSIC
    family = origin_font_family() if style == "origin" else None
    font: dict[str, Any] = {"fontfamily": family} if family else {}
    fig.patch.set_facecolor(look.surface)
    d, y = result.loss, result.intensity
    for ax in (ax_all, ax_on):
        _style_axes(ax, style, look.surface)
        if family:
            ax.tick_params(labelfontfamily=family)
        ax.set_xlabel("Energy loss (eV)", fontsize=9, color=look.text, **font)
    ax_all.set_ylabel("Intensity (counts)", fontsize=9, color=look.text, **font)
    mirrored = result.background == "mirror"
    ax_on.set_ylabel(
        "Intensity - elastic tail" if mirrored else "Intensity (counts)",
        fontsize=9,
        color=look.text,
        **font,
    )

    pos = y > 0
    ax_all.semilogy(d[pos], y[pos], color=look.raw, lw=0.8, label="Spectrum")
    if result.background == "mirror":
        tail = result.elastic_tail
        show = (d > 0) & (tail > 0)
        ax_all.semilogy(
            d[show], tail[show], color=SERIES[1], lw=1.0, ls="--", label="Mirrored elastic peak"
        )
    ax_all.axvline(result.band_gap, color=look.text, lw=0.8, ls="--")
    if result.loss_maximum is not None:
        ax_all.axvline(result.loss_maximum, color=look.background, lw=0.6, ls=":")
    beam = f", beam {result.primary_energy:.0f} eV" if result.primary_energy else ""
    ax_all.set_title(
        f"{title + ': ' if title else ''}elastic FWHM {result.elastic_fwhm:.2f} eV{beam}",
        fontsize=10,
        color=look.text,
        loc="left",
        **font,
    )
    _legend(ax_all, style, "upper right")

    lo, hi = reels_onset_window(result)
    keep = (d >= lo) & (d <= hi)
    r = result.residual
    ax_on.plot(
        d[keep],
        r[keep],
        "o",
        ms=2.6,
        mfc="none" if style == "origin" else look.raw,
        mec=look.raw,
        mew=0.6,
        label="Raw - tail" if mirrored else "Raw",
    )
    eg, edge, base = result.band_gap, result.edge, result.baseline
    xb = np.linspace(lo, eg + 0.3, 40)
    xe = np.linspace(eg - 0.1, edge.hi + 0.6, 40)
    ax_on.plot(xb, base(xb), color=SERIES[1], lw=1.3, label="Baseline")
    ax_on.plot(xe, edge(xe), color=SERIES[0], lw=1.3, label="Onset line")
    t = result.threshold
    if t is not None:
        ax_on.plot(
            t.curve_loss,
            t.curve,
            color=SERIES[2],
            lw=1.2,
            ls="--",
            label=f"Threshold fit (n = {t.exponent:.2f})",
        )
        ax_on.axvline(t.band_gap, color=SERIES[2], lw=0.7, ls=":")
    ax_on.axvline(eg, color=look.text, lw=0.8, ls="--")
    rk = r[keep]
    span = float(np.max(rk) - np.min(rk)) or 1.0
    ax_on.set_ylim(float(np.min(rk)) - 0.05 * span, float(np.max(rk)) + 0.1 * span)
    ax_on.set_xlim(lo, hi)
    ax_on.annotate(
        f"Eg {value_with_error(eg, result.band_gap_err)} eV",
        (eg, float(base(eg))),
        xytext=(-10, 30),
        textcoords="offset points",
        ha="right",
        fontsize=8,
        color=look.text,
        arrowprops={"arrowstyle": "-", "color": look.text, "lw": 0.6},
        **font,
    )
    gap_txt = f"band gap {value_with_error(eg, result.band_gap_err)} eV"
    if t is not None:
        gap_txt += f" (fit {t.band_gap:.2f})"
    ax_on.set_title(gap_txt, fontsize=10, color=look.text, loc="left", **font)
    _legend(ax_on, style, "upper left")
    if style == "origin":
        for ax in (ax_all, ax_on):
            ax.xaxis.set_minor_locator(AutoMinorLocator())
        ax_on.yaxis.set_minor_locator(AutoMinorLocator())


def plot_reels(
    result: REELSResult,
    path: str | Path | None = None,
    title: str = "",
    dpi: int = 200,
    style: str = DEFAULT_FIGURE_STYLE,
) -> Figure:
    """Two panels: the loss spectrum (log scale) with the mirrored elastic peak, and
    the onset with its lines, the band gap and the threshold fit."""
    _check_style(style)
    look = _ORIGIN if style == "origin" else _CLASSIC
    with plt.rc_context(_rc(style)):
        fig, (ax_all, ax_on) = plt.subplots(1, 2, figsize=(9.6, 3.8))
        draw_reels(fig, ax_all, ax_on, result, title, style)
        fig.tight_layout()
        if path is not None:
            fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor=look.surface)
            plt.close(fig)
        return fig


def plot_band_alignment(
    offset: BandOffset,
    path: str | Path | None = None,
    title: str = "",
    dpi: int = 200,
    style: str = DEFAULT_FIGURE_STYLE,
) -> Figure:
    """Band diagram of a Kraut band offset: the valence (and, with both gaps,
    conduction) band edges of A (left) and B (right) on one energy scale, zero at
    the VBM of B, with the offsets marked at the interface."""
    _check_style(style)
    look = _ORIGIN if style == "origin" else _CLASSIC
    family = origin_font_family() if style == "origin" else None
    font: dict[str, Any] = {"fontfamily": family} if family else {}
    dv = offset.valence_offset
    va, vb = dv, 0.0
    gaps = offset.a.gap is not None and offset.b.gap is not None
    ca = va + offset.a.gap.value if gaps and offset.a.gap else None
    cb = vb + offset.b.gap.value if gaps and offset.b.gap else None
    top = max(v for v in (va, vb, ca, cb) if v is not None) + 0.8
    bottom = min(va, vb) - 1.2
    with plt.rc_context(_rc(style)):
        fig, ax = plt.subplots(figsize=(4.8, 4.2))
        fig.patch.set_facecolor(look.surface)
        _style_axes(ax, style, look.surface)
        if family:
            ax.tick_params(labelfontfamily=family)
        for x0, x1, v, c, name in (
            (0.0, 1.0, va, ca, offset.a.name),
            (1.0, 2.0, vb, cb, offset.b.name),
        ):
            ax.fill_between([x0, x1], bottom, v, color=SERIES[0], alpha=0.25, lw=0)
            ax.plot([x0, x1], [v, v], color=SERIES[0], lw=1.6)
            if c is not None:
                ax.fill_between([x0, x1], c, top, color=SERIES[1], alpha=0.25, lw=0)
                ax.plot([x0, x1], [c, c], color=SERIES[1], lw=1.6)
                ax.text(
                    0.5 * (x0 + x1),
                    0.5 * (v + c),
                    f"Eg {c - v:.2f} eV",
                    ha="center",
                    va="center",
                    fontsize=8,
                    color=look.text,
                    **font,
                )
            ax.text(
                0.5 * (x0 + x1),
                top - 0.25,
                name,
                ha="center",
                va="top",
                fontsize=10,
                color=look.text,
                weight="bold",
                **font,
            )
        ax.axvline(1.0, color=look.text, lw=0.6, ls=":")

        def offset_arrow(y0: float, y1: float, text: str, dy: float) -> None:
            ax.annotate(
                "",
                (1.0, y1),
                (1.0, y0),
                arrowprops={"arrowstyle": "<->", "lw": 0.8, "color": look.text},
            )
            ax.text(
                1.05, 0.5 * (y0 + y1) + dy, text, fontsize=8, va="center", color=look.text, **font
            )

        offset_arrow(vb, va, f"ΔEv {dv:+.2f} ± {offset.valence_offset_err:.2f} eV", 0.0)
        dc = offset.conduction_offset
        if dc is not None and ca is not None and cb is not None:
            err_c = offset.conduction_offset_err or 0.0
            offset_arrow(cb, ca, f"ΔEc {dc:+.2f} ± {err_c:.2f} eV", 0.0)
        ax.set_xlim(0.0, 2.0)
        ax.set_ylim(bottom, top)
        ax.set_xticks([])
        ax.set_ylabel(
            f"Energy relative to the VBM of {offset.b.name} (eV)",
            fontsize=9,
            color=look.text,
            **font,
        )
        if style == "origin":
            ax.yaxis.set_minor_locator(AutoMinorLocator())
        label = title or (offset.alignment or "valence-band offset")
        ax.set_title(label, fontsize=10, color=look.text, loc="left", **font)
        fig.tight_layout()
        if path is not None:
            fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor=look.surface)
            plt.close(fig)
        return fig
