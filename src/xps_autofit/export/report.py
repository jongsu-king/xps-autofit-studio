"""A PDF report of one sample: summary, composition and one page per fitted region.

Page 1 lists the file, the recipe, the software version and date, every region with
its status, component count, background / line shape, reduced chi-square and quality
grade, and the composition with the source of each sensitivity factor.  Each
following page shows the region's fit in the figure style of the exports (Origin-
style by default) above its component table and the selection notes.  The report
is generated from the same results as the other exports, so it reproduces nothing
on its own: it is the page to print, attach or file next to the project files.
"""

from __future__ import annotations

import textwrap
from collections.abc import Sequence
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import TYPE_CHECKING, Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

from .. import __version__  # noqa: E402
from ..core.fitting import FitResult  # noqa: E402
from ..core.quantification import WITHHELD, QuantResult  # noqa: E402
from .plots import (  # noqa: E402
    DEFAULT_FIGURE_STYLE,
    _check_style,
    _rc,
    draw_fit,
    draw_reels,
    draw_ups,
    draw_vb_edge,
    origin_font_family,
    value_with_error,
)

if TYPE_CHECKING:
    from ..automation.reels import REELSResult
    from ..automation.ups import UPSResult
    from ..automation.valence_band import VBEdge
    from ..core.spectrum import Spectrum

A4 = (8.27, 11.69)
"""Portrait page size in inches."""


@dataclass
class ReportRegion:
    """One fitted region of the sample."""

    name: str
    result: FitResult
    status: str = "ok"
    variant: str = ""
    grade: str | None = None
    spectrum_name: str = ""
    notes: list[str] = field(default_factory=list)
    assignments: dict[str, str] = field(default_factory=dict)
    """Component label -> suggested chemical state (shown in the table)."""


@dataclass
class ReportVB:
    """One valence-band maximum of the sample (``report: vbm`` or the app's action)."""

    name: str
    spectrum: Spectrum
    edge: VBEdge
    spectrum_name: str = ""


@dataclass
class ReportUPS:
    """One UPS reading of the sample (``report: ups`` or the app's action)."""

    name: str
    result: UPSResult
    spectrum_name: str = ""


@dataclass
class ReportREELS:
    """One REELS band gap of the sample (``report: reels`` or the app's action)."""

    name: str
    result: REELSResult
    spectrum_name: str = ""


def reels_rows(readings: Sequence[ReportREELS]) -> list[list[str]]:
    rows = []
    for g in readings:
        r = g.result
        t = r.threshold
        rows.append(
            [
                g.name,
                value_with_error(r.band_gap, r.band_gap_err),
                "-" if t is None else value_with_error(t.band_gap, t.band_gap_err),
                "-" if t is None else f"{t.exponent:.2f}",
                f"{r.elastic_fwhm:.2f}",
                "-" if r.loss_maximum is None else f"{r.loss_maximum:.1f}",
            ]
        )
    return rows


def ups_rows(readings: Sequence[ReportUPS]) -> list[list[str]]:
    rows = []
    for u in readings:
        r = u.result
        ie = r.ionization_energy
        rows.append(
            [
                u.name,
                value_with_error(r.work_function, r.cutoff_err),
                "-" if ie is None else value_with_error(ie, r.ionization_energy_err),
                f"{r.cutoff:.3f}",
                "-" if r.valence is None else f"{r.valence.vbm:.3f}",
                f"{r.photon_energy:.3f}",
            ]
        )
    return rows


def vb_rows(bands: Sequence[ReportVB]) -> list[list[str]]:
    rows = []
    for b in bands:
        e = b.edge
        rows.append(
            [
                b.name,
                f"{e.vbm:.3f}",
                f"{e.vbm_err:.3f}" if e.vbm_err is not None else "-",
                f"{e.window_spread:.3f}" if e.window_spread is not None else "-",
                f"{e.edge.lo:.2f} - {e.edge.hi:.2f}",
                f"{e.band_maximum:.2f}",
            ]
        )
    return rows


def summary_rows(regions: Sequence[ReportRegion]) -> list[list[str]]:
    rows = []
    for r in regions:
        s = r.result.stats
        rows.append(
            [
                r.name,
                r.status,
                str(len(r.result.majors())),
                r.variant or f"{r.result.background.spec.type}/{r.result.settings.shape}",
                f"{s.redchi:.3g}",
                r.grade or "-",
            ]
        )
    return rows


def composition_rows(quant: QuantResult | None) -> list[list[str]]:
    if quant is None:
        return []
    rows = []
    for e in quant.entries:
        pct = "-" if e.atomic_percent is None else f"{e.atomic_percent:.2f}"
        err = "-" if e.atomic_percent_std is None else f"{e.atomic_percent_std:.2f}"
        rsf = "-" if e.rsf is None else f"{e.rsf:.4g}"
        rows.append([e.label, pct, err, rsf, e.rsf_source or "-"])
    return rows


def component_rows(region: ReportRegion) -> list[list[str]]:
    rows = []
    for c in region.result.components:
        rows.append(
            [
                ("  " if c.is_minor else "") + c.label,
                f"{c.center:.3f}",
                "-" if c.center_err is None else f"{c.center_err:.3f}",
                f"{c.fwhm:.3f}",
                f"{c.area:.4g}",
                "-" if c.area_err is None else f"{c.area_err:.3g}",
                "-"
                if c.component_fraction is None or c.is_minor
                else f"{c.component_fraction:.1f}",
                "" if c.is_minor else region.assignments.get(c.label, ""),
            ]
        )
    return rows


def _table(ax: Any, header: list[str], rows: list[list[str]], font: dict[str, Any]) -> float:
    """Draw a table at the top of ``ax``; return its lower edge in axes coordinates."""
    ax.axis("off")
    if not rows:
        ax.text(0.0, 0.9, "(none)", transform=ax.transAxes, fontsize=8, **font)
        return 0.85
    # column widths follow the longest entry, so long names are not cut
    longest = [max(len(str(v)) for v in col) for col in zip(header, *rows)]
    total = float(sum(max(n, 4) for n in longest))
    widths = [max(n, 4) / total for n in longest]
    table = ax.table(
        cellText=rows, colLabels=header, loc="upper left", cellLoc="left", colWidths=widths
    )
    table.auto_set_font_size(False)
    table.set_fontsize(7.5)
    table.scale(1.0, 1.25)
    for (r, _c), cell in table.get_celld().items():
        cell.set_linewidth(0.4)
        if font:
            cell.get_text().set_fontfamily(font["fontfamily"])
        if r == 0:
            cell.set_text_props(weight="bold")
            cell.set_facecolor("#eeeeee")
    box = table.get_window_extent(ax.figure.canvas.get_renderer())
    return float(box.transformed(ax.transAxes.inverted()).y0)


def _page_title(spectrum_name: str, region: str) -> str:
    """ "<spectrum> - <region>", or the spectrum name alone when it names the region."""
    if not spectrum_name:
        return region
    if region and region.lower() in spectrum_name.lower():
        return spectrum_name
    return f"{spectrum_name} - {region}"


def _table_height(n_rows: int) -> float:
    """Figure fraction a table of ``n_rows`` (plus header) needs on an A4 page."""
    return 0.02 + 0.021 * (n_rows + 1)


def write_report(
    path: str | Path,
    regions: Sequence[ReportRegion],
    composition: QuantResult | None = None,
    sample: str = "",
    source: str = "",
    recipe: str = "",
    style: str = DEFAULT_FIGURE_STYLE,
    valence_bands: Sequence[ReportVB] = (),
    ups: Sequence[ReportUPS] = (),
    reels: Sequence[ReportREELS] = (),
    charge_note: str = "",
) -> Path:
    """Write the PDF and return its path: one summary page, one page per fitted region,
    one per valence-band maximum, one per UPS reading and one per REELS band gap.
    ``charge_note`` (a charge correction in doubt) goes above the tables."""
    _check_style(style)
    p = Path(path)
    family = origin_font_family() if style == "origin" else None
    font: dict[str, Any] = {"fontfamily": family} if family else {}
    stamp = datetime.now(UTC).strftime("%Y-%m-%d %H:%M UTC")
    with plt.rc_context(_rc(style)), PdfPages(p) as pdf:
        # ---- page 1: summary and composition
        fig = plt.figure(figsize=A4)
        fig.text(0.07, 0.95, sample or "XPS report", fontsize=16, weight="bold", **font)
        src = Path(source) if source else None
        folder = ""
        if src is not None and src.parent.parts:
            parts = src.parent.parts[-2:]
            folder = ("..." if len(src.parent.parts) > 2 else "") + "/".join(parts)
        lines = [
            f"File: {src.name}" + (f"  (folder {folder})" if folder else "") if src else "",
            f"Recipe: {recipe}" if recipe else "",
            f"XPS AutoFit Studio {__version__}, {stamp}",
            *textwrap.wrap(charge_note[:1].upper() + charge_note[1:], 105),
        ]
        y = 0.925
        for line in filter(None, lines):
            fig.text(0.07, y, line, fontsize=9, **font)
            y -= 0.018
        fig.text(0.07, y - 0.012, "Regions", fontsize=11, weight="bold", **font)
        rows = summary_rows(regions)
        h = _table_height(len(rows))
        ax = fig.add_axes((0.07, y - 0.025 - h, 0.86, h))
        _table(
            ax,
            ["Region", "Status", "n", "Background / shape", "Reduced chi-sq", "Grade"],
            rows,
            font,
        )
        y2 = y - 0.025 - h - 0.04
        held = composition is not None and composition.status == WITHHELD
        heading = "Composition (withheld)" if held else "Composition"
        fig.text(0.07, y2, heading, fontsize=11, weight="bold", **font)
        crow = composition_rows(composition)
        h2 = _table_height(len(crow))
        ax = fig.add_axes((0.07, y2 - 0.013 - h2, 0.86, h2))
        _table(ax, ["Region", "Atomic %", "+/-", "RSF", "RSF source"], crow, font)
        if composition is not None:
            status = composition.status + (f" - {composition.note}" if composition.note else "")
            fig.text(0.07, y2 - 0.03 - h2, status[:400], fontsize=7, wrap=True, **font)
        if valence_bands:
            y3 = y2 - 0.013 - h2 - 0.09
            fig.text(0.07, y3, "Valence band", fontsize=11, weight="bold", **font)
            vrows = vb_rows(valence_bands)
            h3 = _table_height(len(vrows))
            ax = fig.add_axes((0.07, y3 - 0.013 - h3, 0.86, h3))
            _table(
                ax,
                ["Region", "VBM (eV)", "+/-", "Window spread", "Edge (eV)", "Band max. (eV)"],
                vrows,
                font,
            )
            fig.text(
                0.07,
                y3 - 0.03 - h3,
                "Linear extrapolation of the leading edge onto the baseline.",
                fontsize=7,
                **font,
            )
            y2, h2 = y3 + 0.03, h3 + 0.05
        if ups:
            y4 = y2 - 0.013 - h2 - 0.09
            fig.text(0.07, y4, "UPS", fontsize=11, weight="bold", **font)
            urows = ups_rows(ups)
            h4 = _table_height(len(urows))
            ax = fig.add_axes((0.07, y4 - 0.013 - h4, 0.86, h4))
            _table(
                ax,
                ["Region", "Work function (eV)", "Ionization energy (eV)", "Cutoff", "VBM", "h nu"],
                urows,
                font,
            )
            fig.text(
                0.07,
                y4 - 0.03 - h4,
                "Work function = h nu - secondary-electron cutoff; ionization energy = h nu - "
                "(cutoff - VBM); binding energies referenced to the Fermi level.",
                fontsize=7,
                **font,
            )
            y2, h2 = y4 + 0.03, h4 + 0.05
        if reels:
            y5 = y2 - 0.013 - h2 - 0.09
            fig.text(0.07, y5, "REELS", fontsize=11, weight="bold", **font)
            grows = reels_rows(reels)
            h5 = _table_height(len(grows))
            ax = fig.add_axes((0.07, y5 - 0.013 - h5, 0.86, h5))
            _table(
                ax,
                [
                    "Region",
                    "Band gap (eV)",
                    "Threshold fit",
                    "Exponent",
                    "Elastic FWHM",
                    "Loss max",
                ],
                grows,
                font,
            )
            fig.text(
                0.07,
                y5 - 0.03 - h5,
                "Band gap: linear extrapolation of the loss onset after the mirrored elastic peak; "
                "threshold fit: power-law onset convolved with the elastic peak.",
                fontsize=7,
                **font,
            )
        pdf.savefig(fig)
        plt.close(fig)
        # ---- one page per region
        for r in regions:
            fig = plt.figure(figsize=A4)
            grid = fig.add_gridspec(
                4, 1, height_ratios=[4, 1, 0.45, 3.0], hspace=0.06, top=0.94, bottom=0.04
            )
            ax = fig.add_subplot(grid[0])
            axr = fig.add_subplot(grid[1], sharex=ax)
            ax.tick_params(labelbottom=False)
            title = _page_title(r.spectrum_name, r.name)
            draw_fit(
                fig,
                ax,
                axr,
                r.result,
                f"{title} (n={len(r.result.majors())}, {r.status})",
                style=style,
            )
            tab = fig.add_subplot(grid[3])
            bottom = _table(
                tab,
                ["Component", "Centre (eV)", "+/-", "FWHM", "Area", "+/-", "Comp. %", "Assignment"],
                component_rows(r),
                font,
            )
            links = [
                f"{s.label}: " + "; ".join(f"{k} = {v.describe(k)}" for k, v in s.links().items())
                for s in r.result.specs
                if s.links()
            ]
            notes = [n for n in r.notes if n][:6]
            if links:
                notes.insert(0, "Links - " + " | ".join(links))
            if notes:
                wrapped = [textwrap.fill(n, 140) for n in notes]
                tab.text(
                    0.0,
                    bottom - 0.04,
                    "Notes\n" + "\n".join(wrapped),
                    transform=tab.transAxes,
                    fontsize=6.5,
                    va="top",
                    **font,
                )
            pdf.savefig(fig)
            plt.close(fig)
        # ---- one page per valence-band maximum
        for b in valence_bands:
            fig = plt.figure(figsize=A4)
            ax = fig.add_axes((0.12, 0.52, 0.8, 0.4))
            draw_vb_edge(
                fig, ax, b.spectrum, b.edge, f"{_page_title(b.spectrum_name, b.name)}", style
            )
            notes = [n for n in b.edge.notes if n]
            lines = [
                f"VBM {b.edge.vbm:.3f} eV"
                + (f" +/- {b.edge.vbm_err:.3f}" if b.edge.vbm_err is not None else "")
                + (
                    f", +/- {b.edge.window_spread:.3f} with the edge window"
                    if b.edge.window_spread is not None
                    else ""
                ),
                f"Edge {b.edge.edge.lo:.2f}-{b.edge.edge.hi:.2f} eV ({b.edge.edge.n} points), "
                f"baseline {b.edge.baseline.lo:.2f}-{b.edge.baseline.hi:.2f} eV "
                f"({b.edge.baseline.n} points), first band maximum {b.edge.band_maximum:.2f} eV",
                *notes,
            ]
            fig.text(0.12, 0.45, "\n".join(lines), fontsize=8, va="top", **font)
            pdf.savefig(fig)
            plt.close(fig)
        # ---- one page per UPS reading
        for u in ups:
            fig = plt.figure(figsize=A4)
            ax_cut = fig.add_axes((0.1, 0.6, 0.38, 0.32))
            ax_vb = fig.add_axes((0.57, 0.6, 0.38, 0.32))
            draw_ups(fig, ax_cut, ax_vb, u.result, "", style)
            ur = u.result
            fig.text(
                0.1, 0.95, _page_title(u.spectrum_name, u.name), fontsize=12, weight="bold", **font
            )
            lines = [
                f"Work function {value_with_error(ur.work_function, ur.cutoff_err)} eV "
                f"(h nu {ur.photon_energy:.3f} eV, cutoff {ur.cutoff:.3f} eV, inflection "
                f"{ur.inflection:.3f} eV, Fermi level on the axis as read {ur.fermi_level:.3f} eV)",
                f"Cutoff edge {ur.edge.lo:.2f}-{ur.edge.hi:.2f} eV ({ur.edge.n} points), baseline "
                f"{ur.baseline.lo:.2f}-{ur.baseline.hi:.2f} eV ({ur.baseline.n} points)",
            ]
            if ur.valence is not None and ur.ionization_energy is not None:
                lines.append(
                    f"VBM {value_with_error(ur.valence.vbm, ur.valence.vbm_err)} eV, ionization "
                    f"energy {value_with_error(ur.ionization_energy, ur.ionization_energy_err)} eV"
                )
            lines += [n for n in ur.notes if n]
            text = "\n".join(textwrap.fill(line, 110) for line in lines)
            fig.text(0.1, 0.53, text, fontsize=8, va="top", **font)
            pdf.savefig(fig)
            plt.close(fig)
        # ---- one page per REELS band gap
        for g in reels:
            fig = plt.figure(figsize=A4)
            ax_all = fig.add_axes((0.1, 0.6, 0.38, 0.32))
            ax_on = fig.add_axes((0.57, 0.6, 0.38, 0.32))
            draw_reels(fig, ax_all, ax_on, g.result, "", style)
            fig.text(
                0.1, 0.95, _page_title(g.spectrum_name, g.name), fontsize=12, weight="bold", **font
            )
            gr = g.result
            lines = gr.describe() + [n for n in gr.notes if n]
            text = "\n".join(textwrap.fill(line, 110) for line in lines)
            fig.text(0.1, 0.53, text, fontsize=8, va="top", **font)
            pdf.savefig(fig)
            plt.close(fig)
        info = pdf.infodict()
        info["Title"] = f"XPS report {sample}".strip()
        info["Creator"] = f"XPS AutoFit Studio {__version__}"
    return p
