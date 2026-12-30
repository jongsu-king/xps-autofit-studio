"""Command-line interface.

Examples::

    xps-autofit info sample.vms
    xps-autofit fit sample.vms --recipe p3ht --output results
    xps-autofit fit s2p.csv --range 160 172 --doublet 1.18 0.5 --max-components 3
    xps-autofit batch ./spectra --recipe cu2o --output results --formats csv,xlsx,json,png
    xps-autofit synth --out examples/data
    xps-autofit verify results/sample__S_2p.json
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import __version__
from .automation.batch_fitting import BatchReport, RunOptions, run_batch
from .core.background import BackgroundSpec
from .core.constraints import DoubletSpec, PeakConstraints
from .core.preprocessing import check_axis, estimate_noise
from .core.region import RegionSpec
from .database.rsf_library import load_rsf_library
from .readers import inherited_header_note, read_spectra
from .recipes import Recipe, builtin_recipe_names, load_recipe


def _add_run_args(p: argparse.ArgumentParser) -> None:
    p.add_argument("--recipe", "-r", help="built-in recipe name or path to a YAML recipe")
    p.add_argument("--output", "-o", default="xps_autofit_results", help="output directory")
    p.add_argument(
        "--formats",
        default="csv,json,png",
        help="comma list of csv,xlsx,json,png,svg,pdf,origin,report (origin: CSV that Origin "
        "opens as a labelled workbook; report: one PDF per file with summary, composition "
        "and a page per region)",
    )
    p.add_argument("--region", action="append", help="only these recipe regions (repeatable)")
    p.add_argument(
        "--no-charge-correction", action="store_true", help="skip the recipe's charge reference"
    )
    p.add_argument(
        "--seed", type=int, default=None, help="extra seed mixed into the deterministic starts"
    )
    p.add_argument("--n-starts", type=int, default=None, help="initial guesses per component count")
    p.add_argument("--criterion", choices=["aicc", "bic", "aic"], default=None)
    p.add_argument(
        "--fixed-n", type=int, default=None, help="fit exactly N components (skip selection)"
    )
    p.add_argument(
        "--bootstrap", type=int, default=0, help="bootstrap replicates for uncertainties (0 = off)"
    )
    p.add_argument(
        "--photon-energy", type=float, default=None, help="eV; default from file or 1486.6"
    )
    p.add_argument("--dpi", type=int, default=200)
    p.add_argument(
        "--rsf-library",
        default=None,
        help="CSV/YAML of instrument sensitivity factors (element,line,rsf); they replace "
        "the recipe's factors where the library has the line",
    )
    p.add_argument(
        "--figure-style",
        choices=["origin", "classic"],
        default="origin",
        help="look of the PNG/SVG/PDF figures: origin (publication, default) or classic",
    )
    # ad-hoc region (used when no recipe is given)
    p.add_argument(
        "--range", nargs=2, type=float, metavar=("LO", "HI"), help="binding-energy window (eV)"
    )
    p.add_argument(
        "--background", choices=["none", "linear", "shirley", "tougaard", "auto"], default="shirley"
    )
    p.add_argument(
        "--tougaard-cross-section",
        choices=["universal", "polymer"],
        default="universal",
        help="Tougaard loss function: universal (metals, inorganic) or polymer "
        "(three-parameter, C=551, D=436 eV^2)",
    )
    p.add_argument(
        "--background-mode",
        choices=["static", "active", "auto"],
        default="static",
        help="active: Shirley/Tougaard generated from the fitted peaks inside the fit",
    )
    p.add_argument(
        "--no-refine-background",
        action="store_true",
        help="do not add a free linear background term",
    )
    p.add_argument(
        "--shape",
        choices=[
            "gaussian",
            "lorentzian",
            "voigt",
            "pseudo_voigt",
            "gl_product",
            "doniach_sunjic",
            "auto",
        ],
        default="voigt",
        help="doniach_sunjic: asymmetric line for metals (Gaussian-broadened)",
    )
    p.add_argument(
        "--optimizer",
        choices=["leastsq", "global"],
        default="leastsq",
        help="global: differential evolution before Levenberg-Marquardt (slower, robust)",
    )
    p.add_argument(
        "--loss",
        choices=["linear", "soft_l1", "huber", "cauchy", "arctan"],
        default="linear",
        help="robust loss: residuals beyond --loss-scale pull less (spikes, misfit tails)",
    )
    p.add_argument(
        "--loss-scale",
        type=float,
        default=3.0,
        help="robust loss: residual size in sigma where down-weighting starts",
    )
    p.add_argument(
        "--mask-spikes",
        type=float,
        default=None,
        metavar="SIGMA",
        help="exclude isolated points more than SIGMA local std. dev. off the running median",
    )
    p.add_argument("--min-components", type=int, default=1)
    p.add_argument("--max-components", type=int, default=3)
    p.add_argument(
        "--doublet",
        nargs=2,
        type=float,
        metavar=("SPLIT", "RATIO"),
        help="spin-orbit splitting (eV) and minor/major area ratio",
    )
    p.add_argument("--fwhm-g", nargs=2, type=float, metavar=("MIN", "MAX"), default=None)
    p.add_argument("--fwhm-l", nargs=2, type=float, metavar=("MIN", "MAX"), default=None)
    p.add_argument("--min-separation", type=float, default=None)
    p.add_argument("--element", default=None)
    p.add_argument("--line", default=None)
    p.add_argument("--rsf", type=float, default=None)
    p.add_argument(
        "--energy-col", default=None, help="text/Excel files: energy column name or index"
    )
    p.add_argument(
        "--intensity-col", default=None, help="text/Excel files: intensity column name or index"
    )
    p.add_argument("--sheet", default=None, help="Excel files: worksheet title or 0-based index")
    p.add_argument("--intensity-unit", choices=["counts", "cps", "arbitrary"], default=None)


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="xps-autofit", description="Automated, reproducible XPS peak fitting"
    )
    p.add_argument("--version", action="version", version=f"xps-autofit {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    pi = sub.add_parser("info", help="list the spectra in files")
    pi.add_argument("files", nargs="+")
    pi.add_argument("--photon-energy", type=float, default=None)
    pi.add_argument("--sheet", default=None, help="Excel files: worksheet title or 0-based index")

    pf = sub.add_parser("fit", help="fit one or more files with a recipe or an ad-hoc region")
    pf.add_argument("files", nargs="+")
    _add_run_args(pf)

    pb = sub.add_parser("batch", help="fit every supported file in directories")
    pb.add_argument("paths", nargs="+", help="files or directories")
    _add_run_args(pb)

    pr = sub.add_parser("recipes", help="list built-in recipes")
    pr.add_argument("--show", default=None, help="print one recipe as YAML")

    ps = sub.add_parser("synth", help="write synthetic example data with known truth")
    ps.add_argument("--out", default="examples/data")
    ps.add_argument("--seed", type=int, default=1)

    pv = sub.add_parser("verify", help="re-run a saved project and compare")
    pv.add_argument("project", nargs="+")

    pid = sub.add_parser("identify", help="list the elements whose lines explain a survey")
    pid.add_argument("files", nargs="+")
    pid.add_argument(
        "--tolerance", type=float, default=1.5, help="eV between a peak and the typical position"
    )
    pid.add_argument("--min-confidence", type=float, default=0.3)
    pid.add_argument(
        "--charge-shift",
        type=float,
        default=0.0,
        help="eV by which the measured scale is displaced (measured C 1s - 284.8)",
    )
    pid.add_argument("--photon-energy", type=float, default=None)
    pid.add_argument("--elements", default=None, help="comma list restricting the search")
    pid.add_argument("--json", action="store_true", help="print the full result as JSON")
    pid.add_argument(
        "--quantify",
        action="store_true",
        help="also estimate the composition from the survey (one line per element, "
        "Shirley-subtracted area / relative intensity)",
    )
    pid.add_argument(
        "--imfp-exponent", type=float, default=0.0, help="--quantify: escape-depth exponent a"
    )
    pid.add_argument(
        "--transmission-exponent",
        type=float,
        default=0.0,
        help="--quantify: analyser transmission exponent b (areas divided by KE^(a+b))",
    )

    ps = sub.add_parser(
        "suggest", help="propose a recipe (regions, doublets, RSFs) from a survey spectrum"
    )
    ps.add_argument("file", help="survey spectrum")
    ps.add_argument("--output", "-o", default=None, help="write the recipe YAML here")
    ps.add_argument("--name", default=None, help="recipe name (default: the file stem)")
    ps.add_argument(
        "--min-confidence", type=float, default=0.5, help="elements below this are left out"
    )
    ps.add_argument(
        "--half-width", type=float, default=8.0, help="eV on each side of the main line"
    )
    ps.add_argument("--max-components", type=int, default=3)
    ps.add_argument(
        "--tolerance", type=float, default=1.5, help="eV between a peak and the typical position"
    )
    ps.add_argument("--charge-shift", type=float, default=0.0)
    ps.add_argument("--photon-energy", type=float, default=None)
    ps.add_argument("--elements", default=None, help="comma list restricting the search")

    pvb = sub.add_parser(
        "vbm", help="valence-band maximum by linear extrapolation of the leading edge"
    )
    pvb.add_argument("files", nargs="+")
    pvb.add_argument(
        "--range", nargs=2, type=float, default=None, metavar=("LO", "HI"), help="crop (eV)"
    )
    pvb.add_argument(
        "--edge-window",
        nargs=2,
        type=float,
        default=(0.2, 0.6),
        metavar=("LOW", "HIGH"),
        help="fractions of the rise to the first band maximum fitted as the edge",
    )
    pvb.add_argument(
        "--edge", nargs=2, type=float, default=None, metavar=("LO", "HI"), help="edge (eV)"
    )
    pvb.add_argument(
        "--baseline", nargs=2, type=float, default=None, metavar=("LO", "HI"), help="(eV)"
    )
    pvb.add_argument("--photon-energy", type=float, default=None)
    pvb.add_argument(
        "--plot", default=None, help="folder for a figure per spectrum (<file>_vbm.png)"
    )
    pvb.add_argument("--json", action="store_true", help="print the results as JSON")

    pups = sub.add_parser(
        "ups", help="UPS work function and ionization energy from the secondary-electron cutoff"
    )
    pups.add_argument("files", nargs="+")
    pups.add_argument(
        "--photon-energy",
        type=float,
        default=None,
        help="photon energy (eV); default: the file's, else He I 21.218",
    )
    pups.add_argument(
        "--fermi-level",
        type=float,
        default=0.0,
        help="the Fermi edge on the axis as read: its binding energy (biased sample "
        "referenced to a metal), or its kinetic energy for kinetic-energy spectra",
    )
    pups.add_argument(
        "--range", nargs=2, type=float, default=None, metavar=("LO", "HI"), help="cutoff search"
    )
    pups.add_argument(
        "--edge-window",
        nargs=2,
        type=float,
        default=(0.2, 0.6),
        metavar=("LOW", "HIGH"),
        help="fractions of the fall from the secondary-electron maximum fitted as the edge",
    )
    pups.add_argument(
        "--edge", nargs=2, type=float, default=None, metavar=("LO", "HI"), help="edge (eV)"
    )
    pups.add_argument(
        "--baseline", nargs=2, type=float, default=None, metavar=("LO", "HI"), help="(eV)"
    )
    pups.add_argument(
        "--valence-range",
        nargs=2,
        type=float,
        default=None,
        metavar=("LO", "HI"),
        help="where to look for the valence-band edge (default: the first 40 %% of the way "
        "to the cutoff)",
    )
    pups.add_argument(
        "--no-valence", action="store_true", help="work function only (no valence edge, no IE)"
    )
    pups.add_argument(
        "--plot", default=None, help="folder for a figure per spectrum (<file>_ups.png)"
    )
    pups.add_argument("--json", action="store_true", help="print the results as JSON")

    pre = sub.add_parser(
        "reels",
        help="band gap from the onset of a REELS loss spectrum",
        description="The elastic peak gives the energy-loss axis; its gain side, mirrored, "
        "removes the elastic tail; a line through the loss onset meets the level of the gap "
        "(linear extrapolation).  A threshold fit with the measured elastic peak as the "
        "resolution is reported alongside.",
    )
    pre.add_argument("files", nargs="+")
    pre.add_argument(
        "--range",
        nargs=2,
        type=float,
        default=None,
        metavar=("LO", "HI"),
        help="crop on the axis of the file (must hold the elastic peak)",
    )
    pre.add_argument(
        "--background",
        choices=("auto", "mirror", "none"),
        default="auto",
        help="elastic tail: the mirrored gain side (default when it reaches two FWHM) or none",
    )
    pre.add_argument(
        "--onset-offset",
        type=float,
        default=0.3,
        help="eV between the gap and the start of the onset line",
    )
    pre.add_argument("--onset-width", type=float, default=1.0, help="eV of loss on the line")
    pre.add_argument(
        "--onset-window",
        nargs=2,
        type=float,
        default=None,
        metavar=("LO", "HI"),
        help="fixed energy-loss range of the onset line (eV)",
    )
    pre.add_argument(
        "--baseline",
        nargs=2,
        type=float,
        default=None,
        metavar=("LO", "HI"),
        help="energy-loss range of a baseline line instead of the level of the gap (eV)",
    )
    pre.add_argument("--no-threshold", action="store_true", help="linear extrapolation only")
    pre.add_argument(
        "--plot", default=None, help="folder for a figure per spectrum (<file>_reels.png)"
    )
    pre.add_argument("--json", action="store_true", help="print the results as JSON")

    pbo = sub.add_parser(
        "band-offset",
        help="heterojunction band offsets from core levels and VBMs (Kraut's method)",
        description="Valence-band offset E_VBM(A) - E_VBM(B) = (C_A - V_A) - (C_B - V_B) - "
        "(C_A,int - C_B,int) from the core level C and VBM V of thick films of A and B and "
        "both core levels at the A/B interface.  Each value is a number (932.40, "
        "932.40+-0.02), a project file of a fit with an optional component "
        "(fit.json:Cu(I); the largest component otherwise) for core levels, or the JSON "
        "of 'vbm --json' / 'ups --json' (FILE[:SPECTRUM]) for VBMs; a band gap is a "
        "number or the JSON of 'reels --json'.",
    )
    for side in ("a", "b"):
        pbo.add_argument(
            f"--{side}-core", required=True, help=f"core level of thick {side.upper()}"
        )
        pbo.add_argument(f"--{side}-vbm", required=True, help=f"VBM of thick {side.upper()}")
        pbo.add_argument(
            f"--{side}-gap",
            default=None,
            help=f"band gap of {side.upper()} (eV, or reels JSON)",
        )
        pbo.add_argument(f"--{side}-name", default=side.upper())
    pbo.add_argument("--interface-a-core", required=True, help="core level of A at the interface")
    pbo.add_argument("--interface-b-core", required=True, help="core level of B at the interface")
    pbo.add_argument("--plot", default=None, help="band diagram (.png, .svg or .pdf)")
    pbo.add_argument("--json", action="store_true", help="print the result as JSON")

    pu = sub.add_parser("update-check", help="compare this version with the latest release")
    pu.add_argument("--json", action="store_true")
    pu.add_argument("--timeout", type=float, default=6.0)
    pu.add_argument(
        "--install",
        action="store_true",
        help="installed copies: download the newer release, verify it (SHA-256) and install it",
    )

    sub.add_parser("gui", help="start the desktop application")
    return p


def _adhoc_recipe(args: argparse.Namespace) -> Recipe:
    c_kwargs: dict[str, object] = {}
    if args.fwhm_g:
        c_kwargs["fwhm_g"] = tuple(args.fwhm_g)
    if args.fwhm_l:
        c_kwargs["fwhm_l"] = tuple(args.fwhm_l)
    if args.min_separation is not None:
        c_kwargs["min_separation"] = args.min_separation
    doublet = (
        DoubletSpec(splitting=args.doublet[0], area_ratio=args.doublet[1], splitting_tolerance=0.02)
        if args.doublet
        else None
    )
    name = " ".join(t for t in (args.element, args.line) if t) or "region"
    region = RegionSpec(
        name=name,
        element=args.element,
        line=args.line,
        range=tuple(args.range) if args.range else None,
        background=BackgroundSpec.from_dict(
            {
                "type": args.background,
                "mode": args.background_mode,
                "tougaard_cross_section": args.tougaard_cross_section,
            }
        ),
        refine_background=not args.no_refine_background,
        shape=args.shape,
        optimizer=args.optimizer,
        loss=args.loss,
        loss_scale=args.loss_scale,
        spike_sigma=args.mask_spikes,
        constraints=PeakConstraints(**c_kwargs),  # type: ignore[arg-type]
        doublet=doublet,
        min_components=args.min_components,
        max_components=args.max_components,
        rsf=args.rsf,
    )
    return Recipe(name="adhoc", description="command-line region", regions=[region])


def _options(args: argparse.Namespace) -> RunOptions:
    reader_kwargs: dict[str, object] = {}
    for key in ("energy_col", "intensity_col", "sheet"):
        v = getattr(args, key, None)
        if v is not None:
            reader_kwargs[key] = int(v) if str(v).isdigit() else v
    if args.intensity_unit:
        reader_kwargs["intensity_unit"] = args.intensity_unit
    if args.photon_energy:
        reader_kwargs["photon_energy"] = args.photon_energy
    return RunOptions(
        output_dir=Path(args.output),
        figure_style=getattr(args, "figure_style", "origin"),
        rsf_library=load_rsf_library(args.rsf_library)
        if getattr(args, "rsf_library", None)
        else None,
        formats=tuple(f.strip() for f in args.formats.split(",") if f.strip()),
        charge_correct=not args.no_charge_correction,
        seed=args.seed,
        n_starts=args.n_starts,
        criterion=args.criterion,
        photon_energy=args.photon_energy,
        region_filter=args.region,
        fixed_n=args.fixed_n,
        bootstrap=args.bootstrap,
        plot_dpi=args.dpi,
        reader_kwargs=reader_kwargs,
    )


def _print_report(batch: BatchReport) -> None:
    for f in batch.files:
        print(f"\n{f.path}  ({f.n_spectra} spectrum/spectra)")
        for m in f.messages:
            print(f"  ! {m}")
        for r in f.regions:
            head = f"  [{r.status:>12}] {r.region}"
            if r.n_components is not None:
                head += f"  n={r.n_components}"
            print(head)
            if r.selection is not None and r.selection.best is not None:
                best = r.selection.best
                res = best.result
                st = res.stats
                dw = f"  DW {st.durbin_watson:.2f}" if st.durbin_watson is not None else ""
                g = best.grade
                grade = f"  grade {g.letter} ({g.score:.0f})" if g else ""
                print(
                    f"      reduced chi-sq {st.redchi:.3g}  AICc {st.aicc:.1f}{dw}{grade}  "
                    f"weighted={st.weighted}  model {best.variant}"
                )
                if best.grade and best.grade.reasons:
                    print("      grade: " + "; ".join(best.grade.reasons))
                for c in res.components:
                    err = f" ± {c.center_err:.3f}" if c.center_err is not None else ""
                    frac = (
                        f"{c.component_fraction:5.1f} %" if c.component_fraction is not None else ""
                    )
                    print(
                        f"      {c.label:<28} {c.center:8.3f}{err:<10} eV  "
                        f"FWHM {c.fwhm:5.2f}  area {c.area:11.1f}  {frac}"
                    )
                for v in r.selection.best.violations + r.selection.best.warnings:
                    print(f"      - {v.severity}: {v.message}")
            if r.auger:
                a = r.auger
                text = f"      {r.region} max KE {a['max_kinetic_energy_eV']:.2f} eV"
                if "modified_auger_parameter_eV" in a:
                    text += f"  alpha' = {a['modified_auger_parameter_eV']:.2f} eV"
                print(text)
            for m in r.messages:
                if m and not m.startswith("n="):
                    print(f"      note: {m[:160]}")
        if f.quantification is not None:
            q = f.quantification
            print(f"  quantification: {q.status}" + (f" ({q.note})" if q.status != "OK" else ""))
            for e in q.entries:
                pct = f"{e.atomic_percent:6.2f} at.%" if e.atomic_percent is not None else "   n/a"
                if e.atomic_percent_std is not None:
                    pct += f" ± {e.atomic_percent_std:.2f}"
                rsf = f"{e.rsf:7.3f}" if e.rsf is not None else "      -"
                held = "  (area without standard error)" if e.withheld else ""
                print(f"      {e.label:<12} area {e.area:12.1f}  RSF {rsf}  {pct}{held}")
    if batch.summary_paths:
        print("\nsummary:")
        for name, path in batch.summary_paths.items():
            print(f"  {name}: {path}")


def cmd_info(args: argparse.Namespace) -> int:
    kwargs: dict[str, object] = {"photon_energy": args.photon_energy}
    sheet = getattr(args, "sheet", None)
    if sheet is not None:
        kwargs["sheet"] = int(sheet) if str(sheet).isdigit() else sheet
    for f in args.files:
        try:
            spectra = read_spectra(f, **kwargs)
        except Exception as exc:
            print(f"{f}: cannot read ({exc})")
            continue
        print(f"{f}: {len(spectra)} spectrum/spectra")
        if note := inherited_header_note(spectra):
            print(f"  ! {note}")
        for s in spectra:
            ax = check_axis(s)
            noise = estimate_noise(s.energy, s.intensity)
            print(
                f"  {s.name!r}: {ax.n_points} pts, {ax.lo:.2f}-{ax.hi:.2f} eV, "
                f"step {ax.step_median:.3f}, unit {s.intensity_unit}, "
                f"input order {ax.input_order}, SNR ~{noise.snr:.0f}"
            )
            for issue in ax.issues:
                print(f"      ! {issue}")
            for h in s.history:
                if h.get("step") not in ("sort_ascending",):
                    print(f"      history: {h}")
    return 0


def cmd_fit(args: argparse.Namespace, paths: list[str]) -> int:
    recipe = load_recipe(args.recipe) if args.recipe else _adhoc_recipe(args)
    options = _options(args)
    batch = run_batch(paths, recipe, options)
    _print_report(batch)
    failed = sum(1 for f in batch.files for r in f.regions if r.status == "failed")
    return 1 if failed and not batch.n_ok else 0


def cmd_suggest(args: argparse.Namespace) -> int:
    import yaml

    from .automation.identify import identify_elements
    from .automation.suggest import suggest_recipe
    from .recipes import save_recipe

    spectra = read_spectra(args.file, photon_energy=args.photon_energy)
    survey = max(spectra, key=lambda s: s.range[1] - s.range[0])
    elements = [e.strip() for e in args.elements.split(",") if e.strip()] if args.elements else None
    ident = identify_elements(
        survey,
        tolerance=args.tolerance,
        min_confidence=min(args.min_confidence, 0.3),
        charge_shift=args.charge_shift,
        photon_energy=args.photon_energy,
        elements=elements,
    )
    try:
        recipe = suggest_recipe(
            ident,
            name=args.name or Path(args.file).stem,
            min_confidence=args.min_confidence,
            half_width=args.half_width,
            max_components=args.max_components,
        )
    except ValueError as exc:
        print(f"{args.file}: {exc}")
        return 1
    for r in recipe.regions:
        lo, hi = r.range if r.range else (float("nan"), float("nan"))
        doublet = f"doublet {r.doublet.splitting:.2f} eV" if r.doublet else "single"
        rsf = f"RSF {r.rsf}" if r.rsf is not None else "RSF unknown"
        print(f"  {r.name:<10} {lo:7.1f}-{hi:6.1f} eV  {doublet:<18} {rsf}")
    if recipe.charge_reference:
        cr = recipe.charge_reference
        print(f"  charge reference: {cr.region} at {cr.value} eV")
    if args.output:
        p = save_recipe(recipe, args.output)
        print(f"recipe written to {p}")
    else:
        print(yaml.safe_dump(recipe.to_dict(), sort_keys=False, allow_unicode=True))
    return 0


def cmd_recipes(args: argparse.Namespace) -> int:
    if args.show:
        import yaml

        print(yaml.safe_dump(load_recipe(args.show).to_dict(), sort_keys=False, allow_unicode=True))
        return 0
    for name in builtin_recipe_names():
        r = load_recipe(name)
        print(f"{name:<12} {r.description}")
        for reg in r.regions:
            rng = f"{reg.range[0]:.0f}-{reg.range[1]:.0f} eV" if reg.range else "any"
            kind = (
                "report"
                if not reg.fit
                else f"{reg.shape}, {reg.background.type}, n<={reg.max_components}"
            )
            print(f"    {reg.name:<10} {rng:<14} {kind}")
    return 0


def cmd_synth(args: argparse.Namespace) -> int:
    from .synthetic import example_dataset

    paths = example_dataset(args.out, seed=args.seed)
    for p in paths:
        print(p)
    return 0


def cmd_verify(args: argparse.Namespace) -> int:
    from .export.project import verify_project

    rc = 0
    for p in args.project:
        rep = verify_project(p)
        verdict = "OK" if rep.ok else "MISMATCH"
        print(
            f"{p}: {verdict} (max param rel diff {rep.max_param_rel_diff:.2e}, "
            f"envelope diff {rep.max_envelope_abs_diff:.2e})"
        )
        for m in rep.messages:
            print(f"    {m}")
        rc |= 0 if rep.ok else 1
    return rc


def cmd_identify(args: argparse.Namespace) -> int:
    import json

    from .automation.identify import identify_elements, nearest_lines

    elements = [e.strip() for e in args.elements.split(",") if e.strip()] if args.elements else None
    rc = 0
    for f in args.files:
        try:
            spectra = read_spectra(f, photon_energy=args.photon_energy)
        except Exception as exc:
            print(f"{f}: cannot read ({exc})")
            rc = 1
            continue
        for s in spectra:
            ident = identify_elements(
                s,
                tolerance=args.tolerance,
                min_confidence=args.min_confidence,
                charge_shift=args.charge_shift,
                photon_energy=args.photon_energy,
                elements=elements,
            )
            quant = None
            if args.quantify:
                from .automation.survey_quant import quantify_survey
                from .core.quantification import QuantCorrection

                quant = quantify_survey(
                    s,
                    ident,
                    correction=QuantCorrection(args.imfp_exponent, args.transmission_exponent),
                )
            if args.json:
                data = ident.to_dict()
                if quant is not None:
                    data["quantification"] = quant.to_dict()
                print(json.dumps(data, indent=1))
                continue
            print(
                f"{f} {s.name!r}: {len(ident.peaks)} peaks above {5:g} sigma "
                f"(noise {ident.noise_sigma:.1f}), tolerance {ident.tolerance_eV:g} eV"
            )
            if not ident.candidates:
                print("  no element identified")
            for c in ident.candidates:
                main = c.main_line
                where = f"{main.peak.energy:7.1f} eV" if main and main.peak else "       -"
                amb = f"  ambiguous with {', '.join(c.ambiguous_with)}" if c.ambiguous_with else ""
                print(
                    f"  {c.element:<3} confidence {c.confidence:4.2f}  "
                    f"{(main.label if main else ''):<9} {where}  "
                    f"lines {len(c.matched)}/{len(c.matched) + len(c.missing)}{amb}"
                )
                for m in c.matched:
                    assert m.peak is not None
                    print(
                        f"        {m.label:<10} expected {m.expected_eV:7.1f}  found "
                        f"{m.peak.energy:7.1f}  ({m.offset_eV:+.1f})  height {m.peak.height:9.0f}"
                    )
                for m in c.missing:
                    print(f"        {m.label:<10} expected {m.expected_eV:7.1f}  not found")
                if c.note:
                    print(f"        note: {c.note}")
            if ident.unassigned:
                print("  unassigned peaks:")
                for p in ident.unassigned:
                    hints = ", ".join(nearest_lines(p.energy, ident.photon_energy))
                    print(f"    {p.energy:7.1f} eV  height {p.height:9.0f}  nearest: {hints}")
            for n in ident.notes:
                print(f"  note: {n}")
            if quant is not None:
                print(f"  survey composition ({quant.status}):")
                for q in quant.lines:
                    err = (
                        f" +/- {q.atomic_percent_err:4.1f}"
                        if q.atomic_percent_err is not None
                        else ""
                    )
                    extra = f"  ({q.note})" if q.note else ""
                    print(
                        f"    {q.element:<3} {q.atomic_percent:5.1f} %{err}  from {q.line:<6} "
                        f"{q.window[0]:6.1f}-{q.window[1]:6.1f} eV{extra}"
                    )
                for el, why in quant.skipped.items():
                    print(f"    {el:<3} not quantified: {why}")
                print(f"  note: {quant.note}")
    return rc


def cmd_vbm(args: argparse.Namespace) -> int:
    import json

    from .automation.valence_band import VBEdgeError, find_vb_edge

    rc = 0
    results = []
    for f in args.files:
        try:
            spectra = read_spectra(f, photon_energy=args.photon_energy)
        except Exception as exc:
            print(f"{f}: cannot read ({exc})")
            rc = 1
            continue
        for k, s in enumerate(spectra):
            try:
                edge = find_vb_edge(
                    s.to_binding() if s.axis != "binding" else s,
                    energy_range=tuple(args.range) if args.range else None,
                    edge_window=tuple(args.edge_window),
                    edge=tuple(args.edge) if args.edge else None,
                    baseline=tuple(args.baseline) if args.baseline else None,
                )
            except (VBEdgeError, ValueError) as exc:
                print(f"{f} {s.name!r}: {exc}")
                rc = 1
                continue
            data = {"file": str(f), **edge.to_dict()}
            if args.plot:
                from .export.plots import plot_vb_edge

                out = Path(args.plot)
                out.mkdir(parents=True, exist_ok=True)
                suffix = f"_{k + 1}" if len(spectra) > 1 else ""
                target = out / f"{Path(f).stem}{suffix}_vbm.png"
                plot_vb_edge(s, edge, target, title=s.name)
                data["figure"] = str(target)
            results.append(data)
            if args.json:
                continue
            err = f" +/- {edge.vbm_err:.3f}" if edge.vbm_err is not None else ""
            spread = (
                f", window spread +/- {edge.window_spread:.3f}"
                if edge.window_spread is not None
                else ""
            )
            print(f"{f} {s.name!r}: VBM {edge.vbm:.3f}{err} eV{spread}")
            print(
                f"  edge {edge.edge.lo:.2f}-{edge.edge.hi:.2f} eV ({edge.edge.n} points), "
                f"baseline {edge.baseline.lo:.2f}-{edge.baseline.hi:.2f} eV "
                f"({edge.baseline.n} points), first band maximum {edge.band_maximum:.2f} eV"
            )
            for n in edge.notes:
                print(f"  note: {n}")
            if "figure" in data:
                print(f"  figure: {data['figure']}")
    if args.json:
        print(json.dumps(results, indent=1))
    return rc


def cmd_ups(args: argparse.Namespace) -> int:
    import json

    from .automation.edges import EdgeError
    from .automation.ups import HE_I_EV, find_ups

    rc = 0
    results = []
    for f in args.files:
        try:
            spectra = read_spectra(f, photon_energy=args.photon_energy or HE_I_EV)
        except Exception as exc:
            print(f"{f}: cannot read ({exc})")
            rc = 1
            continue
        for k, s in enumerate(spectra):
            try:
                res = find_ups(
                    s,
                    photon_energy=args.photon_energy,
                    fermi_level=args.fermi_level,
                    cutoff_range=tuple(args.range) if args.range else None,
                    edge_window=tuple(args.edge_window),
                    edge=tuple(args.edge) if args.edge else None,
                    baseline=tuple(args.baseline) if args.baseline else None,
                    valence=not args.no_valence,
                    valence_range=tuple(args.valence_range) if args.valence_range else None,
                )
            except (EdgeError, ValueError) as exc:
                print(f"{f} {s.name!r}: {exc}")
                rc = 1
                continue
            data = {"file": str(f), **res.to_dict()}
            if args.plot:
                from .export.plots import plot_ups

                out = Path(args.plot)
                out.mkdir(parents=True, exist_ok=True)
                suffix = f"_{k + 1}" if len(spectra) > 1 else ""
                target = out / f"{Path(f).stem}{suffix}_ups.png"
                plot_ups(res, target, title=s.name)
                data["figure"] = str(target)
            results.append(data)
            if args.json:
                continue
            err = f" +/- {res.cutoff_err:.3f}" if res.cutoff_err is not None else ""
            print(
                f"{f} {s.name!r}: work function {res.work_function:.3f}{err} eV "
                f"(h nu {res.photon_energy:.3f} eV, cutoff {res.cutoff:.3f} eV, "
                f"inflection {res.inflection:.3f} eV)"
            )
            if res.valence is not None:
                ie, ie_err = res.ionization_energy, res.ionization_energy_err
                e2 = f" +/- {ie_err:.3f}" if ie_err is not None else ""
                print(f"  VBM {res.valence.vbm:.3f} eV, ionization energy {ie:.3f}{e2} eV")
            for n in res.notes:
                print(f"  note: {n}")
            if "figure" in data:
                print(f"  figure: {data['figure']}")
    if args.json:
        print(json.dumps(results, indent=1))
    return rc


def cmd_reels(args: argparse.Namespace) -> int:
    import json

    from .automation.reels import REELSError, find_reels

    rc = 0
    results = []
    for f in args.files:
        try:
            spectra = read_spectra(f)
        except Exception as exc:
            print(f"{f}: cannot read ({exc})")
            rc = 1
            continue
        for k, s in enumerate(spectra):
            try:
                res = find_reels(
                    s,
                    energy_range=tuple(args.range) if args.range else None,
                    background=args.background,
                    onset_offset=args.onset_offset,
                    onset_width=args.onset_width,
                    onset_window=tuple(args.onset_window) if args.onset_window else None,
                    baseline_window=tuple(args.baseline) if args.baseline else None,
                    threshold=not args.no_threshold,
                )
            except (REELSError, ValueError) as exc:
                print(f"{f} {s.name!r}: {exc}")
                rc = 1
                continue
            data = {"file": str(f), **res.to_dict()}
            if args.plot:
                from .export.plots import plot_reels

                out = Path(args.plot)
                out.mkdir(parents=True, exist_ok=True)
                suffix = f"_{k + 1}" if len(spectra) > 1 else ""
                target = out / f"{Path(f).stem}{suffix}_reels.png"
                plot_reels(res, target, title=s.name)
                data["figure"] = str(target)
            results.append(data)
            if args.json:
                continue
            first, *rest = res.describe()
            print(f"{f} {s.name!r}: {first}")
            for line in rest:
                print(f"  {line}")
            for n in res.notes:
                print(f"  note: {n}")
            if "figure" in data:
                print(f"  figure: {data['figure']}")
    if args.json:
        print(json.dumps(results, indent=1))
    return rc


def cmd_band_offset(args: argparse.Namespace) -> int:
    import json

    from .automation.band_offset import BandOffsetError, kraut_offset

    try:
        res = kraut_offset(
            args.a_core,
            args.a_vbm,
            args.b_core,
            args.b_vbm,
            args.interface_a_core,
            args.interface_b_core,
            a_gap=args.a_gap,
            b_gap=args.b_gap,
            a_name=args.a_name,
            b_name=args.b_name,
        )
    except BandOffsetError as exc:
        print(f"band offset: {exc}")
        return 1
    data = res.to_dict()
    if args.plot:
        from .export.plots import plot_band_alignment

        target = Path(args.plot)
        target.parent.mkdir(parents=True, exist_ok=True)
        plot_band_alignment(res, target)
        data["figure"] = str(target)
    if args.json:
        print(json.dumps(data, indent=1))
        return 0
    for line in res.describe():
        print(line)
    if "figure" in data:
        print(f"figure: {data['figure']}")
    return 0


def cmd_update_check(args: argparse.Namespace) -> int:
    import json

    from .update_check import UpdateCheckError, check_for_update, describe

    if args.install:
        from . import selfupdate

        updater = selfupdate.Updater(
            selfupdate.App(
                repo="jongsu-king/xps-autofit-studio",
                name="XPS AutoFit Studio",
                version=__version__,
                env_prefix="XPS_AUTOFIT",
                pip_name="xps-autofit",
            )
        )
        return selfupdate.cli(updater)

    try:
        info = check_for_update(timeout=args.timeout)
    except UpdateCheckError as exc:
        print(f"update check failed: {exc}")
        return 2
    if args.json:
        print(json.dumps(info.to_dict(), indent=1))
    else:
        print(describe(info))
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "info":
        return cmd_info(args)
    if args.command == "suggest":
        return cmd_suggest(args)
    if args.command == "identify":
        return cmd_identify(args)
    if args.command == "vbm":
        return cmd_vbm(args)
    if args.command == "ups":
        return cmd_ups(args)
    if args.command == "reels":
        return cmd_reels(args)
    if args.command == "band-offset":
        return cmd_band_offset(args)
    if args.command == "update-check":
        return cmd_update_check(args)
    if args.command == "fit":
        return cmd_fit(args, args.files)
    if args.command == "batch":
        return cmd_fit(args, args.paths)
    if args.command == "recipes":
        return cmd_recipes(args)
    if args.command == "synth":
        return cmd_synth(args)
    if args.command == "verify":
        return cmd_verify(args)
    if args.command == "gui":
        try:
            from .gui import run as run_gui
        except ImportError as exc:
            print(f"cannot start the desktop application: {exc}")
            return 2
        try:
            return int(run_gui([]))
        except SystemExit as exc:  # missing optional dependency
            print(exc)
            return 2
    parser.error("unknown command")
    return 2


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
