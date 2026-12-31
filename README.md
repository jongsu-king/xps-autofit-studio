<h1 align="center">XPS AutoFit Studio</h1>

<p align="center"><b>English</b> · <a href="README.ko.md">한국어</a></p>

<p align="center">
<b>Automated, reproducible X-ray photoelectron spectroscopy (XPS) peak fitting.</b><br>
Physics-constrained model selection · active Shirley/Tougaard backgrounds · survey element identification ·
batch processing · a desktop application · one project file that reproduces every number.
</p>

<p align="center">
<a href="https://github.com/jongsu-king/xps-autofit-studio/actions/workflows/ci.yml"><img alt="CI" src="https://github.com/jongsu-king/xps-autofit-studio/actions/workflows/ci.yml/badge.svg"></a>
<a href="https://github.com/jongsu-king/xps-autofit-studio/actions/workflows/installers.yml"><img alt="Installers" src="https://github.com/jongsu-king/xps-autofit-studio/actions/workflows/installers.yml/badge.svg"></a>
<a href="https://github.com/jongsu-king/xps-autofit-studio/releases/latest"><img alt="Latest release" src="https://img.shields.io/github/v/release/jongsu-king/xps-autofit-studio?display_name=tag&sort=semver"></a>
<a href="https://github.com/jongsu-king/xps-autofit-studio/releases"><img alt="Downloads" src="https://img.shields.io/github/downloads/jongsu-king/xps-autofit-studio/total"></a>
<img alt="Python 3.11+" src="https://img.shields.io/badge/python-3.11%20%7C%203.12%20%7C%203.13-3776AB">
<img alt="Platforms" src="https://img.shields.io/badge/platforms-Windows%20%7C%20macOS%20%7C%20Linux-555">
<a href="LICENSE"><img alt="MIT license" src="https://img.shields.io/badge/license-MIT-green"></a>
<a href="https://doi.org/10.5281/zenodo.24071088"><img alt="DOI" src="https://zenodo.org/badge/DOI/10.5281/zenodo.24071088.svg"></a>
</p>

<p align="center">
<a href="https://github.com/jongsu-king/xps-autofit-studio/releases/latest"><b>Download installers</b></a> ·
<a href="docs/algorithm.md">How the fit decides</a> ·
<a href="docs/gui.md">Desktop application</a> ·
<a href="docs/recipes.md">Recipes</a> ·
<a href="docs/installers.md">Installers</a> ·
<a href="CHANGELOG.md">Changelog</a>
</p>

![Main window: a Cu 2p3/2 region fitted with four components, the residual below and the component table on the right](docs/images/gui_main_cu2p.png)

*The desktop application after an automatic fit of a synthetic Cu 2p3/2 region with two shake-up satellites.*

All pictures on this page show synthetic spectra made by the program's own generator
(`xps-autofit synth` and `xps_autofit.synthetic`), not measured samples.

## Why

Peak fitting is where XPS results become arguable. The same spectrum fitted by two
people gives two component counts, two sets of widths and two compositions, and the
choices that produced them rarely survive into the paper. XPS AutoFit Studio makes
those choices explicit, physical and repeatable:

- **The number of components is decided by statistics and physics together.** Every
  candidate model must pass physical checks (significant area, height above the
  noise, centres inside the region, minimum separation, spin-orbit splitting and
  area ratio) before AICc/BIC may prefer it; a structured residual (Durbin-Watson)
  breaks ties. Ambiguous or non-physical results are reported as such instead of
  being reported as answers.
- **The background can be fitted, not guessed.** Besides the classical endpoint
  Shirley and Tougaard, the background can be generated from the fitted peaks
  inside the fit (*active* mode), which removes the endpoint and tail bias.
- **Every fit carries a grade (A-E) and its reasons**, the parameter correlations
  that say whether two components are really determined independently, and
  bootstrap uncertainties propagated down to the atomic percentages.
- **Outliers do not steer the result**: a robust loss and a spike mask handle
  cosmic-ray hits and detector glitches.
- **A survey tells you what is in the sample** before you fit anything: elements
  are identified from their principal and Auger lines with a confidence and the
  overlaps named.
- **Everything reproduces.** A project file stores data, settings, starts and
  versions; `xps-autofit verify` re-runs it and compares to 1e-6. The same recipe
  applied to a hundred files gives a hundred comparable results, not a hundred
  judgement calls.

If this saves you an afternoon, a star on the repository helps other XPS users find it.

## Released version and main

The latest release is **v0.6.0** (2026-11-10). The `main` branch is ahead of it and
holds the work planned for v0.7.0. Features that are **only on `main`** are marked
**(main)** on this page:

| Only on `main` | Where |
|---|---|
| Composition estimated from the survey | `identify --quantify`, IDENTIFY in the app |
| Composition series over many samples | `summary_series.csv` and `composition_series.png` from `batch`, *Analysis > Composition series…* |
| Instrument sensitivity-factor libraries | `--rsf-library`, `rsf_library:` in a recipe, *Analysis > RSF library…* |
| Chemical-state suggestions | *Assignment* column of the Components tab |
| Three-parameter Tougaard cross-section for polymers | `--tougaard-cross-section polymer`, `tougaard_cross_section:` |
| PDF report per file | `--formats report`, *File > Export report (PDF)…* |
| Links between components | `links:` in a recipe, right-click in the Components tab |
| Valence-band maximum (VBM) | `xps-autofit vbm`, `report: vbm`, *Analysis > Valence-band edge* |
| UPS work function and ionization energy | `xps-autofit ups`, `report: ups`, *Analysis > UPS* |
| REELS band gap | `xps-autofit reels`, `report: reels`, *Analysis > REELS* |
| Band offsets by Kraut's method | `xps-autofit band-offset`, *Analysis > Band offset (Kraut)…* |

The version number on `main` has not been raised yet, so `xps-autofit --version` prints
`0.6.0` for both. `xps-autofit --help` tells them apart: `vbm`, `ups`, `reels` and
`band-offset` are listed only by a `main` build. The full list of changes is under
*Unreleased* in [CHANGELOG.md](CHANGELOG.md).

## Features

| | |
|---|---|
| **Input** | CSV / TXT / TSV / DAT / XY exports (sniffed delimiter, header-based column choice, decimal commas, descending axes, kinetic-energy columns), Excel workbooks `.xlsx` / `.xlsm` (one sheet per region, one column per sample, side-by-side pairs, vendor exports with background / envelope / peak columns) and ISO 14976 VAMAS `.vms` |
| **Backgrounds** | Linear, Shirley, Tougaard (universal, or the three-parameter polymer cross-section **(main)**); *static* (endpoints, optional free linear refinement) or *active* (generated from the fitted envelope with free offset and a scattering factor bounded around the endpoint estimate); `auto` tries them all |
| **Line shapes** | Gaussian, Lorentzian, Voigt, pseudo-Voigt (sum, SGL), GL product (CasaXPS `GL(p)`), asymmetric Doniach-Šunjić (metals), area-normalised; `auto` chooses between Voigt and pseudo-Voigt |
| **Constraints** | Spin-orbit doublets as one component (splitting, area ratio, shared widths), width bounds, shared widths, candidate windows for chemical states, minimum separation, links between components (centre offset, area ratio, same widths; fixed or within a tolerance, CasaXPS-style) **(main)** |
| **Model selection** | AICc / BIC among models that pass the physical checks, parsimony margin, residual diagnostics (Durbin-Watson, runs test, lag-1), multi-start and optional differential-evolution search |
| **Robustness** | Robust loss (`soft_l1`, `huber`, `cauchy`, `arctan`), spike mask, parameter-correlation and relative-error warnings |
| **Quality grade** | A-E per candidate with every deduction listed, in the report, the tables and the app |
| **Uncertainties** | Covariance errors; Poisson or residual bootstrap of areas, centres, widths, fractions, propagated to atomic percentages |
| **Survey identification** | 62 elements, 164 lines (photoelectron and Auger); confidence, matched/missing lines, ambiguities, charge-shift correction; `suggest` turns the result into a recipe (regions around the measured lines, database doublets, Scofield RSFs, C 1s charge reference); a rough composition from the survey itself (`identify --quantify`) **(main)** |
| **Quantification** | Relative composition from RSFs (Scofield table or recipe values), optional escape-depth / transmission exponents, `NOT_CALCULABLE` when a factor is missing, modified Auger parameter for Cu; **(main)** composition series over many samples (depth profiles, ageing series) as a table, a figure and an Origin file, and instrument RSF libraries (CSV / YAML, `--rsf-library`) with the source of every factor recorded |
| **Valence band (main)** | Valence-band maximum by linear extrapolation of the leading edge onto the baseline, automatic or explicit windows, standard error and window sensitivity, Origin-style figure (`xps-autofit vbm`, *Analysis > Valence-band edge* in the app, `report: vbm` regions in recipes and batch runs) |
| **UPS and band alignment (main)** | Work function from the secondary-electron cutoff and ionization energy from the valence edge (He I / He II or any photon energy, biased samples referenced to the Fermi edge, inflection point alongside); band gap from the onset of a REELS loss spectrum (mirrored elastic peak subtracted, linear extrapolation with a resolution-aware threshold fit alongside); heterojunction valence- and conduction-band offsets by Kraut's method with error propagation, alignment type and a band diagram, from typed values, fitted components, VBMs and REELS gaps |
| **Outputs** | CSV, XLSX, JSON project, PNG/SVG/PDF figures in an Origin-style publication look (or the classic look), CSV that OriginLab Origin opens as a labelled workbook (`--formats origin`, *Export for Origin* in the app, opened in Origin when it is installed), per-run summaries, a PDF report per file (summary, composition, one page per region; `--formats report`) **(main)**; `verify` reproduces a project |
| **Desktop app** | Instrument-style PySide6/PyQtGraph window in a dark or light theme: sample tree, live plot with draggable centre lines (Origin-style publication look or a theme-following instrument style), settings panel, Components / Models / Diagnostics / Composition tabs, FIT ALL, charge alignment, undo/redo, editable titles and names, comparison view (overlay, normalise, stack), fixable centres and widths per component, plot options (title, labels, fonts, ranges), "save settings as recipe", bootstrap, batch, export, element identification with recipe suggestion, session files, update notice and installation; **(main)** links between components (right-click), chemical-state suggestions per component, PDF report, VBM, UPS, REELS and Kraut band offsets |
| **Installers** | Windows setup + zip, macOS DMG (Apple Silicon and Intel), Debian/Ubuntu `.deb` + tar.gz, built and smoke-tested on every release |

### Automatic fit and model table

AUTO FIT fits every component count from the minimum to the maximum. The Models tab
keeps all of them, with their statistics, their grade and the check that rejected them.

![Models tab listing fits with one to five components; the four-component model is selected and the five-component model fails a physical check](docs/images/gui_models.png)

*Models tab for the Cu 2p3/2 region above. Clicking a row shows that model on the plot.*

![Diagnostics tab with statistics, residual diagnostics, background parameters and notes as text](docs/images/gui_diagnostics.png)

*Diagnostics tab: statistics, residual tests, the quality line with every deduction, warnings and notes.*

### Survey identification

IDENTIFY (or `xps-autofit identify`) lists the elements whose lines explain the peaks
of a survey, with confidence, matched and missing lines, and overlaps.

![Survey spectrum with the matched lines of C, Cu, O and N marked](docs/images/gui_survey_identify.png)

*Synthetic 0-1200 eV survey of a Cu/O/C/N surface with the identified lines marked.*

### Manual refinement

Drag a centre line, type a value, add or remove a component: the fit is run again and
the result is labelled MANUAL FIT, or WITHHELD when it has no standard errors. The
automatic candidates stay available for comparison.

![S 2p region with two doublets after an interactive refit](docs/images/gui_s2p_manual.png)

*Interactive refit of a synthetic oxidised P3HT S 2p region with two spin-orbit doublets.*

![C 1s region with linked cells in italics in the component table](docs/images/gui_links.png)

*Links between components **(main)**: the C-S/C-N and C-O widths follow C-C/C-H, shown in italics.*

### Composition and comparison

![Composition tab with the atomic percentage, standard deviation and 95 % interval of each region](docs/images/gui_composition.png)

*Composition tab: atomic percentage of each fitted region with its bootstrap standard deviation and 95 % interval. Area, RSF and its source are further right in the table.*

![Two S 2p spectra normalised and stacked in the comparison view](docs/images/gui_compare.png)

*Comparison view: two S 2p spectra normalised and stacked.*

![Atomic percentages of four samples plotted as a series](docs/images/gui_series.png)

*Composition series **(main)** of four synthetic "ageing" samples whose oxidised sulfur grows.*

### Valence band, work function and band gap (main)

![Valence-band spectrum with the edge line, the baseline and their intersection](docs/images/gui_vbm.png)

*Valence-band maximum of a synthetic oxide valence band. True VBM 1.50 eV, reading 1.495 ± 0.019 eV.*

![UPS spectrum with the secondary-electron cutoff and the valence edge](docs/images/gui_ups.png)

*UPS: work function 4.380 eV and ionization energy 5.185 eV of a synthetic He I spectrum made with 4.4 eV and 5.2 eV.*

![REELS loss spectrum with the onset line and the threshold fit](docs/images/gui_reels.png)

*REELS: a synthetic loss spectrum made with a 2.1 eV gap. The linear onset reads 1.987 eV, the threshold fit 2.278 eV. The two readings bracket the true value here and show how much the method decides.*

![Band diagram of Cu2O and ZnO with valence- and conduction-band offsets](docs/images/figure_band_offset.png)

*Band diagram written by `xps-autofit band-offset`. The input numbers are typed example values (see [Quick start](#quick-start)), not a measurement.*

## Install

**Installers (no Python needed)** are attached to every
[release](https://github.com/jongsu-king/xps-autofit-studio/releases/latest).
The files of v0.6.0:

| Platform | File | Size |
|---|---|---|
| Windows 10/11 x64, setup | `XPS-AutoFit-Studio-0.6.0-Windows-x64-Setup.exe` | about 105 MB |
| Windows 10/11 x64, portable | `XPS-AutoFit-Studio-0.6.0-Windows-x64.zip` | about 145 MB |
| macOS 12+ Apple Silicon | `XPS-AutoFit-Studio-0.6.0-macOS-arm64.dmg` | about 120 MB |
| macOS 12+ Intel | `XPS-AutoFit-Studio-0.6.0-macOS-x86_64.dmg` | about 130 MB |
| Debian / Ubuntu x64 | `xps-autofit-studio_0.6.0_amd64.deb` | about 145 MB |
| Linux x64, portable | `XPS-AutoFit-Studio-0.6.0-Linux-x86_64.tar.gz` | about 180 MB |
| Any, Python 3.11+ | `xps_autofit-0.6.0-py3-none-any.whl` | under 1 MB |

Each installer contains the desktop application and the `xps-autofit` command-line tool.
Checksums are in `SHA256SUMS.txt` on the release page.

The builds are **not code-signed**, so the operating system warns at the first start:

- **Windows** SmartScreen: *More info*, then *Run anyway*.
- **macOS** Gatekeeper: right-click the app, choose *Open*, then *Open* again, or run once
  `xattr -dr com.apple.quarantine "/Applications/XPS AutoFit Studio.app"`.
- **Debian / Ubuntu**: `sudo apt install ./xps-autofit-studio_0.6.0_amd64.deb` pulls the Qt
  runtime libraries it needs.

The application looks for a newer release once a day. In a copy installed from one of
these files it can download the release, compare its SHA-256 with `SHA256SUMS.txt` and
install it when you close the program (*Help > Install updates automatically*, on by
default). Both can be turned off; see [docs/installers.md](docs/installers.md).

**Python package** (3.11 or later). The package is **not on PyPI**, so
`pip install xps-autofit` does not work. Install the wheel of the release, or the
`main` branch from GitHub:

```bash
# Release v0.6.0: engine + command line
pip install https://github.com/jongsu-king/xps-autofit-studio/releases/download/v0.6.0/xps_autofit-0.6.0-py3-none-any.whl

# Release v0.6.0 with the desktop application (PySide6, PyQtGraph)
pip install "xps-autofit[gui] @ https://github.com/jongsu-king/xps-autofit-studio/releases/download/v0.6.0/xps_autofit-0.6.0-py3-none-any.whl"

# Current main, with everything marked (main) on this page
pip install "xps-autofit[gui] @ git+https://github.com/jongsu-king/xps-autofit-studio"
```

On Linux with Python 3.11 the `gui` extra installs PySide6 6.11: the Linux build of
PySide6 6.12.0 corrupts the reference count of `None` and Python 3.11 aborts after a
few hundred redraws (Python 3.12+ and macOS / Windows are not affected).

**From a clone** (development):

```bash
git clone https://github.com/jongsu-king/xps-autofit-studio
cd xps-autofit-studio
pip install -e ".[dev,gui]"
pytest
```

## Quick start

These commands run as they are. `synth` writes example spectra with known truth in
several formats, including a survey.

```bash
xps-autofit synth --out examples/data
xps-autofit info examples/data/p3ht_aged_multi.vms
xps-autofit fit examples/data/p3ht_aged_S2p.csv --recipe p3ht --output results
xps-autofit verify results/p3ht_aged_S2p__S_2p.json
```

Output of the fit and of the verification:

```text
examples/data/p3ht_aged_S2p.csv  (1 spectrum/spectra)
  ! charge reference region 'C 1s' not present; no correction applied
  [          ok] S 2p  n=2
      reduced chi-sq 1.11  AICc 278.4  DW 2.02  grade A (99)  weighted=True  model shirley/voigt
      grade: reduced chi-square 1.11 (-1)
      thiophene C-S-C               164.000 ± 0.001   eV  FWHM  0.93  area     19946.4   87.0 %
      thiophene C-S-C (minor)       165.179 ± 0.001   eV  FWHM  0.93  area      9973.2
      sulfonate/sulfate             168.404 ± 0.005   eV  FWHM  1.46  area      2971.2   13.0 %
      sulfonate/sulfate (minor)     169.583 ± 0.010   eV  FWHM  1.46  area      1485.6
  quantification: OK
      S 2p         area      34376.4  RSF   1.677  100.00 at.%

results/p3ht_aged_S2p__S_2p.json: OK (max param rel diff 0.00e+00, envelope diff 0.00e+00)
```

What is in the sample? Identify the elements of a survey, estimate the composition
**(main)** and turn the result into a recipe with one region per element:

```bash
xps-autofit identify examples/data/cu2o_survey.csv
xps-autofit identify examples/data/cu2o_survey.csv --quantify        # (main)
xps-autofit suggest examples/data/cu2o_survey.csv -o cu_survey_recipe.yaml
```

The estimate and the suggested recipe:

```text
  survey composition (OK):
    C    49.8 % +/-  0.2  from 1s      280.3- 289.7 eV
    Cu   19.8 % +/-  0.1  from 2p3/2   928.4- 937.6 eV
    O    27.5 % +/-  0.1  from 1s      526.9- 536.1 eV
    N     2.9 % +/-  0.1  from 1s      394.6- 404.4 eV
  note: survey estimate: Shirley-subtracted areas of one line per element divided by Scofield-like relative intensities; typically 10-20 % relative - fit high-resolution regions for numbers to report

  C 1s         277.0- 293.0 eV  single             RSF 1.0
  Cu 2p3/2     925.0- 941.0 eV  single             RSF 16.73
  O 1s         523.5- 539.5 eV  single             RSF 2.93
  N 1s         391.5- 407.5 eV  single             RSF 1.8
  charge reference: C 1s at 284.8 eV
recipe written to cu_survey_recipe.yaml
```

With your own files (the names are placeholders):

```bash
# Ad-hoc region: Shirley background, Voigt doublet (S 2p), up to 3 components
xps-autofit fit s2p.csv --range 160 172 --doublet 1.18 0.5 --max-components 3

# Metallic Au 4f: active Shirley background and the asymmetric Doniach-Sunjic line
xps-autofit fit au4f.csv --range 80 92 --doublet 3.67 0.75 \
    --background shirley --background-mode active --shape doniach_sunjic

# Spiky detector? Robust loss and a spike mask
xps-autofit fit c1s.csv --range 280 294 --loss soft_l1 --mask-spikes 6

# CasaXPS-style GL(30) product line shape, active Shirley background
xps-autofit fit c1s.csv --range 280 294 --shape gl_product --background shirley --background-mode active

# Uncertainties: 200 bootstrap replicates, propagated to the atomic percentages
xps-autofit fit sample.vms --recipe cbo --bootstrap 200 --output results

# Same recipe for a whole folder; summary tables compare samples
xps-autofit batch ./spectra --recipe cu2o --output results --formats csv,xlsx,json,png

# Is there a newer release?
xps-autofit update-check
```

Valence band, UPS, REELS and band offsets **(main)**:

```bash
# Valence-band maximum by linear extrapolation of the leading edge, with a figure
xps-autofit vbm vb.csv --plot results

# UPS: work function (secondary-electron cutoff) and ionization energy, He I
xps-autofit ups film_ups.csv --plot results

# REELS: band gap from the loss onset (JSON for band-offset --a-gap)
xps-autofit reels cu2o_reels.csv --plot results --json > cu2o_gap.json

# Band offsets of Cu2O/ZnO by Kraut's method (values, fit files, vbm/ups/reels JSON)
xps-autofit band-offset --a-core cu2o_thick.json:"Cu(I)" --a-vbm 0.30+-0.03 \
    --b-core 1021.90+-0.02 --b-vbm 2.90+-0.03 \
    --interface-a-core 932.60+-0.02 --interface-b-core 1021.70+-0.02 \
    --a-gap cu2o_gap.json --b-gap 3.3 --a-name Cu2O --b-name ZnO --plot band.png
```

`band-offset` also takes plain numbers. This command drew the band diagram above:

```console
$ xps-autofit band-offset --a-name Cu2O --a-core 932.40+-0.02 --a-vbm 0.35+-0.05 --a-gap 2.1 \
    --b-name ZnO --b-core 1021.60+-0.02 --b-vbm 2.95+-0.05 --b-gap 3.3 \
    --interface-a-core 932.35+-0.03 --interface-b-core 1021.15+-0.03 --plot band.png
Cu2O: core - VBM = 932.400 ± 0.020 - 0.350 ± 0.050 = 932.050 eV
ZnO: core - VBM = 1021.600 ± 0.020 - 2.950 ± 0.050 = 1018.650 eV
interface: Cu2O core 932.350 ± 0.030, ZnO core 1021.150 ± 0.030, difference -88.800 eV
valence-band offset E_VBM(Cu2O) - E_VBM(ZnO) = +2.200 ± 0.087 eV (the VBM of Cu2O lies 2.200 eV above that of ZnO)
conduction-band offset E_CBM(Cu2O) - E_CBM(ZnO) = +1.000 ± 0.087 eV (the CBM of Cu2O lies 1.000 eV above that of ZnO); staggered (type II)
VBMs at the interface (binding energy): Cu2O 0.300, ZnO 2.500 eV
figure: band.png
```

From Python, with the example data written by `synth`:

```python
from xps_autofit import read_spectra
from xps_autofit.automation.identify import identify_elements
from xps_autofit.automation.model_selection import select_model
from xps_autofit.recipes import load_recipe

survey = read_spectra("examples/data/cu2o_survey.csv")[0]
for cand in identify_elements(survey).candidates:
    print(cand.element, round(cand.confidence, 2), [m.label for m in cand.matched])

spectrum = read_spectra("examples/data/p3ht_aged_S2p.csv")[0]
region = load_recipe("p3ht").region("S 2p")
selection = select_model(spectrum, region)
best = selection.best
print(selection.status, best.grade.letter, best.grade.reasons)
# ok A ['reduced chi-square 1.11 (-1)']
for c in best.result.components:
    print(c.label, round(c.center, 2), round(c.area), c.fraction)
```

More example files and a comparison with the generating values are described in
[examples/README.md](examples/README.md).

## Desktop application

```bash
xps-autofit gui
```

The window follows the layout of instrument software: a sample tree on the left,
the live spectrum in the centre (raw data, background, components with draggable
centre lines, envelope, residual with the ±1σ band, cursor readout), fit settings
and the Components / Models / Diagnostics / Composition tabs on the right, a log at the bottom
and a status lamp (IDLE, FITTING, CONVERGED, AMBIGUOUS, WITHHELD, NEEDS REVIEW, FAILED, MANUAL FIT).
AUTO FIT runs the same model selection as the command line in a background
thread; dragging a centre line, editing a cell or adding / removing a component
refits; UNCERTAINTY bootstraps the displayed fit; IDENTIFY lists the elements of a
survey and marks their lines; EXPORT and BATCH write exactly the files the CLI
writes. Files and folders can be dropped on the window; tables copy to the
clipboard; a newer release shows in the status bar.

| Action | Key | What it does |
|---|---|---|
| AUTO FIT | F5 | Full model selection for the selected spectrum |
| FIT ALL | Shift+F5 | Queues an automatic fit for every loaded spectrum |
| UNCERTAINTY | F7 | Bootstrap of the displayed fit |
| IDENTIFY | F8 | Elements of the selected survey |
| ALIGN | Ctrl+Shift+A | Charge correction of every spectrum of the file from its reference region |
| BATCH | Ctrl+B | A recipe applied to files or folders |
| EXPORT | Ctrl+E | The same files as the command line |
| Undo / Redo | Ctrl+Z / Ctrl+Shift+Z | Manual edits of the displayed spectrum |
| Save / open session | Ctrl+S / Ctrl+Shift+O | `.xpsession` file with files, titles, shifts, recipe and fits |

![Light theme with the Origin-style plot](docs/images/gui_light_theme.png)

*Light theme with the Origin-style plot. Theme and plot style are chosen independently in the View menu.*

![Dark theme with the instrument plot style](docs/images/gui_plot_instrument.png)

*Dark theme with the instrument plot style.*

The complete description of every menu is in [docs/gui.md](docs/gui.md).

## Recipes

A recipe is a YAML file with one entry per region: energy range, background,
peak shape, width bounds, doublet definition, candidate chemical states with
windows, the allowed number of components, robustness options and the RSF.
Built-in recipes:

| Recipe      | Regions                                 | Purpose                                              |
|-------------|-----------------------------------------|------------------------------------------------------|
| `p3ht`      | C 1s, S 2p                              | Thiophene S 2p doublet and sulfur oxidation          |
| `cu2o`      | Cu 2p3/2, Cu LMM, O 1s, C 1s            | Cu states, satellites, Auger parameter (Cu(0)/Cu(I)) |
| `cbo`       | Cu 2p3/2, Bi 4f, O 1s, C 1s             | CuBi2O4: Cu/Bi states; composition when RSFs given   |
| `sam_2pacz` | P 2p, N 1s, C 1s, O 1s                  | Phosphonic-acid SAM formation                        |

`xps-autofit recipes --show p3ht` prints a recipe; copy it, edit it and pass the
path with `--recipe my_recipe.yaml`. The keys used most:

| Key of a region | Values | Default |
|---|---|---|
| `range` | binding-energy window (eV) | whole spectrum |
| `background: type` | `none`, `linear`, `shirley`, `tougaard`, `auto` | `shirley` |
| `background: mode` | `static`, `active`, `auto` | `static` |
| `background: scatter_window` | relative window of the active scattering factor, `null` = free | `0.3` |
| `shape` | `gaussian`, `lorentzian`, `voigt`, `pseudo_voigt`, `gl_product`, `doniach_sunjic`, `auto` | `voigt` |
| `doublet` | splitting, area ratio, tolerances, or `auto` (database) | none |
| `candidates` | label, centre and window of each chemical state; `links` **(main)** | none |
| `min_components`, `max_components` | range of the component search | `1`, `3` |
| `criterion` | `aicc`, `bic`, `aic` | `aicc` |
| `min_improvement` | criterion units a richer model must gain | `2.0` |
| `optimizer` | `leastsq`, `global` (differential evolution first) | `leastsq` |
| `rsf`, `rsf_applies_to` | sensitivity factor; `total` doublet area or `major` line | none, `total` |

All keys, with comments, are in [docs/recipes.md](docs/recipes.md).

Candidate positions and spin-orbit data are typical literature values collected in
`xps_autofit.database`. They constrain fits and suggest assignments; they are not a
substitute for your own references.

## How the automatic fit decides

```mermaid
flowchart TD
    A["Spectrum file<br/>CSV, Excel, VAMAS"] --> B["Reader<br/>binding-energy axis, counts or cps"]
    B --> C["Region of the recipe<br/>charge correction, spike mask"]
    C --> D["Background<br/>static or active"]
    D --> E["Peak and shoulder detection<br/>starts for n components"]
    E --> F["Least-squares fit of every start<br/>n = min to max"]
    F --> G["Physical checks"]
    G -->|pass| H["AICc or BIC<br/>with parsimony margin"]
    G -->|fail| I["Rejected, reason kept"]
    H --> J["ok, ambiguous, withheld or needs_review<br/>grade A to E"]
    I --> J
    J --> K["Bootstrap, composition"]
    K --> L["Tables, figures, project JSON"]
    L --> M["verify re-runs the fit"]
```

For each component count *n* from `min_components` to `max_components` the program
fits several starts (detected peaks and shoulders, residual-guided additions,
jittered copies) and keeps the best. Each model is then checked:

| Check                               | Effect                      |
|-------------------------------------|-----------------------------|
| Area < 3 sigma from zero            | model rejected              |
| Height < 3 x local noise            | model rejected              |
| Centre at the region edge           | model rejected              |
| Two majors closer than `min_separation` | model rejected          |
| Width pinned at a bound             | warning                     |
| Centre outside all candidate windows | warning (or rejection with `require_assignment: true`) |
| Residual autocorrelated (Durbin-Watson < 1) | warning; breaks ties towards the model with a white residual |
| Two components' parameters > 98 % correlated | warning: not independently determined |
| Area uncertain by > 50 %            | warning                     |

Among the accepted models the lowest AICc (default) or BIC wins. If the next model
is within 2 units the result is `ambiguous` and the simpler model is reported -
unless the simpler model leaves a structured residual and the richer one does not.
If nothing passes, the statistically best model is returned with status
`needs_review`. If an area of the chosen model has no standard error, the result is
`withheld` instead of `ok` or `ambiguous`. Each candidate also receives a **grade**
A-E (chi-square, residual structure, violations, warnings, standard errors,
degeneracy, convergence) with its deductions listed, so a batch can be triaged at a
glance. With `background: {type: auto, mode: auto}` and `shape: auto` the background
and the line shape are chosen the same way.

Doublets are one component: the minor line is tied to the major by
`center + splitting`, `area * ratio` and shared widths, so S 2p3/2 and 2p1/2 are
never interpreted as two chemical species.

### Formulas and where they live

| Quantity | Formula | Code |
|---|---|---|
| Shirley background | $B(E) = I_{lo} + (I_{hi} - I_{lo}) Q(E)/Q_{total}$, $Q$ = running integral of the background-subtracted signal | `core/background.py` |
| Active background | $B(E) = \mathrm{offset} + k S_{env}(E)$, $S_{env}$ = Shirley or Tougaard integral of the fitted envelope, offset and $k$ fitted with the peaks | `core/background.py`, `core/fitting.py` |
| Tougaard, universal | $F(T) = B T/(C + T^2)^2$, $C$ = 1643 eV² | `core/background.py` |
| Tougaard, polymer **(main)** | $F(T) = B T/((C - T^2)^2 + D T^2)$, $C$ = 551, $D$ = 436 eV² | `core/background.py` |
| Model choice | $AIC = \chi^2 + 2k$, $AICc = AIC + 2k(k+1)/(n-k-1)$, $BIC = \chi^2 + k \ln n$ | `core/fitting.py`, `automation/model_selection.py` |
| Durbin-Watson | $\sum (r_i - r_{i-1})^2 / \sum r_i^2$ on the weighted residual | `core/fitting.py` |
| Composition | $n_i = (A_i/D_i)/\sum_j (A_j/D_j)$, $D_i = RSF_i \cdot KE_i^{a+b}$ | `core/quantification.py` |
| Auger parameter | $\alpha' = BE + KE$ | `core/quantification.py` |
| Work function, ionization energy **(main)** | $\Phi = h\nu - E_{cut}$, $IE = h\nu - (E_{cut} - E_{VBM})$ | `automation/ups.py` |
| Valence-band offset **(main)** | $\Delta E_V = (C_A - V_A) - (C_B - V_B) - (C_{A,int} - C_{B,int})$ | `automation/band_offset.py` |
| REELS threshold fit **(main)** | $A(\Delta - E_g)_+^{n}$ convolved with the measured elastic peak | `automation/reels.py` |

Paths are relative to `src/xps_autofit/`. The full procedure, with the tests behind each
default, is in [docs/algorithm.md](docs/algorithm.md).

### Charge referencing

Recipes may define a charge reference (for example adventitious C 1s at 284.8 eV).
It is applied only when that region is present and prints a warning every time:
the adventitious-carbon position varies between samples (Greczynski & Hultman 2020).
Use `--no-charge-correction` to disable it; the applied shift is stored in every
output. If the position of the reference component has no standard error, the shift is
still applied but marked `withheld` (`charge_shift_status` in `summary_regions.csv` and
the project files, a message on the command line, a line in the PDF report): every
binding energy of that file depends on it. On a charged sample the lines leave their
windows and a neighbour can take the reference's name. When another line makes the pattern
of the region fit the recipe better, or the reference is not found, that line is used
instead and the status is `needs_review`, as it is for a reference below 10 % of the area:
look at the reference region before using the energies ([docs/algorithm.md](docs/algorithm.md), section 6).

## Outputs

For each file and region (`<file>__<region>`):

- `_components.csv` - centre, FWHM, area with standard errors, fraction, Gaussian /
  Lorentzian widths, asymmetry
- `_fit.csv` - energy, raw, background, net, envelope, residual, each component
- `_models.csv` / `_models.png` - every candidate model with AICc, BIC, chi-square,
  Durbin-Watson, largest correlation, grade and the physical checks
- `.png` / `.svg` / `.pdf` - publication figure with residual panel, in the
  Origin-style look by default (white canvas, black frame on all four sides,
  inward ticks, Arial-type labels, red envelope, boxed legend); `--figure-style
  classic` gives the earlier look with a soft grid
- `.json` - project file: data, settings, initial values, parameters, mask,
  correlations, grade, versions
- `.xlsx` - the same tables in one workbook
- `_origin.csv` / `_origin_components.csv` (`--formats origin`) - the fit curves
  (binding energy as X, raw, background, envelope, each component on the
  background, residual) and the component table with Origin's three label rows
  (Long Name, Units, Comments): drop the file onto OriginLab Origin, or open it
  there, and the workbook comes up with named columns and units, ready to plot

Per file with `--formats report` **(main)**: `<file>_report.pdf` - a summary page (file, recipe,
version and date, every region with status, component count, background / shape,
reduced chi-square and grade, the composition with the source of each RSF) and one
page per fitted region (figure, component table with suggested chemical states,
selection notes); `report: vbm` regions add a valence-band table to the summary page
and a page per VBM with its figure, `report: ups` regions a UPS table and a page per
reading, `report: reels` regions a REELS table and a page per band gap.

Per run: `summary_regions.csv` (with `grade`, `quality_score`, `durbin_watson`,
`max_correlation`; on `main` also `vbm_eV` and its error for `report: vbm` regions,
`ups_work_function_eV`, `ups_ionization_energy_eV` and their errors for `report: ups`
regions, `reels_band_gap_eV`, `reels_band_gap_fit_eV` and the onset exponent for
`report: reels` regions),
`summary_components.csv`, `summary_quantification.csv` (and
`summary.xlsx`). When two or more files have a composition **(main)**: `summary_series.csv`
(one row per file in natural name order, one atomic-percent column per element)
and `composition_series.png` - a depth profile or sample series at a glance - plus
`summary_series_origin.csv` with `--formats origin`.

![Origin-style publication figure of an S 2p fit](docs/images/figure_s2p_origin.png)

*Figure written by `xps-autofit fit` for the synthetic oxidised P3HT S 2p region.*

Standard errors come from the covariance matrix (rescaled by reduced chi-square
only for unweighted fits). `--bootstrap N` adds Poisson or residual bootstrap
standard deviations and percentiles (areas, centres, widths, fractions) to the
project file and propagates them to the atomic percentages in
`summary_quantification.csv`.

## File formats

| Format | Notes |
|--------|-------|
| CSV / TSV / TXT / DAT / XY / ASC | Delimiter sniffed; header used to find energy and intensity columns; decimal commas; descending axes; several numeric blocks per file (a block without its own header takes the one before it, with a note); `Kinetic Energy` columns converted (photon energy from `--photon-energy`, default Al K-alpha 1486.6 eV) |
| Excel `.xlsx` / `.xlsm` | Every worksheet scanned for numeric tables; energy column by header (`Binding Energy (eV)`, `BE`, `KE`, `eV`) or as the monotonic column; one sheet per region, one intensity column per sample on a shared axis, energy/intensity pairs side by side, several tables per sheet; vendor `Background` / `Envelope` / `Residual` / peak columns skipped in favour of the measured `Counts / s`; `Photon energy`, `Dwell time`, `Number of scans` rows used; sheet or table titles like `C1s Scan` matched to recipe regions; `--sheet`, `--energy-col`, `--intensity-col` override |
| VAMAS `.vms` | ISO 14976 NORM / REGULAR and IRREGULAR scans; kinetic energy converted with the source energy; dwell time and scans kept for weights. Files with parameter inclusion/exclusion lists are rejected with a message |

Intensity in **counts** enables Poisson weighting. For **cps** files weights need the
dwell time and number of scans (read from VAMAS, or `dwell_time_s` / `n_scans` from
Python). Otherwise the fit is unweighted and the project says so.

Vendor binary formats are not supported; export VAMAS or ASCII from the instrument
software. Readers for additional formats can be registered with
`xps_autofit.readers.register_reader`.

## Repository layout

| Path | Content |
|---|---|
| `src/xps_autofit/core/` | Backgrounds, line shapes, fitting, constraints, grade, bootstrap, quantification |
| `src/xps_autofit/automation/` | Peak detection, model selection, batch runs, survey identification, recipe suggestion; on `main` also survey composition, series, VBM, UPS, REELS, band offsets |
| `src/xps_autofit/readers/` | CSV, Excel and VAMAS readers and their registry |
| `src/xps_autofit/database/` | Binding energies, survey lines, sensitivity factors, with sources |
| `src/xps_autofit/recipes/` | Built-in recipes (YAML) |
| `src/xps_autofit/export/` | Tables, figures, project JSON, Origin CSV, PDF report |
| `src/xps_autofit/gui/` | Desktop application (PySide6, PyQtGraph) |
| `src/xps_autofit/cli.py`, `synthetic.py` | Command line; generator of synthetic spectra |
| `examples/` | Comparison with the known truth, screenshot script |
| `tests/` | Test suite |
| `docs/` | Algorithm, application, recipes, installers, pictures |
| `packaging/`, `.github/workflows/` | Installer scripts; CI, installer and publishing workflows |

The engine (`core`, `automation`, `readers`, `database`, `export`) runs without Qt and
never talks to the network.

## Validation

`tests/` contains synthetic-data tests (known truth) for:

- peak-shape normalisation and FWHM, including the Doniach-Šunjić line and the
  recovery of its asymmetry from a synthetic metallic line
- Shirley recovery of a Shirley-type background; Tougaard endpoint behaviour; the
  polymer cross-section recovering S 2p areas within 2 % on a polymer-type loss
  background where the universal one is at least twice as far off;
  active Shirley and Tougaard recovering offset and scattering factor
- recovery of centre, area and FWHM of single and overlapping Voigt peaks
- shoulder detection, residual diagnostics and the residual tie-break
- robust loss and spike mask recovering both S 2p doublets from spiked data;
  correlation warnings on unresolved components; the grade on good and bad fits
- element identification on seven synthetic surveys with no false element and the
  Bi 4f / S 2p overlap reported as ambiguous
- bootstrap propagation to atomic percentages
- the active background's scatter window on the C 1s case that motivated it; the GL
  product line (normalisation, limits, width, fit recovery); the quantification
  correction arithmetic and its recipe round trip
- the desktop application offscreen: loading, fitting, FIT ALL, dragging, editing,
  renaming, undo/redo, charge alignment, composition, comparison view, bootstrap,
  export, the PDF report, the Tougaard cross-section selector, batch,
  identification, the update notice, the light and dark themes and
  the Origin-style / instrument plot styles (box axes, inward ticks, colours,
  persistence, redraw of the current fit)
- preservation of S 2p splitting and area ratio; correct component count on fresh
  and oxidised P3HT-like spectra; no over-fitting at low signal-to-noise
- descending and non-uniform energy axes
- CSV variants, kinetic-energy columns, a VAMAS round trip and Excel workbooks in
  every supported layout (sheet per region, shared-axis series, side-by-side pairs,
  vendor exports, metadata rows, column overrides, content sniffing)
- identical results from batch and single runs
- Origin-style and classic figures (box axes, tick direction, colours), recipe
  suggestion from a synthetic survey (regions, doublets, RSFs, charge reference,
  charged sample, command line) and session files (titles, shifts, fits, recipe
  restored in a fresh window; missing files tolerated; project files rejected;
  open fits kept)
- instrument RSF libraries (CSV / YAML reading, errors, precedence over the recipe
  and Scofield values, batch, recipe key, command line, the app) and the chemical-state
  suggestions of the Components table
- survey composition against four synthetic surveys of known composition (within
  6 % relative; KE correction, charging, missing counting statistics) and the
  composition series (natural order, summed regions, missing samples, batch table,
  figure and Origin file, the app's dialog and exports)
- Origin export (label rows, column order, values, component table, comparison
  pairs, batch format, finding Origin under Program Files, opening the file) and
  redraws that release their plot items
- the valence-band maximum on synthetic valence bands (within 0.04 eV at 0.5 eV
  resolution, the low reading at 0.9 eV resolution, explicit windows, refused
  ranges, the flat-baseline fallback, command line, figures, the app, a batch of
  three films with a `report: vbm` recipe region)
- UPS work function and ionization energy on synthetic spectra (Chung-Everhart
  secondaries; the work function reads about a third of the resolution low, 0.02 eV
  at 0.1 eV resolution, the bias documented; Fermi-level references for biased and
  kinetic-energy spectra, coarse steps, command line, the app, a batch with a
  `report: ups` region and the PDF report) and Kraut band offsets (hand calculation,
  error propagation, alignment types, values from fit and VBM files, the app's
  dialog, band diagram)
- REELS band gaps on synthetic loss spectra (onsets rising as `u^0.5`, `u`, `u^1.5`
  under a Drude plasmon, elastic peaks of 0.5-1.2 eV, gaps 1.5-5.5 eV: the linear
  onset reads 0.1-0.5 eV low for bending onsets, the threshold fit within about 0.2
  eV for elastic peaks up to 0.8 eV wide, the bias table in `docs/algorithm.md`;
  kinetic, binding and loss axes, short gain sides, fixed windows, command line,
  gaps from `reels` JSON in Kraut offsets, the app, a batch with a `report: reels`
  region and the PDF report)
- links between components (offset, ratio and widths followed exactly or within a
  tolerance, error propagation, cycles and unknown targets refused, recipe and
  project round trips, renames, the component table, the app's context menu) and a
  degenerate lowest-chi-square start no longer discarding a component count
- parameter locks (fixed widths and centres survive a refit and a drag), plot
  options (labels, fonts, legend, fills, ranges, persistence, dialog round trip)
  and recipes saved from the settings panel (with the fitted components as
  candidate states)
- project save / load / verify, including robust fits
- the desktop application headless (fits, drag refit, bootstrap, identification,
  update notice, settings round trips)

Run `pytest` to execute them (303 tests on `main`, about eight minutes). Comparisons with real instrument
data and with other programs are part of the v1.0 plan and have not been done yet;
if you can share measured spectra for that, please open a discussion.

## Limits

- **No validation on measured spectra yet.** Everything above was checked on synthetic
  data with known truth. Compare with your usual procedure before you publish a number.
- **Suggestions are not assignments.** Survey identification, chemical-state suggestions
  and candidate windows use typical literature positions. Real surveys add satellites,
  plasmons and charging; confirm with high-resolution regions.
- **Survey composition** is an estimate: 10-20 % relative should be expected on real
  surveys.
- **The Doniach-Šunjić line is never chosen by `auto`.** Its tail and the background trade
  against each other, so the criterion can prefer it on symmetric data. Select it for
  metals yourself.
- **The active background is not better in every case.** On overlapping C 1s components
  it can trade area with the peaks; the static form is therefore the default.
- **UPS work functions read low by about a third of the energy resolution**, more than the
  standard error shows. Compare values measured at the same resolution.
- **REELS gaps depend on the reading.** The linear onset reads low when the onset bends;
  look at the threshold fit as well.
- **A batch on a mixed folder also fits what merely covers the energy range.** A survey in
  the folder is matched to every region it contains, and usually ends as `needs_review`
  with a low grade. Filter the summary by status and grade.
- **Vendor binary files** and VAMAS files with parameter inclusion/exclusion lists are not
  read.

## Troubleshooting

| Symptom | Cause and remedy |
|---|---|
| `pip install xps-autofit` finds no package | The package is not on PyPI. Use the wheel of the release or the GitHub address ([Install](#install)) |
| `invalid choice: 'vbm'` (or `ups`, `reels`, `band-offset`) | You run v0.6.0. These commands are only on `main` |
| `no recipe region matches the energy ranges in this file` | At least 60 % of a region's range must be covered by the spectrum. Check the axis with `xps-autofit info FILE`, or give `--range` |
| Energies are far off | A kinetic-energy axis was converted with the wrong photon energy; pass `--photon-energy` |
| Wrong column read | `--energy-col`, `--intensity-col` and, for Excel, `--sheet` |
| `weighted=False` in the report | The intensity is in cps without dwell time and scans, or arbitrary. Export counts, or give `--intensity-unit counts` if they are counts |
| `ambiguous` | Two models are within the margin. Read the Models tab or `_models.csv`; constrain widths or candidates from chemistry |
| `withheld` | An area has no standard error, usually because a width or centre ended on its limit (named in the notes). Do not report the areas as they are: check whether that limit or that component is right for the sample, change the recipe and fit again |
| `needs_review` | No model passed the physical checks. The reasons are listed under the fit |
| `NOT_CALCULABLE` in the composition | A sensitivity factor is missing; add `rsf` to the region |
| `WITHHELD` in the composition | An area in it has no standard error; the note names the region. Settle that region's fit first (see `withheld` above): every percentage depends on it |
| Windows or macOS refuses to start the app | The builds are unsigned; see [Install](#install) |
| No update check wanted (managed computers) | *Help > Check for updates at startup*, or set `XPS_AUTOFIT_NO_UPDATE_CHECK=1` |
| Origin is not found on Windows | Set `XPS_AUTOFIT_ORIGIN` to the program's path |

## Roadmap

| Phase | Version | Content |
|-------|---------|---------|
| 1 | v0.1.0 | Fitting core, readers, Shirley/Tougaard, Voigt, doublets, model selection, CLI, exports |
| 2 | v0.2.0 | PySide6 + PyQtGraph desktop app, interactive peak editing |
| 3 | v0.3.0 | Active backgrounds, Doniach-Šunjić line, residual diagnostics, bootstrap composition errors, diagnostics / uncertainty in the app, installers |
| 3 | v0.4.0 | Robust loss and spike mask, parameter correlations, quality grade, survey element identification, update notice |
| 3 | v0.5.0 | Composition tab, charge alignment, FIT ALL, undo/redo, comparison view with stacked series, bounded active background, GL product line, energy-dependent quantification correction |
| 3 | v0.6.0 | Session files, recipe suggestion from a survey, Origin-style figures and plot, Origin export, parameter locks, plot options, automatic installation of updates, Intel Mac build (latest release) |
| 3 | v0.7.0 | Survey composition, composition series (depth profiles, sample series), instrument RSF libraries, chemical-state suggestions in the app, polymer Tougaard cross-section, PDF report, links between components, valence-band maximum, UPS work function and ionization energy, REELS band gap, Kraut band offsets (on `main`, not released) |
| 4 | v1.0.0 | Validation against measured data and other software |
| 5 | v2.0 | PCA / multivariate analysis, large batches, model recommendation |

## Contributing and citing

Report a problem in [Issues](https://github.com/jongsu-king/xps-autofit-studio/issues)
with the version, the command or the steps, and if possible the project JSON.
Security reports go through a private advisory, see [SECURITY.md](SECURITY.md).

Issues and pull requests are welcome: see [CONTRIBUTING.md](CONTRIBUTING.md) (ground rules: the
engine stays GUI-free, fits run on raw data, every number reproduces, reference
data cite a source). Questions and fitting advice go to
[Discussions](https://github.com/jongsu-king/xps-autofit-studio/discussions).

[CITATION.cff](CITATION.cff) has the citation metadata (GitHub shows a *Cite this repository*
button). Every release is archived on Zenodo: the concept DOI
[10.5281/zenodo.24071088](https://doi.org/10.5281/zenodo.24071088) always resolves
to the latest version, and each release has its own DOI (0.6.0:
[10.5281/zenodo.24096285](https://doi.org/10.5281/zenodo.24096285); 0.5.0:
[10.5281/zenodo.24071089](https://doi.org/10.5281/zenodo.24071089)).

## License

MIT. See [LICENSE](LICENSE). Reference data compiled from public sources are cited in
`xps_autofit/database`.
