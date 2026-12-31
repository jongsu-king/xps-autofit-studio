# Desktop application

```bash
pip install "xps-autofit[gui]"
xps-autofit gui
```

The window follows the layout of instrument software: samples on the left, the
live spectrum in the centre, fit settings and result tables on the right, a log at
the bottom and a status lamp in the status bar (IDLE / FITTING / CONVERGED /
AMBIGUOUS / WITHHELD / NEEDS REVIEW / FAILED / MANUAL FIT).

![Main window after an automatic fit of a Cu 2p3/2 region](images/gui_main_cu2p.png)

## Workflow

1. **Open files…**, **Open folder…**, the **Recent files** menu, or drop files and
   folders onto the window (CSV, TXT, VAMAS, Excel workbooks, …). Each spectrum in a
   file becomes a row under its file in SAMPLES: for a workbook, one row per
   worksheet, per table, or per intensity column, named after the sheet, the table
   title or the column header. **Remove spectrum** (Delete) takes the selected
   row out again.
2. Pick a **Recipe**; the region matching the selected spectrum is chosen
   automatically and its settings fill the panel. Without a recipe the panel is an
   ad-hoc region: set element/line (the doublet is filled from the database), range,
   background type and **mode** (static / active / auto), the **Tougaard**
   cross-section (universal, or polymer for organic films; a recipe's own constants
   show as *custom*), shape (including the
   asymmetric `doniach_sunjic` line with its asymmetry bound), component count and
   width bounds.
3. **AUTO FIT** (F5) runs the full model selection in a background thread. The plot
   shows raw data, background (static + linear refinement, or the active
   background), each component with a draggable centre line, the envelope and the
   residual with the ±1σ band. A hairline cursor follows the mouse in both panels
   and the status bar reads out energy and intensity. The Components tab lists
   centres, FWHM, areas with standard errors, the fraction per chemical component,
   the asymmetry and an **Assignment** suggestion - the reference chemical state of
   the built-in database whose typical range holds the centre (+/- 0.5 eV), with all
   matches and their distances in the tooltip (a suggestion from typical values, not
   an assignment); the Models tab lists every candidate with its variant
   (background / shape), criterion, reduced chi-square, Durbin-Watson statistic and
   the physical checks it failed (click a row to view that model); the
   Diagnostics tab is a monospace readout of the statistics, residual diagnostics,
   background parameters, warnings and notes.

   ![Models and diagnostics tabs](images/gui_diagnostics.png)

4. To adjust: drag a centre line (refits on release when *Refit when a peak is
   dragged* is on), double-click a centre or width cell to type a value, or use
   **+ Component** (placed at the largest residual) and **- Component** (selected
   row). Manual results are labelled MANUAL FIT and keep the automatic candidates
   for comparison. When a manual refit ends without standard errors (a width or
   centre on its limit) the label is WITHHELD, as for an automatic fit, and the log
   and the Diagnostics tab name the parameter: fix it, remove the component, or fit again with a wider
   range in the recipe. Fixing it brings the errors back, but they then hold only
   for the value you fixed.
   - **Names.** Double-click a component's name in the Components tab (or select
     the row and press Shift+F2, *Analysis > Rename component…*) to call it what
     it is (`C-C`, `C-O`, `S(VI)` …). The minor doublet line, the legend, the
     centre-line label, the Diagnostics readout, a bootstrap and every export use
     the new name; nothing is refitted and the fit status does not change. Empty
     and duplicate names are refused (the log says why).
   - **Titles.** Double-click a spectrum in SAMPLES (or F2, *File > Rename
     spectrum…*) to give it a title. It replaces the name read from the file in
     the tree, the plot title, the exported figure and the project file (with a
     `rename` step in the spectrum history); output file names keep the source
     file's stem, so a renamed spectrum still overwrites its own earlier export.
5. **UNCERTAINTY** (F7) bootstraps the displayed fit (Poisson replicates for
   counts, resampled residuals otherwise) and adds standard deviations and 95 %
   intervals of areas, fractions and centres to the Diagnostics tab. The bootstrap
   is cleared when the model changes.
6. **EXPORT** (Ctrl+E) writes the same files as the command line for the current
   spectrum (CSV, XLSX, JSON project, PNG/SVG/PDF in the Origin-style publication
   look, optional bootstrap);
   **Export for Origin…** (Ctrl+Alt+E) writes what is on screen as CSV that
   OriginLab Origin opens as a labelled workbook (Long Name, Units and Comments
   rows): the fit curves and the component table, the X/Y pairs of the comparison
   view, or the bare spectrum. On Windows the file is opened in Origin at once when
   the program is found (`Program Files\OriginLab`, or the path in the
   `XPS_AUTOFIT_ORIGIN` environment variable); otherwise it opens in the default
   program and can be dragged into Origin.
   **Export report (PDF)…** (Ctrl+Alt+R) writes one PDF for the file of the
   selected spectrum: a first page with the file, recipe, version and date, every
   fitted region (status, component count, background / shape, reduced
   chi-square, grade) and the composition with the source of each sensitivity
   factor, then one page per region with the figure, the component table
   (including the suggested chemical state) and the selection notes. Valence-band
   maxima found with *Analysis > Valence-band edge* on spectra of the file add a
   table to the first page and one page each with the figure; UPS readings
   (*Analysis > UPS*) and REELS band gaps (*Analysis > REELS*) add a table and a
   two-panel page each.
   **Save plot image…** (Ctrl+Shift+S) saves the live view as PNG; **Copy table**
   (Ctrl+Shift+C, or Ctrl+C inside a table) puts the current table on the clipboard
   as tab-separated text for a spreadsheet.
7. **BATCH** (Ctrl+B) applies a recipe to files or folders and shows the summary
   table; the per-file outputs land in the chosen folder.
8. **IDENTIFY** (F8) runs the survey element identification on the selected
   spectrum: the elements whose lines explain the peaks are listed with their
   confidence, matched and missing lines and ambiguities, and the matched lines are
   marked on the spectrum (see `algorithm.md`, section 11). The survey's rough
   composition (one line per element, Shirley-subtracted area over its relative
   intensity) goes to the log and, while the file has no fitted region, to the
   Composition tab. **Analysis > Suggest
   recipe from survey…** then writes a recipe YAML with one region per identified
   element (range around the measured line, database doublet for an unresolved
   p/d/f level, Scofield RSF, C 1s as charge reference) and selects it in the
   Recipe box, ready to edit and to use with FIT ALL or BATCH.
9. **FIT ALL** (Shift+F5) queues an automatic fit for every loaded spectrum: the
   recipe region is matched by energy range for each one, the selected spectrum
   uses the panel settings exactly as AUTO FIT does. The lamp shows the running
   fit and the SAMPLES column fills in as the queue drains.
10. **ALIGN** (Ctrl+Shift+A) is the charge correction. With the reference region
    fitted (usually C 1s), it asks for the reference binding energy (the recipe's
    `charge_reference` value, 284.8 eV by default) and shifts *every spectrum of
    the same file* so that the chosen component - the selected table row, else the
    recipe's reference component, else the largest line - sits at that energy. The
    shift is written to each spectrum's history (`charge correction: ...`) and so
    to the project files, the regions that had a fit are refitted, and the
    adventitious-carbon caveat is logged. If the component's position has no standard
    error the shift is applied all the same, but the log, the history, the session file
    and the PDF report call it withheld. When no row is selected and the recipe's
    reference is missing or does not fit the pattern of the lines (`algorithm.md`,
    section 6), the line that fits best is proposed and the dialog, log, history and
    report say that it needs review. Aligning again on a sound reference after the refit
    removes either mark, also when nothing has to move.
11. **Undo / Redo** (Ctrl+Z / Ctrl+Shift+Z, *Edit* menu) step through the manual
    edits of the displayed spectrum: drags, typed values, added or removed
    components and renames. A new AUTO FIT starts a new history.

![Interactive refit of an S 2p region with two doublets](images/gui_s2p_manual.png)

![Survey with identified element lines](images/gui_survey_identify.png)

![Composition tab after fitting both regions of a sample](images/gui_composition.png)

## Composition

The **Composition** tab turns the fitted regions of the current file into atomic
percentages, with the arithmetic of the batch summary: the area of each region
(doublet total or major line, as the recipe's `rsf_applies_to` says) divided by
its RSF - an instrument library's value when one is loaded (*Analysis > RSF
library…*, CSV `element,line,rsf` or YAML; remembered; *Use the recipe's RSFs*
clears it), else the recipe's value or, failing that, the Scofield cross-section from the
built-in table, with the source shown - and by `KE^(a + b)` when the recipe asks
for the escape-depth / transmission correction (`algorithm.md`, section 12). The
kinetic energy of each line, the atomic percentages and, when every region has a
bootstrap, their standard deviations and 95 % intervals are listed; a missing
factor makes the sample `NOT_CALCULABLE` and the row red rather than guessed.
When an area has no standard error the line above the table starts with WITHHELD and
names the region, and the percentages are orange instead of green.
*Copy table* puts it on the clipboard. A survey that has been through IDENTIFY and
has no fitted region shows its survey estimate here instead, marked as such.

## Valence-band edge

**Analysis > Valence-band edge (VBM)** (Ctrl+Shift+V) reads the valence-band maximum
of the selected spectrum: a line through the leading edge meets a line through the
baseline below it (`algorithm.md`, section 13). The plot shows both lines and the
VBM; the log gives the VBM with its standard error, how far it moves with the edge
window, the energy ranges used and the first band maximum. Load the valence-band
region with some baseline below the edge (to about -2 eV); a range that starts on
the edge is refused with a message. `xps-autofit vbm` does the same from the
command line, with explicit windows and an Origin-style figure. When the recipe in
use has a `report: vbm` region covering the spectrum, its range and edge window
are used (the log says so), as in a batch run. **Save VBM figure…** writes the
Origin-style figure (PNG, SVG or PDF by the extension).

![Valence-band maximum of a synthetic oxide valence band](images/gui_vbm.png)

## UPS: work function and ionization energy

**Analysis > UPS: work function and ionization energy…** (Ctrl+Shift+U) asks for the
source (He I, He II or another photon energy; the file's when it has one) and where
the Fermi level lies on the spectrum's axis (0 when the binding energy is already
referenced to it; for a biased sample, where the Fermi edge of a metal measured
under the same bias appears). It then reads the secondary-electron cutoff (work
function = h nu - cutoff) and the valence edge (ionization energy = h nu - (cutoff -
VBM)) by linear extrapolation (`algorithm.md`, section 14). The plot shows the
spectrum on its Fermi-referenced axis with both pairs of lines and both markers; the
log gives the work function with its standard error, the cutoff, the inflection
point, the VBM and the ionization energy. **Save UPS figure…** writes the
two-panel Origin-style figure; `xps-autofit ups` and `report: ups` recipe regions do
the same from the command line and in batch runs.

![Work function and ionization energy of a synthetic P3HT UPS spectrum](images/gui_ups.png)

## REELS: band gap

**Analysis > REELS: band gap…** (Ctrl+Shift+G) reads the band gap of the selected
REELS spectrum from the onset of its loss spectrum (`algorithm.md`, section 16): the
elastic peak's gain side, mirrored, removes its tail; a line through the onset meets
the level of the gap (linear extrapolation), and a threshold fit with the measured
elastic peak as the resolution is given alongside. The plot switches to the
energy-loss axis, increasing to the right, and shows the onset after the subtraction
with the level, the onset line, the gap and the threshold fit; other views return
to the binding-energy axis. The log gives both gaps, the exponent of the onset, the
elastic FWHM, the beam energy and the notes (a curved onset, a gap near the
resolution limit). **Save REELS figure…** writes the loss spectrum on a log scale
with the mirrored elastic peak next to the onset panel; `xps-autofit reels` and
`report: reels` recipe regions do the same from the command line and in batch runs.

![Band gap of a synthetic Cu2O-like REELS spectrum](images/gui_reels.png)

## Band offset (Kraut)

**Analysis > Band offset (Kraut)…** computes the valence-band offset of a
heterojunction A/B from the core level and VBM of a thick film of each and both core
levels at the interface (`algorithm.md`, section 15). Each box lists the fitted
component centres (core levels), the VBMs found in the session (VBM and UPS
actions) or the REELS band gaps (linear onset and threshold fit) and also takes a
typed value such as `932.40+-0.02`; with both band gaps the conduction-band offset
and the alignment type (straddling, staggered, broken gap) follow. The result goes to the log; **Save band diagram…** writes the band
edges of both materials on one energy scale with the offsets marked.
`xps-autofit band-offset` takes the same values, or project files of fits and the
JSON of `vbm --json` / `ups --json` (VBMs) and `reels --json` (band gaps).

## Composition series

**Analysis > Composition series…** (Ctrl+Shift+T) collects the composition of every
loaded file - its fitted regions as in the Composition tab, or the survey estimate
of an identified survey - into one table in natural name order (`cycle2` before
`cycle10`) and plots the atomic percent of each element against the sample, with
error bars when bootstraps exist: a depth profile or an ageing series at a glance.
*Export CSV…* writes the table, *Export for Origin…* the same with Origin's label
rows (opened in Origin when it is installed).

![Composition series of four ageing samples](images/gui_series.png)

## Comparison view

Select two or more spectra in SAMPLES (Ctrl- or Shift-click) and the plot shows
their raw data together, each in its own colour with the titles in the legend.
*View > Compare* switches between raw intensities, normalisation to the maximum
or to the area, and a stacked (offset) waterfall for sample series and depth
profiles; **Save plot image…** exports the view. Selecting a single spectrum
returns to its fit.

![Comparison view of two S 2p spectra, normalised and stacked](images/gui_compare.png)

## Themes and plot style

*View > Theme* switches between the dark instrument theme and a light theme; both
use the same layout and the figures' validated palette. *View > Plot style*
chooses how the live plot draws itself, independently of the theme:

- **Origin-style** (default): a publication look in the manner of OriginLab
  graphs. White canvas, black frame on all four sides with inward ticks, Arial tick
  and axis labels, no grid, open black data symbols, a red envelope, a grey dashed
  background, filled components and a boxed legend. **Save plot image…** exports
  exactly this view.
- **Instrument**: the canvas follows the theme (dark or light), with a grid and
  axes on the left and bottom only.

Both choices are remembered between sessions. Switching redraws the current fit
with its draggable centre lines, element marks and title.

*View > Plot options…* (Ctrl+Shift+P) edits what the style does not decide: a title
that replaces the automatic one, the axis labels, tick and axis-label sizes, the
data-symbol size, the envelope width, the component fill opacity, whether the
legend, the fills and the centre-line labels are shown, and fixed x / y ranges.
The settings persist and *Restore defaults* clears them.

![Light theme with the Origin-style plot](images/gui_light_theme.png)

![Dark theme with the instrument plot style](images/gui_plot_instrument.png)

## Robustness and quality

The *Robustness* group of the settings panel selects the loss function
(`linear` or a robust loss with its scale) and the spike mask; both are explained
in `algorithm.md`, section 10. The *Scatter window* of the BACKGROUND group
(enabled for active and auto modes) bounds the scattering factor of an active
background around its endpoint estimate (`algorithm.md`, section 1; 0 = free).
The Models tab carries a **Grade** column (A-E) and the Diagnostics tab a QUALITY
line with every deduction, and a PARAMETERS line with the largest cross-component
correlation, the number of masked points and the loss in use.

## Fixing parameters

The Components table has two check-box columns, **Fix C** and **Fix W**. Ticking
*Fix C* holds the centre of that component where it is (drag the line to put it
somewhere else: the refit keeps it exactly there); *Fix W* holds its widths
(FWHM G and L, or the GL width). Every change refits the other parameters, counts
as a manual edit (undo works) and is written into the project and session files
(`vary_center`, `vary_width` of the component spec), so a batch run from such a
project reproduces the locked fit.

Right-click a component for **Link centre to / Link area to / Link widths to**:
the centre then follows the chosen component at the current offset, the area at
the current ratio, the widths (FWHM G and L, mixing, asymmetry) exactly. Linked
cells are shown in italics, are not editable, and carry the link in their tooltip
(`= C-C/C-H + 1.600 eV`); the same menu removes one link or all of them.
**Edit link values…** types the offset or ratio instead (a literature value, say)
and a tolerance within which the fit may choose it (0 keeps it fixed); an impossible
value (a ratio that could reach zero) is refused like in a recipe. A link that
would close a cycle is refused. Renaming the target keeps the link, removing
it drops the links to it. Links are written like the locks (project and session
files, the `links` column of the component table); *save settings as recipe* with
the fitted components writes them into the candidates, and a recipe can give them a
tolerance (`recipes.md`, "Links between components").

![C 1s with the C-S/C-N and C-O widths linked to C-C/C-H (italic cells)](images/gui_links.png)

## Saving the settings as a recipe

*File > Save settings as recipe…* writes the panel's region for the current
spectrum (range, background, shape, constraints, doublet, component counts) as a
YAML recipe, together with the other regions of the recipe in use, so the file is
complete for the sample. When the spectrum is fitted you can add the fitted
components as candidate states (centre windows of ±0.5 eV) and fix the component
count, which turns an interactively refined fit into a reproducible recipe for
`batch`. The file is selected in the Recipe box at once.

## Session files

**File > Save session…** (Ctrl+S) writes a `.xpsession` file with the open spectrum
files, each spectrum's title and charge shift, the recipe in use and, for every
fitted spectrum, the same content as its project file (data, settings, start
values, parameters). **File > Open session…** (Ctrl+Shift+O) reads the files
again, re-applies titles and shifts, selects the recipe and rebuilds each fit by
re-running it from its stored start, so the parameters come back exactly; the
candidate-model table and bootstrap replicates are not stored (AUTO FIT and
UNCERTAINTY recreate them). Missing files and spectra are reported in the log and
the rest is restored.

## Updates

At most once a day, when *Help > Check for updates at startup* is on, the
application asks the GitHub Releases API for the latest version (one anonymous
request; nothing but the version string is sent). A newer release appears as a
clickable link in the status bar that opens the installer for the running
operating system, or the release page. *Help > Check for updates…* runs the check
on demand with *Download*, *Skip this version* and *Later*. Managed installations
can disable the check with the environment variable
`XPS_AUTOFIT_NO_UPDATE_CHECK=1`; the engine, the command line and batch runs never
check unless `xps-autofit update-check` is called.

## Notes

- Fits run on a worker thread; the window stays responsive and the lamp blinks
  while FITTING. One job runs at a time.
- The GUI never computes anything itself: every number comes from the same
  functions the CLI uses (`select_model`, `fit_peaks`, `bootstrap`,
  `write_region_outputs`, `run_batch`), so results are identical.
- Settings such as the last folder and the recent-files list are stored with
  `QSettings` ("xps-autofit", "studio").
- Fits run one at a time; FIT ALL and the refits after ALIGN wait in a queue
  behind the running job.
- Headless testing: set `QT_QPA_PLATFORM=offscreen` and construct
  `MainWindow(synchronous_jobs=True)`; see `tests/test_gui.py`,
  `tests/test_gui_features.py`, `tests/test_gui_v04.py`, `tests/test_rename.py`
  and `tests/test_gui_v05.py`. The screenshots on this page are produced the same
  way by `examples/make_screenshots.py`.
