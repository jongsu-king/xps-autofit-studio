# How the automatic fit works

This page describes what `select_model` does, in the order it does it, so a result
can be audited from the project file.

## 1. Region and background

The spectrum is cropped to the recipe range. The background of
`BackgroundSpec.type` is computed on the raw data from the averaged endpoint
intensities (`endpoint_points`, default 3):

- **linear** - straight line between the endpoints.
- **shirley** - iterative; `B(E) = I_lo + (I_hi - I_lo) * Q(E) / Q_total`, where
  `Q(E)` integrates the background-subtracted signal from the low-BE end. The loop
  stops when the largest change falls below `tolerance * |I_hi - I_lo|`.
- **tougaard** - inelastic loss cross-section convolved with the signal above the
  low-BE endpoint; `B` is scaled so the background meets the high-BE endpoint
  unless given. Two cross-sections are built in (`tougaard_cross_section`):
  - `universal` (default): `F(T) = B T / (C + T^2)^2`, `C = 1643 eV^2`, for metals
    and most inorganic solids; the loss peaks near 23 eV and is about 49 eV wide.
  - `polymer`: the three-parameter form `F(T) = B T / ((C - T^2)^2 + D T^2)` with
    `C = 551 eV^2`, `D = 436 eV^2` (Tougaard, *Surf. Interface Anal.* 25 (1997)
    137), whose loss peaks near 21 eV and is only about 19 eV wide, as in
    polymers and other materials with a narrow plasmon-like loss. Any `C` and `D`
    can be given instead (`tougaard_C`, `tougaard_D`; without `D` the universal
    form is used).

  The choice is physical and is not made by the criterion. On synthetic S 2p with a
  polymer-type loss background (static, free linear refinement, two doublets) the
  polymer cross-section gave the doublet areas back within 0.0-0.5 % and the
  universal one within 3.8-4.5 %; on C 1s the errors were 8.5-13.2 % against
  13.3-17.3 %. Reduced chi-square was the same within noise in both cases, because
  the free linear term absorbs most of the difference in shape over a short
  window: the data alone do not tell the two apart, the material does.

Endpoint-based backgrounds inherit two errors: Poisson noise in the endpoint
average and the Lorentzian tails of the peaks themselves. Two remedies exist:

- `refine_background: true` (the default for automatic fits) carries a free offset
  and slope on top of the fixed background. On synthetic data this is the
  difference between reduced chi-square near 1 and values of 2-6 with distorted
  components; the refined term is written to the fit table and the project file as
  `bg_adjust`.
- `background: {type: shirley, mode: active}` (also `tougaard`) makes the
  background part of the model: `B(E) = offset + k * S[envelope](E)`, where `S` is
  the Shirley running integral (or the Tougaard loss integral) of the *fitted peak
  envelope*, and `offset` and the scattering factor `k` are free parameters
  (`bg_offset`, `bg_scatter`). The endpoints only provide the starting values, so
  neither their noise nor the peak tails bias the result, and background and peaks
  are self-consistent by construction. With `refine_background` a free slope is
  added. `mode: auto` fits both forms and chooses with the criterion. The fitted
  background is stored in the project as `background.values` with
  `info.mode = active`, `info.offset` and `info.scatter`.

  The active form is not better in every case. On synthetic data (three seeds
  each) it reproduces the S 2p and Cu 2p3/2 truths as well as or slightly better
  than the static form, but on the four-component C 1s region (lines 0.8-0.9 eV
  apart) the free scattering factor can trade area with the overlapping
  components: in one of three seeds `k` drifted to 1.55 times the endpoint
  estimate and the largest area error reached 36 % (static: 11 %). A static
  background computed from the data "sees" the small peaks; the active one has to
  infer them. The static form therefore stays the default; use `active` for noisy
  or tail-laden endpoints, or `auto` and let the criterion decide.

  **Scatter window** (`scatter_window`, default 0.3). Since 0.5.0 the active `k`
  is bounded to `[k0 / (1 + w), k0 (1 + w)]` around the endpoint estimate `k0`
  (the factor that makes the Shirley/Tougaard background meet the high-BE
  endpoint; `info.scatter_start`). On the well-behaved synthetic regions `k`
  never leaves ±15 % of `k0`, so the window changes nothing there; in the C 1s
  case above it cuts the largest error from 36 % to 23 % (`w = 0.3`), 19 %
  (`w = 0.2`) and 15 % (`w = 0.1`). A fit whose `k` ends at the edge of the
  window carries a warning: the endpoints may be unreliable, and
  `scatter_window: null` (GUI: 0 = free) restores the free factor. The
  differential-evolution search respects the same bounds.

## 2. Noise and detection

The baseline noise is the median absolute deviation (scaled by 1.4826) of the
difference between the net signal and its Savitzky-Golay smooth (window about
0.6 FWHM), divided by `sqrt(1 - c0)` with `c0` the central filter weight: a smoother
absorbs part of the noise, and without the correction the estimate is 10-30 % low
(the shorter the window, the more). Too few points for a window fall back to the
scaled median absolute first difference.

Candidate peaks come from two detectors:

- **maxima** of the smoothed signal with a prominence above 3 sigma; for doublet
  regions a maximum sitting one splitting above another with a plausible height
  ratio is folded into its major line;
- **shoulders**: dips of the Savitzky-Golay second derivative (window about one
  FWHM). On the flank of a single bell-shaped line the second derivative is
  monotonic beyond the inflection point, so a local dip there requires a second
  component. White noise of standard deviation `s` propagates through the
  derivative filter to `s * sqrt(sum c_k^2)`; a dip counts when its prominence
  exceeds 8 times that value for the *local* noise (baseline noise or the Poisson
  sigma of the raw counts at that energy, whichever is larger). Shoulders rank
  after maxima and start with 30 % of the smoothed signal as height; the fit
  decides the rest. The detector is deliberately conservative - its job is a
  better starting point, not the final verdict.

## 3. Starts for `n` components

For each `n` from `min_components` to `max_components`:

1. the `n` most prominent detected guesses, topped up from the largest positive
   residual of a quick model when fewer were detected;
2. the `n` candidate positions carrying the most smoothed signal (when the recipe
   lists at least `n` candidates);
3. the previous best (`n - 1`) model plus one component at the largest positive
   residual;
4. jittered copies of start 1 until `n_starts` starts exist (centres +/- 0.3 FWHM,
   widths x 0.8-1.25, areas x 0.7-1.3) drawn from a generator seeded by
   `sha256(data) | region name | n`.

Each start is fitted with Levenberg-Marquardt (`lmfit.minimize`, method `leastsq`)
and the lowest chi-square survives, with one exception: when that fit fails the
physical checks (section 5) and another start passes them *with* a covariance (so
the significance checks really ran), the lowest chi-square of those is kept and the
notes say so. Two overlapping components can slide together into a slightly lower
minimum that breaks `min_separation` while the other starts of the same model end
at an admissible one; keeping only the lowest minimum then discarded the whole
component count. On synthetic P3HT C 1s (four components, 12 seeds) this took the
right count from 10/12 to 12/12 and the worst reduced chi-square from 6.2 to 1.2
(seed 6: the lowest start put C-C and C-S 0.56 eV apart, chi-square 219.3 vs 222.8
for the truth-like start); S 2p and Cu 2p3/2 did not change. A start that passes
only because no covariance could be computed does not count (Cu 2p3/2 seed 22: an
n = 5 fit without error bars would otherwise have looked admissible). With `optimizer: global` the first start of
every model is preceded by a differential-evolution search (SciPy, seeded from the
same data-derived seed; areas and the background terms are given data-driven
finite bounds) whose best point is then polished by Levenberg-Marquardt; the other
starts stay local, so the global result can only lower the best chi-square.

When `background.type`, `background.mode` or `shape` is `auto`, steps 1-4 run for
every combination of `shirley / tougaard / linear` (static and, for Shirley and
Tougaard, active) and `voigt / pseudo_voigt`. All candidates share one criterion
scale (same data, same weights), so background and shape are chosen like the
number of components: best variant per component count, then the parsimony rule
below. Variants within the margin of the winner are listed in the notes. Labels: a
component inside a candidate window takes that candidate's label and centre
bounds; others are generic and are relabelled after the fit if they ended inside an
unused window.

## 4. Line shapes

All shapes are area-normalised so the fitted amplitude is the area:

| Shape | Parameters | Use |
|-------|------------|-----|
| `gaussian`, `lorentzian` | `fwhm` | limiting cases |
| `voigt` | `fwhm_g`, `fwhm_l` | default; exact convolution (`scipy.special.voigt_profile`) |
| `pseudo_voigt` | `fwhm`, `eta` | `eta L + (1 - eta) G` (sum form; CasaXPS `SGL(p)`, `p = 100 eta`) |
| `gl_product` | `fwhm`, `eta` | `G^(1 - eta) L^eta` (product form; CasaXPS `GL(p)`), normalised with the closed-form integral `pi / sqrt(b) exp(a/b) erfc(sqrt(a/b))`; `fwhm` is the width parameter of that definition and the reported FWHM is the measured one (up to 6 % smaller in between the limits) |
| `doniach_sunjic` | `fwhm_g`, `fwhm_l`, `asym` | metals: Doniach-Sunjic line (asymmetry `alpha`, tail towards high binding energy) convolved numerically with a Gaussian |

The Doniach-Sunjic tail is not integrable, so its *area* is defined as the
integral within +/- 10 total widths of the centre (`peak_shapes.DS_AREA_WINDOW`);
for `asym = 0` the profile is the Voigt profile with that area convention (the
difference to the plain Voigt is the 1 % of the Lorentzian tail beyond the
window). `center` is the position parameter of the line; the apparent maximum
lies slightly above it. `asym` is bounded by `constraints.asym` (default
`[0, 0.5]`) and shared across the components of a region by default
(`share_asym: true`), like the Lorentzian width. A line resting at `asym = 0` is
the symmetric case and raises no warning. The asymmetric shape is not part of
`shape: auto`; set it explicitly for metallic regions.

Why not automatically: for any `alpha > 0` the Doniach-Sunjic tail falls off only
as `alpha / |E - E0|` towards high binding energy, so over a 10-eV window even
`alpha = 0.001` adds a slowly rising, background-like contribution. Tried as an
extra candidate of `shape: auto` (2026-11-12, synthetic Au 4f doublets), it won on
*symmetric* data in three of six seeds with `alpha = 0.001`, lowering chi-square by
about 10 (277 to 267) through the static Shirley background's small mismatch while
moving the area away from the truth (60 065 to 59 354 of 60 000); on metallic data
(`alpha = 0.10`) the selection still took two or three components. The tail and the
background trade against each other, so a statistical criterion alone cannot decide
the line shape here: choose `doniach_sunjic` from the physics (a metal) and check the
background.

## 5. Physical checks

| Code | Condition | Severity |
|------|-----------|----------|
| `non_positive_area` | area <= 0 | violation |
| `insignificant_area` | area / stderr < `significance_sigma` (3) | violation |
| `below_noise` | height < `significance_sigma` x local noise (baseline noise or Poisson sigma at the centre, whichever is larger) | violation |
| `center_at_edge` | centre within `edge_margin` (0.2 eV) of the region edge | violation |
| `too_close` | two majors closer than `min_separation` | violation |
| `unassigned` | centre outside every candidate window | warning, or violation with `require_assignment` |
| `width_at_lower_bound` / `width_at_upper_bound` | width within 1 % of its bound | warning |
| `structured_residual` | Durbin-Watson statistic of the residual below `residual_dw_warning` (1.0) with at least 30 points | warning |
| `degenerate_parameters` | correlation between parameters of different components above `correlation_warning` (0.98) | warning |
| `large_relative_error` | area standard error above `relative_error_warning` (50 %) of the area | warning |

Standard errors are taken from the covariance matrix (rescaled by reduced
chi-square only for unweighted fits). A parameter resting on a bound gets a
vanishing error from lmfit's bound transform; such errors are reported as
unavailable and listed in the warnings.

### Residual diagnostics

Every fit reports, on the weighted residual, the Durbin-Watson statistic
`sum (r_i - r_{i-1})^2 / sum r_i^2` (2 for white noise, towards 0 for a residual
with structure), the Wald-Wolfowitz runs-test z-score of the residual signs
(strongly negative = long runs of one sign) and the lag-1 autocorrelation. They
appear in the statistics (`durbin_watson`, `runs_z`, `lag1_autocorr`), the
candidate table, the desktop Diagnostics tab and the summary tables. A missing
component or a wrong background shows up here even when chi-square looks
acceptable.

### Parameter correlations

From the covariance matrix every fit derives the correlation coefficients of the
free parameters. Pairs with |r| >= 0.9 are listed (`FitResult.correlations`, with a
flag saying whether both belong to the same component), and the largest |r|
between parameters of *different* components - or a component and the background -
is reported as `max_correlation` with the pair's names. Correlations inside one
component (its own area and width) are expected and not counted. A value above
`correlation_warning` (0.98) raises `degenerate_parameters`: the two components
are not determined independently by these data, however small their individual
standard errors look, and the split between them should not be reported without
a constraint (a fixed splitting, a shared width, a candidate window) or more data.

### Quality grade

Every candidate model receives a grade A-E (`xps_autofit.core.quality.grade_fit`)
so that a batch of fifty results can be triaged. It starts at 100 points and loses:

| Category | Rule | Max loss |
|---|---|---|
| goodness of fit | weighted fits: 30 x \|log10(reduced chi-square)\| | 30 |
| residual structure | Durbin-Watson < 1.0: 25; < 1.5: 10 | 25 |
| physical checks | each violation 25 | 50 |
| warnings | each warning 5 (residual, degeneracy and error warnings counted elsewhere) | 20 |
| parameter errors | no covariance 15; each area uncertain by > 50 %: 10 | 25 |
| degeneracy | `max_correlation` > 0.98: 10; > 0.995: 20 | 20 |
| convergence | optimiser failure | 20 |

A >= 90 (report as is), B >= 75 (read the warnings), C >= 60 (check the flagged
components), D >= 40 (inspect residual and model table), E (do not report without
manual work). Every deduction is listed with its number, so the letter can always be
traced back. The grade is a summary for triage, not a statistical test, and it does
not enter the model choice.

## 6. Choice

Among the models that pass the checks, the simplest is the starting point and a
model with more components replaces it only when it lowers the criterion (AICc by
default, BIC optional) by at least `min_improvement` (2.0). Inside that margin the
residual decides: a model whose residual is white replaces one flagged
`structured_residual` when it also has the lower criterion, and a close model
whose residual is structured while the chosen one is white does not make the
result ambiguous. Otherwise, if another valid model lies within the margin the
status is `ambiguous`; if no model passes, the statistically best one is returned
as `needs_review`. Every candidate, with its statistics and its reasons for
rejection, is kept in the project file and the `_models.csv` table.

A chosen model in which an area has no standard error is returned as `withheld`
instead of `ok` or `ambiguous` (`needs_review` is kept). This happens when the
covariance matrix cannot be computed, usually because a width or a centre ended on
the limit of its allowed range; the first notes name the components and those
parameters. The model and its values are unchanged, but nothing says how far the
areas can move, and the 3-sigma area check of section 5 could not run. Fixing the
parameters at their limits and refitting usually gives standard errors, but on 50
pairs of repeated scans of one polymer they were two to six times smaller than the
scatter between scans, so the program does not do that.

Criteria for weighted fits: `AIC = chi2 + 2k`, `AICc = AIC + 2k(k+1)/(n-k-1)`,
`BIC = chi2 + k ln n`. For unweighted fits `chi2` is replaced by `n ln(RSS/n)`.

### Charge reference

`fit_file` first fits the region of the recipe's `charge_reference` and shifts every
spectrum of the file so that the reference component sits at its value. Names come
from the candidate windows, and a charged sample has moved out of them: a neighbour
can carry the name of the reference while the reference itself, usually the largest
line, has none. All lines of a region move together, so `automation/charge_reference.py`
compares their pattern with the recipe:

1. Every main component is tried as the reference: with it at the reference value, some
   of the area falls in the windows of the other candidates, matched one to one.
2. The component with the reference's name is used unless another one explains more area
   or no component has the name. Then the one that explains most is used and
   `charge_shift_status` is `needs_review`. Lines below 10 % of the area are not proposed.
3. A named reference below 10 % of the area is used but also gets `needs_review`: it may
   be a real trace of hydrocarbon or a shoulder of a larger line.

On 434 fits with a known shift of up to 2 eV (seven synthetic C 1s data sets and
measured scans of three polymers whose axis was moved) the reference was wrong by more
than 0.2 eV in 170 with the name alone and in 49 with this rule, 35 of those with
`needs_review`. Two cases remain:

- A large line that the recipe does not list, a carbide for example, looks the same as
  a charged sample and is taken for the reference (12 of 12 synthetic fits, all
  `needs_review`). With the line among the recipe's candidates all 12 were right.
- A reference that is a trace itself (6 % of the area) is not found on a charged sample,
  and at -1.5 and -2 eV the status was `ok` although the shift was 1.6 eV off. Use
  another reference for such samples.

## 7. Doublets

A doublet is a single component. The minor line has `center = major + splitting`,
`area = major x ratio` and the major's widths (expressions in lmfit), with optional
tolerances on splitting and ratio. Reported fractions are given both per line
(`fraction_pct`) and per chemical component (`component_fraction_pct`, major plus
minor).

## 8. Uncertainties

Covariance errors assume the model is right and the noise is as weighted.
`--bootstrap N` (recipe runs), the EXPORT dialog or the UNCERTAINTY button refit
`N` replicates of the data drawn from the fitted model (Poisson counts when the
data are counts, otherwise resampled residuals), starting from the fitted values
with the local optimiser. The project file receives, per component, the standard
deviation and the 2.5 / 50 / 97.5 percentiles of area, centre, FWHM, line fraction
and component fraction. In a recipe run the replicate areas of every region are
paired index by index and propagated to the atomic percentages
(`atomic_percent_std`, `atomic_percent_p2_5`, `atomic_percent_p97_5` in
`summary_quantification.csv`), so the composition carries an uncertainty that
includes the peak-fitting trade-offs, not only counting statistics.

## 9. Reproducibility

The project JSON stores the fitted data, settings (including the background mode,
the line shape, the loss and the spike mask), the start that won, all parameters
with bounds and expressions, the statistics, every candidate, and the versions of
Python, NumPy, SciPy, lmfit and this package. `xps-autofit verify` reloads it,
re-runs the fit from the stored start and compares parameters and envelope to 1e-6
relative.

## 10. Outliers: robust loss and spike mask

Least squares gives every point the same say, so a cosmic-ray hit, a detector
glitch or a tail the model cannot describe pulls the components towards it. Two
remedies are available per region; both are off by default and recorded in the
project file.

**Robust loss** (`loss: soft_l1 | huber | cauchy | arctan`, `--loss`, GUI
*Robustness*). The fit runs through `scipy.optimize.least_squares` with the chosen
loss ρ applied to the weighted residual `r/σ`: the cost is `Σ ρ((r/σ)²; s)` with the
scale `s = loss_scale` (default 3). Residuals below `s` behave as in least squares,
larger ones grow linearly (`soft_l1`, `huber`), logarithmically (`cauchy`) or are
bounded (`arctan`), so a point ten sigma off contributes little more than one three
sigma off. For unweighted fits the scale is `loss_scale` times the robust standard
deviation (1.4826 x MAD) of the starting residual. Standard errors are the
linearised estimate from the Jacobian at the solution; the result carries a
warning saying so, and a bootstrap is the honest check. On a synthetic oxidised S
2p region with four injected spikes the robust fit keeps both doublets within 3 %
of the truth while ordinary least squares adds a spurious third component to
absorb the spikes.

**Spike mask** (`spike_sigma`, `--mask-spikes SIGMA`, GUI *Mask spikes*). A point
is a spike when it lies more than `SIGMA` local standard deviations (counting
statistics when available) *above both of its neighbours* - or below both, for a
dropout; two adjacent points are a spike when both exceed the points on either side
of the pair. A smooth flank or a peak several points wide never satisfies this,
which is why the mask is refused (with a warning) when the step exceeds 0.25 eV:
at a coarse step a genuine narrow line could be two points wide. Masked points are
excluded from the fit, replaced by the running median for the background and the
peak detection, listed in the warnings with their energies, and left out of every
statistic (`n_masked`, `ndata`). More than 2 % masked points is not a few spikes
but a different problem, and the mask is skipped with a warning. Edge points cannot
be tested and are never masked.

## 11. Survey element identification

`xps-autofit identify` and the IDENTIFY button answer the first question about a
new sample - *what is in it?* - from a survey scan, before any region is fitted.

1. **Peaks.** The survey is put on a uniform grid, smoothed with a Savitzky-Golay
   window of about 1 eV, and maxima are located with a prominence floor of 5 x the
   noise (window-limited to 30 eV so a step background does not swallow small
   lines). Each maximum must also rise 5 x its own Poisson noise above the local
   baseline.
2. **Table.** `xps_autofit.database.survey_lines` lists, for 62 elements, the
   principal photoelectron lines (typical binding energy, Scofield-like relative
   intensity with C 1s = 1) and the common Auger lines by kinetic energy, which are
   placed with the spectrum's photon energy. Positions are typical values; chemical
   states and charging move them by about 1 eV, so matching uses a tolerance
   (default 1.5 eV, `--tolerance`) and an optional `--charge-shift`.
3. **Score.** For each element the lines inside the measured range are matched to
   the nearest peak within the tolerance. The element is a candidate only when its
   **strongest line in range** is found; its confidence is the matched share of the
   expected intensity, reduced when only secondary lines can be seen because the
   main line lies outside the range (`sqrt(strongest in range / strongest
   overall)`), and reduced when a secondary line is far stronger than the main line
   allows (that peak is something else).
4. **Shared peaks.** Candidates are walked from the most to the least confident. One
   whose main line sits on a peak already explained by a stronger candidate is
   *ambiguous* (half confidence, the alternative named: Bi 4f / S 2p, Au 4d / Pd
   3d, Ru 3d / C 1s); if every one of its peaks is already explained it is most
   likely a coincidence (quarter confidence) and usually falls below the threshold
   (default 0.3, `--min-confidence`).
5. **Report.** Candidates with their matched and missing lines, offsets and
   heights; peaks that no element explains, with the nearest table lines as hints;
   the parameters used. The app marks the matched lines on the spectrum.

On synthetic surveys of seven compositions (Cu/O/C/N, Si/O/C/F/Na, Ti/O/C/Au,
Pb/I/C/N/O, Bi/S/C/O, Mg/O/C, Fe/Ni/Cr/O/C) every element present is found and no
absent element is reported; the Bi/S overlap is reported as ambiguous. Real surveys
add satellites, plasmons and charging, so the result is a shortlist to confirm with
high-resolution regions, never an assignment.

### Composition from the survey

`identify --quantify` (and IDENTIFY in the application) estimates the composition
from the survey itself (`automation/survey_quant.py`). For every element above
the confidence threshold (0.5) one line is used: the strongest matched
photoelectron line whose integration window holds no line of another identified
element (the strongest line otherwise, with the overlap reported). The window is
2.5 peak widths on each side of the measured peak, at least 3 eV, so it follows a
charged sample; lines of the same element inside it (Au 4f5/2 next to 4f7/2) are
integrated together and their relative intensities summed. A Shirley background
between the window ends is subtracted, the area divided by the summed relative
intensity (Scofield-like, C 1s = 1) and, when exponents are given, by
`KE^(a + b)` as in section 12, and the results normalised to 100 %. With counts the
area carries its Poisson error, propagated to first order into the shares.

On four synthetic surveys (Cu/O/C/N, Au/C/O, Si/O/C, Ti/O/C/N) the shares come back
within 6 % relative (most within 2 %). That checks the window, background and
arithmetic: the synthetic spectra are built from the same relative intensities. On
real surveys expect 10-20 % relative - the instrument's sensitivity factors,
satellites, inelastic tails and the survey's coarse step all differ - and fit
high-resolution regions for the numbers to report.

### Composition series

`automation/series.py` collects the composition of several samples (depth-profile
cycles, ageing times, a batch) into one table: one row per sample in natural order
of the names (`cycle2` before `cycle10`), one atomic-percent column per element
(regions of the same element summed) with its standard deviation when bootstrap
replicates exist, and the samples without a composition kept as empty rows.
`WITHHELD` compositions (section 12) keep their values; the `status` column and the
axis label in the plot name them.
`batch` writes it as `summary_series.csv` with `composition_series.png` (and an
Origin file with `--formats origin`) whenever two or more files have a composition.

## 12. Quantification

**Sensitivity factors** come, in this order, from an instrument RSF library when
one is in use and has the region's line (`--rsf-library`, the recipe's
`rsf_library`, or *Analysis > RSF library…* in the app), then from the region's
`rsf` in the recipe, then - in the app only - from the built-in Scofield table.
The source of every factor is written next to its atomic percentage
(`rsf_source`: `library <name>`, `recipe`, `Scofield`). Instrument libraries
(Avantage, CasaXPS, Kratos) already include the transmission and escape-depth
dependence of that instrument, so the energy-dependent correction below stays off
with them. Library lines are matched exactly: `Cu 2p3/2` (a component line) and
`Cu 2p` (a doublet total) are different factors.

The relative composition of a sample uses one area per region - the doublet total
or the major line, as the recipe's `rsf_applies_to` says - and

```
n_i = (A_i / D_i) / sum_j (A_j / D_j),      D_i = RSF_i * KE_i^(a + b)
```

`RSF_i` is the recipe's relative sensitivity factor or, when the recipe gives
none, the Scofield cross-section of the built-in table (the source is reported).
A missing factor makes the sample `NOT_CALCULABLE` with the missing lines listed;
no value is guessed. If an area includes a component without a standard error
(section 6), the percentages are calculated but the status is `WITHHELD` instead of
`OK` and the note names the region: every share depends on every area. Bootstrap
intervals do not change that status, because how well they cover the scatter of such
fits has not been tested. `KE_i = hv - BE_i` is the kinetic energy of the region's
largest line and the exponents `a` (escape depth, `lambda ~ KE^a`, 0.6-0.75) and
`b` (analyser transmission, `T ~ KE^b`) come from the recipe's `quantification`
block; both default to 0, i.e. no correction, which is right for instrument RSF
libraries that already contain those dependences. Whatever the choice, the note
of the result states it. Bootstrap replicates of the region areas are divided by
the same `D_i` before the atomic percentages and their intervals are formed
(section 8), so the uncertainties follow the convention. The app's Composition
tab and the batch `summary_quantification.csv` run this same code.

## 13. Valence-band maximum

`xps-autofit vbm` and *Analysis > Valence-band edge (VBM)* read the valence-band
maximum the usual way: a straight line through the leading edge meets a straight
line through the baseline below it (`automation/valence_band.py`).

On a binding-energy axis increasing into the band, the spectrum is resampled to a
uniform grid and Savitzky-Golay smoothed over 0.3 eV for locating things only. The
baseline level is the median of the lowest-energy twentieth of the points, which
must be flat (a rise of more than a tenth of the full rise there means the range
starts on the edge, which is refused). The first band maximum is the lowest-energy
maximum whose prominence is at least a fifth of the full rise. The **edge** is
where the smoothed spectrum, scanning down from that maximum, lies between
`edge_window` fractions (default 0.2-0.6) of the rise from the baseline to the
maximum; the **baseline** runs from the lowest energy up to the foot of the edge
(5 % of the rise) less one smoothing width. Both lines are fitted to the raw
points, with Poisson weights for counts (the scale of the covariance is never put
below counting statistics), and the VBM error follows from the two covariances.
`window_spread` is half the range of VBMs from edge windows shifted by +/- 0.1 at
either end - a measure of how straight the edge is; a spread above three standard
errors is noted. With fewer than five baseline points the baseline is flat at the
baseline level (noted). Explicit `--edge` / `--baseline` energy ranges replace the
automatic windows.

On synthetic valence bands (a density of states rising linearly from the VBM over
2 eV, Gaussian resolution, Poisson noise; `synthesize_valence_band`), the VBM comes
back within 0.03 eV for 0.3-0.5 eV resolution (VBM 0.8, 1.5 and 2.6 eV, three seeds
each, standard errors 0.015-0.02 eV). At 0.9 eV resolution the rounded foot reaches
into the default window and the extrapolation lands 0.03-0.08 eV low; raise the
lower fraction (`--edge-window 0.3 0.7`) or give the edge explicitly for such data.
Linear extrapolation itself is a convention: it ignores the tail of states above
the edge and the instrument broadening, so compare VBMs read the same way.

In a recipe, a report-only region (`fit: false`) with `report: vbm` gives the
energy range and `vbm_edge_window`; `fit` / `batch` then write the VBM of every
matching spectrum into `summary_regions.csv` (`vbm_eV`, `vbm_err`,
`vbm_window_spread_eV`, `vbm_band_maximum_eV`, `vbm_edge_eV`), a figure
`<file>__<region>_vbm.png` (svg / pdf as requested), and a failed region with the
reason when there is no edge. When the recipe has a charge reference (applied
unless `--no-charge-correction`), the valence band is shifted like every other
region of the file before the edge is read. The app's VBM action
uses such a region of the recipe in use when one covers the spectrum.

The line fitting, the windows and the window spread live in `automation/edges.py`
(`fit_rising_edge`); the secondary-electron cutoff below reads the same kind of
edge with the energy axis reversed.

## 14. UPS: work function and ionization energy

`xps-autofit ups`, *Analysis > UPS: work function and ionization energy* and
`report: ups` recipe regions read a UPS spectrum on a binding-energy axis
referenced to the Fermi level (`automation/ups.py`):

* **work function** `Phi = h nu - E_cut`, with `E_cut` the secondary-electron
  cutoff;
* **ionization energy** `IE = h nu - (E_cut - E_VBM) = Phi + E_VBM`, with `E_VBM`
  the valence-band maximum (HOMO onset of an organic film) of the same spectrum.

The cutoff is read like the VBM, mirrored: a line through the steep falling edge
meets a line through the flat baseline beyond the cutoff. The search range runs
from 1 eV below the largest smoothed intensity of the upper half of the spectrum
(the secondary-electron maximum) to its end; the baseline level is the median of
the last 0.5 eV, which must be flat ("the spectrum ends on the edge" otherwise);
smoothing is 0.1 eV. The edge window 0.2-0.6 is a fraction of the fall from the
secondary-electron maximum. A steep cutoff sampled coarsely can leave fewer than
four points in that window; the window is then widened to 0.1-0.9 (noted), and a
cutoff with fewer than three points even then is refused. The inflection point
(steepest descent of the smoothed edge, refined between grid points by a parabola)
is reported alongside. The valence edge is read by `find_vb_edge` between the start
of the spectrum and 40 % of the way to the cutoff (or `--valence-range`); a valence
edge within 0.2 eV of the Fermi level is noted as metallic.

The photon energy is the one given, else the file's (VAMAS source energy), else He
I 21.218 eV (noted); a work function outside 1.5-8 eV is noted. A biased sample's
axis must be referenced to the Fermi edge of a metal measured under the same bias:
`--fermi-level` is where that edge appears on the spectrum as read (its binding
energy, or its kinetic energy for a kinetic-energy spectrum, `BE = E_F - KE`).

Synthetic UPS spectra (`synthesize_ups`: a valence band rising linearly over 1 eV
and secondary electrons with the Chung-Everhart distribution `E / (E + 1.2)^4` of
their kinetic energy above the vacuum level, Gaussian resolution `R`, Poisson
noise, 0.02 eV steps), work functions 3.8, 4.4 and 5.1 eV, three seeds each:

| R (eV) | work function - truth (eV) | inflection - true cutoff (eV) | VBM - truth (eV) |
|---|---|---|---|
| 0.05 | -0.013 to -0.017 | -0.04 | within 0.01 |
| 0.1 | -0.020 to -0.026 | -0.05 to -0.06 | within 0.02 |
| 0.2 | -0.052 to -0.056 | -0.06 to -0.10 | within 0.02 |
| 0.3 | -0.103 to -0.107 | -0.06 to -0.11 | within 0.01 |

Extrapolation therefore reads the work function about `R / 3` low, the standard
errors (0.002-0.007 eV) being far smaller than this bias; the true onset lies
between the extrapolated cutoff and the inflection. At 0.05 eV steps the widened
window reads another 0.015 eV lower. Compare work functions measured at the same
resolution and read the same way; the figure shows both lines so the reading can be
checked.

## 15. Band offsets (Kraut's method)

`xps-autofit band-offset` and *Analysis > Band offset (Kraut)* compute the
valence-band offset of a heterojunction A/B from the core level `C` and VBM `V`
(binding energies) of a thick film of each and both core levels at the interface
(`automation/band_offset.py`; Kraut et al., Phys. Rev. Lett. 44, 1620 (1980)):

    E_VBM(A) - E_VBM(B) = (C_A - V_A) - (C_B - V_B) - (C_A,int - C_B,int)

on an energy scale increasing towards the vacuum level (positive: the VBM of A is
higher). Band bending and charging move a film's core level and VBM together, so
the core-to-VBM distances are bulk constants and the interface core-level
difference carries the alignment. With both band gaps, `E_CBM(A) - E_CBM(B) =
Delta E_V + Eg_A - Eg_B` and the alignment type follows: straddling (type I) when
the offsets have opposite signs, staggered (type II) when they have the same sign,
broken gap (type III) when one valence-band maximum lies above the other's
conduction-band minimum. Standard errors are added in quadrature (a missing one
counts as zero and is listed); an interface core level more than 3 eV from the
thick film's is noted (a different line or charge reference).

Each value is a number (`932.40`, `932.40+-0.02`), a project file of a fit with an
optional component (`fit.json:Cu(I)`, the largest component otherwise) for core
levels, or the JSON of `vbm --json` / `ups --json` (`FILE[:SPECTRUM]`) for VBMs and
of `reels --json` for band gaps (§16); in the app the boxes list the fitted
component centres, the VBMs and the REELS band gaps found in the session. The check in `tests/test_band_alignment.py` reproduces the hand
calculation for Cu2O/ZnO-like numbers (VBM offset +2.20 eV, CBM offset +1.00 eV,
type II). Charge referencing must be the same for all four spectra: Kraut's method
uses differences only, so any common shift cancels, but a shift applied to one
spectrum and not another does not.

## 16. REELS: band gap from the loss onset

`xps-autofit reels`, *Analysis > REELS: band gap* and `report: reels` recipe
regions read the band gap from a reflection electron energy-loss spectrum
(`automation/reels.py`). An electron reflected from the surface loses at least the
band gap when it excites a transition across it, so between the elastic peak and
`Eg` the loss spectrum is empty, apart from the tail of the elastic peak itself.

1. **Elastic peak.** The largest intensity; its FWHM from the half-maximum crossings
   and its centre midway between them (the maximum of noisy counts is not precise
   enough for step 2). The energy loss is `E_el - E` on a kinetic-energy axis and
   `E - E_el` on a binding-energy axis (a reader's KE-to-BE conversion with an
   assumed photon energy does not matter) or an energy-loss axis.
2. **Elastic tail.** The gain side (`Delta < 0`) has no losses; mirrored onto the
   loss side and subtracted, it removes the tail of a symmetric elastic peak.
   Beyond the measured gain side the tail is continued as `c + a / Delta^2` fitted to
   the outer gain side. This needs the gain side to reach two FWHM; with less,
   `--background auto` keeps the spectrum as it is and notes that a small gap then
   reads high.
3. **Onset.** Followed back from the loss maximum while the smoothed residual (0.5 eV)
   stays five standard errors above zero. When this rise runs into the elastic peak
   (a tail the mirror did not remove, or no subtraction), the onset starts at the
   lowest point between them.
4. **Band gap** by linear extrapolation, the usual reading. A line through 1 eV of the
   edge (`--onset-width`) meets the level of the gap: the weighted mean residual from
   2.5 to 0.5 eV below the onset (or around the lowest point), or a line over
   `--baseline`. The line's window lies on the energy grid; from the onset it moves
   down to the lowest window that still starts 0.3 eV (`--onset-offset`) above the
   gap it gives. An earlier version iterated the window from the onset; two copies of
   one spectrum differing by 1e-13 eV then settled on windows 0.06 eV apart, which
   the walk on the grid avoids. `window_spread` is half the range of gaps from
   windows 0.1 eV shorter or longer at either end.
5. **Threshold fit** (cross-check, `--no-threshold` to skip). The baseline plus
   `A (Delta - Eg)_+^n` convolved with the measured elastic peak (its gain half
   mirrored, three FWHM each side) is fitted from 1 eV below to 2.5 eV above the
   linear gap, `n` free in 0.3-3. The resolution enters through the measured peak;
   `n` describes the onset (about 0.5 for a direct gap, 2 for an indirect or
   amorphous one). A fit whose exponent runs to a bound is dropped (noted); a fit more
   than 0.3 eV from the linear gap is noted as a curved onset.

Notes also flag an onset within 1.5 elastic FWHM (the tail decides the gap), an
asymmetric elastic peak (half widths differing by more than a fifth of the FWHM)
and an energy step coarser than a quarter of the FWHM. The output carries the
elastic FWHM, the beam energy when the axis gives it, and the loss maximum (usually
the plasmon).

**Validation.** Synthetic spectra (`synthesize_reels`, on a kinetic-energy axis):

* the single-scattering loss is `T(u) (0.25 + D(Delta) / D_max)`, where
  `u = Delta - Eg` and the onset is `T(u) = u^n / (u^n + 2.5^n)`;
* `D` is a Drude plasmon at 22 eV with a width of 7 eV;
* the loss is convolved with the elastic peak, a pseudo-Voigt with 20 % Lorentzian
  share;
* the loss maximum is 10 % of the elastic peak (1e5 counts), with Poisson noise and
  0.05 eV steps from -5 to 40 eV.

The benchmark covers gaps of 1.5, 2.2, 3.2, 4.5 and 5.5 eV with three seeds each.
The table gives the reading minus the true gap (eV):

| onset `n` | elastic FWHM (eV) | linear extrapolation | threshold fit |
|---|---|---|---|
| 0.5 | 0.5 | -0.48 to -0.36 | -0.06 to +0.03 |
| 0.5 | 0.8 | -0.50 to -0.40 | -0.04 to +0.05 |
| 0.5 | 1.2 | -0.71 to -0.21 | -0.11 to +0.03 |
| 1 | 0.5 | -0.21 to -0.12 | +0.01 to +0.13 |
| 1 | 0.8 | -0.25 to -0.19 | -0.04 to +0.19 |
| 1 | 1.2 | -0.79 to -0.10 | -0.27 to +0.40 |
| 1.5 | 0.5 | +0.05 to +0.17 | +0.00 to +0.23 |
| 1.5 | 0.8 | -0.13 to +0.17 | -0.06 to +0.41 |
| 1.5 | 1.2 | -0.36 to +0.39 | -0.25 to +0.86 |

The threshold fit was dropped in 7 of the 135 spectra.

The linear extrapolation reads low when the onset bends over (`n` < 1 and the
saturating `T`) and when the elastic peak is wide; the threshold fit follows the
true onset more closely except for convex onsets under a wide peak. Variations, as
the full range over all cells and, in brackets, for an elastic FWHM of 0.8 eV or
less:

* the onset rising over 5 eV instead of 2.5 eV: -0.71 to +0.62 (-0.47 to +0.35);
* 0.1 eV steps: -0.97 to +0.20 (-0.53 to +0.20);
* 2e4 counts: -1.11 to +0.24 (-0.57 to +0.24);
* a 2 % loss-side tail on the elastic peak: -1.27 to +0.67 (-0.89 to +0.67).

These are limits, not defaults:

* **Lorentzian elastic peak.** With 50 % Lorentzian share the long tails smear
  plasmon intensity under the gap, and the linear gap reads up to 2.1 eV low.
* **Short gain side.** With the gain side cut at 1.5 eV, so that nothing is
  subtracted, a 1.5 eV gap reads up to +4.2 eV high under a 1.2 eV elastic peak.
  Gaps of 4.5 eV and more stay within -0.44 to +0.37 eV.

Over all 945 spectra, 145 were off by more than 0.5 eV, and 142 of those carried a
note: curved onset, resolution limit, no subtraction or asymmetric peak.

Linear extrapolation is the reading most REELS gaps in the literature use, so
`band_gap` is that reading, and it is what `band-offset` takes from a `reels` JSON
file. Its bias depends on the shape of the onset, which is not known beforehand. Read
the two values together: when they differ, the onset is curved and the gap is
uncertain by about their difference. Compare gaps measured with the same elastic
width and read the same way. These are synthetic results only; no measured REELS
spectrum has been checked yet.

