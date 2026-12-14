# R1 figure revision and validation status

Addresses E5 and R2-11. Reviewed on 2 December 2026 after the independent statistics check.
The current R1_make_figures.jl was inspected but not modified in this draft revision.

## Execution evidence

A concurrent author-side update records successful execution of R1_make_figures.jl and inspection
of its intended layout changes. That successful run is preserved as the author-reported status.
The separate agent-side render attempt failed on a depot log-file permission error. These
different execution contexts must not be collapsed into a claim that the script cannot run.

The rendered exponent-only shading still requires a statistical interpretation correction.
Successful rendering establishes neither a confidence level nor adequate covariance treatment.
No agent in this revision overwrote the production figures.

## Submitted figure numbers and filenames

| Submitted manuscript | Script output filename | Content |
| --- | --- | --- |
| Figure 3 | fig3_steady_field.png | Steady temperatures |
| Figure 4 | fig5_inversion_ltne.png | Inversion and wall/interior deficits |
| Figure 5 | fig4_assembly_limitation.png | Apparent Nu and inferred transfer units |
| Figure 6 | fig6_transient_identification.png | Cooling identification and similarity |
| Figure 7 | fig7_under_instrumentation.png | Reference-temperature and capacitance sensitivity |

Use submitted numbers in responses and captions, rather than deriving them from filenames.

## Changes already present in the R1 script

- Figure 3 panel titles removed and temperature-unit formatting corrected.
- Nominal Reynolds-number labels and generic transfer-unit ordinate corrected.
- Missing annotation space corrected.
- All six reference-temperature cases included in Figure 7a.
- Five capacitance estimates included in Figure 7b, with matched cooling primary at 275.45
  J K^-1 and pooled cooling at 298.30 J K^-1; heating-window overlay moved to the correct bar.

Caption changes must follow the actual selected output set and submitted numbering.
Inspection at the intended publication width remains part of final figure acceptance.

## Required correction to uncertainty shading

The existing shade varies the fitted exponent by +/-1 regression SE with intercept fixed.
It is an exponent-sensitivity envelope, not a 95% confidence band. The selected approach of
shading fitted correlations is retained. The independent check supplies a covariance-aware
alternative without requiring pointwise measurement bars:

- R1_figure_statistics_outputs/R1_figure_statistics_covariance.csv
- R1_figure_statistics_outputs/R1_figure_statistics_bands.csv

For y = log(response), z the regression design row, coefficient estimate beta and covariance V:

    lower/upper = exp(z * beta +/- t_(0.975, df) * sqrt(z * V * z')).

This is a pointwise confidence interval for the fitted log response, back-transformed to the
original scale. It is not a prediction interval, simultaneous band, total measurement-uncertainty
interval or bias-corrected arithmetic-mean response. Pooled fits have residual df 13;
three-intercept/common-slope grouped fits have df 11.

At Re_nom approximately 49.83 the pooled baseline Nu fit is 0.08890 with interval
[0.08358, 0.09455], and N_prof is 1.2469 [1.2047, 1.2905]. The check reproduces the archived
baseline regressions and supplies complete covariance and curve tables. Draw bands over the
measured range, or label any extrapolation.

Remaining code action: replace the exponent-only fill_between inputs with the appropriate
covariance-aware tables, or retain the existing shade and explicitly label it as exponent
sensitivity. Do not describe that code action as already completed by this draft revision.

## Measurement uncertainty and caption rules

The legacy uncertainty.csv contains aggregate Monte Carlo results, not per-run error bars.
Its exponent MC SD is approximately 23 times smaller than regression SE for pooled Nu and
13 times smaller for N_prof. Neither ratio proves individual bars are smaller than markers.
Remove that assertion and the unverified grouped-band narrower-than-line assertion.

The author's selected fitted-band approach can answer R2-11 provided the caption explains
the band precisely. Corrected uncertainty scenarios must be reported separately; they do not
silently change the baseline regression-band interpretation.

R1_figure_captions.md gives alternatives for the current slope-only shade and the proposed
covariance-aware shade. Select only the caption matching the actual plotted construction.

## Layout and acceptance

Retain open axes, unboxed legends and explicit visible edges on open markers. Check grey text
and marker/line distinctions at the intended one- or two-column publication width. Update
Figure 7a to six reference-temperature definitions rather than five probes. Figure 7b stems
are point-estimate stems, not uncertainty bars; its heating-window range is estimator sensitivity.

After any statistical-band change, rerun to a separate figure directory and inspect the outputs
before promoting them. The original source scripts and author-rendered production set were not
modified by this draft revision.
