# R1 figure revision and validation status

Addresses E5 and R2-11. Updated on 18 December 2026 after approval of the pooled bands,
matched time scale and S4 rerun.

## Execution evidence

`R1_receiver_reduction.jl` is a standalone pipeline from the raw logger files to the R1 data,
tables and plotting inputs. `R1_make_figures.jl` reads `R1_outputs/` and writes Figures 3–7 and S1 to
`figures/` with an `R1_` filename prefix. Figures 1 and 2 use the supplied artwork in `figures/`.
The original unprefixed figure files are the submitted baseline. The R1 archive
contains the revised Monte Carlo results from 4,000 draws per controller-correlation case. The
rerun cached the wall profile within the Heun inversion. The cached and direct evaluations gave
identical roots in 90 checks, and the rerun reproduced the nominal figure inputs and S4 results.

On this PC, Julia 1.12.6 reproduced the `IntervalSets` loading error with the original project.
The run used the existing metadata-restored project and the local matplotlib installation:

```powershell
$env:JULIA_PYTHONCALL_EXE = (Resolve-Path '.venv/Scripts/python.exe').Path
$env:JULIA_CONDAPKG_BACKEND = 'Null'
$env:MPLBACKEND = 'Agg'
julia --project=R1_validation_environment --compiled-modules=existing R1_receiver_reduction.jl
julia --project=R1_validation_environment --compiled-modules=existing R1_make_figures.jl
```

The MFC uncertainty calculation uses per-controller air-equivalent spans of 4.33769, 5.58242,
4.95265 and 3.44760 sL/min in H2, CH4, CO2, He logger order. These are the means of the four
calibration-corrected readings during the final 120 s of E72, with all four uncorrected set points
at 5 throughout the run. `--mfc-air-fs` accepts four comma-separated values to override these
defaults. The nominal flow comes from the sum of the four logged signals.

## Submitted figure numbers and filenames

| Submitted manuscript | Filename in `figures/` | Content |
| --- | --- | --- |
| Figure 1 | fig1_apparatus.png | Apparatus montage |
| Figure 2 | Fig2_PID.png | Piping and instrumentation diagram |
| Figure 3 | R1_fig3_steady_field.png | Steady temperatures |
| Figure 4 | R1_fig5_inversion_ltne.png | Inversion and wall/interior deficits |
| Figure 5 | R1_fig4_assembly_limitation.png | Apparent Nu and inferred transfer units |
| Figure 6 | R1_fig6_transient_identification.png | Cooling identification and similarity |
| Figure 7 | R1_fig7_under_instrumentation.png | Reference-temperature and capacitance sensitivity |
| Figure S1 | R1_figS1_pressure_drop.png | Installed and modeled pressure drops |

Use submitted numbers in responses and captions, rather than deriving them from filenames.

## Changes already present in the R1 script

- Figure 3 uses kelvin and retains the full probe legend.
- Nominal Reynolds-number labels and generic transfer-unit ordinate corrected.
- Figure 4 places one horizontal irradiance key above the three panels.
- Figure 5 identifies the square-duct reference, fit line styles and marker fill.
- Figure 6 uses colour and line style to distinguish cooling flows and shows the marker and
  wall/outlet keys in panels (b) and (c).
- All six reference-temperature cases and the laminar duct are identified in Figure 7a.
- Five capacitance estimates included in Figure 7b, with matched cooling primary at 275.45
  J K^-1 and pooled cooling at 298.30 J K^-1. The panel labels each estimator and identifies
  the bare-monolith band.
- Figure 6c uses matched-cooling constants and run-specific heating effectiveness. Its
  half-time means and coefficients of variation reproduce the archived similarity statistics.
- Figure S1 identifies the measured DP1 and monolith model line styles. Its caption identifies
  the ±0.2 mbar band as specified transducer accuracy.

The six revised plots are exported at 2,126 pixels wide and 300 dpi (180 mm). Axis labels,
tick labels and legends use 11 pt, with 9 pt estimator labels in Figure 7b. Panel letters and
other annotations use at least 9 pt.

## Pooled regression bands in Figure 5

The R1 figure script computes pointwise 95% confidence intervals from the two pooled log-linear
fits using GLM and plots them over the measured Reynolds-number range. The independent check
provides a comparison for the covariance and fitted bands:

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
baseline regressions and supplies complete covariance and curve tables.

## Measurement uncertainty and caption rules

The legacy uncertainty.csv contains aggregate Monte Carlo results, not per-run error bars.
Its exponent MC SD is approximately 23 times smaller than regression SE for pooled Nu and
13 times smaller for N_prof. Neither ratio proves individual bars are smaller than markers.
Remove that assertion and the unverified grouped-band narrower-than-line assertion.

The author's selected fitted-band approach can answer R2-11 provided the caption explains
the band precisely. Corrected uncertainty scenarios must be reported separately; they do not
silently change the baseline regression-band interpretation.

R1_figure_captions.md describes the selected covariance-aware bands and the other panel changes.

## Layout and acceptance

Retain open axes, unboxed legends and explicit visible edges on open markers. Check grey text
and marker/line distinctions at the intended one- or two-column publication width. Update
Figure 7a to six reference-temperature definitions rather than five probes. Figure 7b stems
are point-estimate stems, not uncertainty bars; its heating-window range is estimator sensitivity.

Inspect the final placement in the manuscript at the intended publication width. Figures 1 and 2
are supplied artwork outside the Julia plotting pipeline.
