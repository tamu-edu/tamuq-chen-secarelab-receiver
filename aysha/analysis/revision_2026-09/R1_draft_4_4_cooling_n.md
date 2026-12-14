# R1 draft for cooling capacitance identification

Addresses R2-3 and supports R2-7 and R2-15. Revised on 2 December 2026.
The submitted Word documents and production results have not been edited.

## Replacement discussion in section 4.4

> The primary cooling identification uses three transients and has one residual degree of freedom. Its point estimate is C_eff = 275.5 J K^-1 with K_loss = 0.0796 W K^-1. A high coefficient of determination (R^2 = 0.986) does not by itself establish the statistical precision of these parameters. For an ordinary least-squares fit treating the three exchange conductances as fixed, the slope is 0.0036304 s^-1/(W K^-1), with standard error 0.0004286. The conventional two-sided 95% slope interval, using a Student t critical value of 12.706 for one degree of freedom, is -0.00181 to 0.00908 s^-1/(W K^-1). Because this interval crosses zero, its reciprocal does not give a finite ordinary 95% confidence interval for the capacitance. The finite Monte Carlo intervals reported for this estimate describe propagation under the specified measurement-error model; they are not a replacement for this limited-sample regression uncertainty.
>
> Cooling-window sensitivity was assessed by fitting the final 40%, 50% and 60% of each record while retaining the same 5 K excess-temperature cutoff and matched exchange conductances. The resulting capacitances are 288.1, 275.5 and 261.9 J K^-1, respectively. The 50% window reproduces the archived estimate. At that window, the six sensor slopes within each run have population coefficients of variation of 2.7-4.8%; their maximum-minus-minimum spreads are 7.6-15.1% of the mean. These probe comparisons support a dominant late decay mode but do not add independent cooling experiments.
>
> Matched and pooled cooling, deep-probe heating and joint fits give a selected-estimator range of 269-298 J K^-1. These estimates reuse data and assumptions; the joint fit contains the cooling observations and is therefore not independent validation. Their approximately 11% range is estimator sensitivity, rather than a statistical uncertainty interval. Heating-window choices give a wider range of 200-295 J K^-1, and the all-six-probe heating fit gives 122 J K^-1, illustrating additional window and sensor-selection dependence.
>
> The primary estimate also assumes that heating-derived effectiveness can be used during cooling, that gas heat capacity can be represented at a mean temperature, and that parasitic heat loss can be represented by a constant conductance over the fitted record. It is consequently an effective assembly parameter conditional on those approximations. The three cooling runs do not establish its flow dependence or partition the capacitance among holder, insulation and plenum hardware. Under the declared uniform outlet-probe shift of +/-25 K, the matched estimate changes from 271.3 to 280.1 J K^-1, or -1.50% to +1.68% relative to the zero-offset value; the full span is 3.18%.

## Integration notes

- Keep the capacitance point estimate separate from instrumental Monte Carlo uncertainty,
  conventional regression uncertainty and estimator/window sensitivity.
- Do not use the 11% estimator spread as the uncertainty throughout the paper.
- Remove claims of four independent determinations or statistically established six-to-sevenfold
  external thermal mass. The point estimate is consistent with substantial assembly participation,
  but attribution by subtraction inherits the identification assumptions.
- The conventional OLS calculation is itself conditional on fixed abscissae and independent,
  homoscedastic residuals. It illustrates the finite-sample limitation, not a complete errors-in-
  variables uncertainty treatment.
- Source: R1_cooling_findings.md and R1_cooling_outputs/, with archived point values from
  outputs/results.json. The execution provenance is recorded in that report.
