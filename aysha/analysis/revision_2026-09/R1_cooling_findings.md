# R1 cooling-capacitance check: findings and limitations

## Analysis performed

The cooling logger records were independently refit using the reduction's sensor mapping and temperature conversion. For each run, ambient temperature is the mean of the final 120 s; sensor excess is fit as `ln(T - T_amb)` against time using samples in the final 40%, 50%, or 60% of the record with excess above 5 K and at least 20 eligible samples. Six probes were eligible in all nine run-window combinations. The 50% case reproduces the archived eigenvalues. The archived pooled and matched exchange values were held fixed while refitting the three-run linear identifications, isolating the transient-window effect.

## Cooling window sensitivity

| Final fraction | Matched-ε C_eff [J K⁻¹] | Matched R² | Pooled-ε C_eff [J K⁻¹] | Pooled R² |
|---:|---:|---:|---:|---:|
| 40% | 288.1 | 0.9814 | 312.4 | 0.9569 |
| 50% (archived) | 275.5 | 0.9863 | 298.3 | 0.9644 |
| 60% | 261.9 | 0.9906 | 283.2 | 0.9715 |

Across these plausible windows, matched-ε C_eff changes by 26.2 J K⁻¹ (9.5% of the 50% estimate); the pooled-ε values remain higher by 21.3–24.3 J K⁻¹. This is a window and estimator sensitivity, not a sampling confidence interval. Across the six probe slopes within each run, the max-minus-min spread divided by the mean is 7.6–16.2% across cases (baseline 50%: 12.3% for C69, 7.6% for C80, 15.1% for C81). The corresponding baseline population SD/mean is 3.77%, 2.73%, and 4.81%; thus the draft's blanket “agree to 3.7%” should be qualified or removed.

## Regression uncertainty with three cooling runs

For the primary matched-ε fit to the archived three cooling eigenvalues, OLS gives slope 0.00363038 s⁻¹/(W K⁻¹), intercept 0.00028896 s⁻¹, R² = 0.98626, and slope SE 0.00042855 in the same slope units. With n = 3, residual df = 1 and t(0.975, 1) = 12.706, the conventional two-sided slope 95% interval is [−0.0018149, 0.0090756]. It crosses zero. Since C_eff is the reciprocal of the slope, this interval does not yield a finite, ordinary 95% confidence interval for C_eff; do not report a symmetric or linearized C interval from this regression. The pooled-ε fit also has a slope interval crossing zero [−0.0048318, 0.0115365].

The 269–298 J K⁻¹ spread among matched cooling, pooled cooling, joint, and deep-probe heating estimators describes model/estimator sensitivity (about 11% relative to the primary value), not statistical uncertainty. The all-six-probe heating result is a sensor-selection diagnostic, not another candidate capacitance. The estimators reuse assumptions and, for cooling, differ in whether each run's heating-derived effectiveness is matched or pooled.

## Heating window and physical interpretation

The archived deep-probe heating-window results give C_eff = 294.7, 280.6, 263.7, 227.9, and 199.5 J K⁻¹ for deficit windows 0.05–0.35, 0.07–0.45, 0.10–0.50, 0.15–0.60, and 0.20–0.70, respectively. This strong dependence is another estimator/window sensitivity, not independent validation of a shared capacitance. Applying heating-derived ε to cooling transients assumes the steady heating ε-versus-flow relation transfers to cooling. The inversion also treats c_p as evaluated at the mean gas temperature and represents parasitic loss with a constant K_loss. These are effective, conditional parameters; three cooling transients do not establish flow dependence or partition the identified capacitance among holder, insulation, and plenum hardware.

For the T3 systematic band, use the primary matched result 275.453 J K⁻¹ and range 271.3299–280.0840 J K⁻¹ (−1.50%/+1.68% relative to the primary value; 3.18% full span). Do not call the full span 1.6%.

## Paste-ready paragraph

> The primary cooling identification uses three transients (one residual degree of freedom), so its high fit quality does not by itself establish the statistical precision of the capacitance. Refitting the decay over the final 40%, 50%, and 60% of each record, with a 5 K sensor-excess cutoff, gives matched-effectiveness capacitances of 288.1, 275.5, and 261.9 J K⁻¹, respectively; the archived 50% window is the middle case. The within-run probe slopes also show finite dispersion: their baseline population standard deviations are 2.7–4.8% of each run's mean, with maximum-to-minimum spreads of 7.6–15.1%. For the three-point matched-effectiveness regression, the conventional slope 95% interval is −0.00181 to 0.00908 s⁻¹/(W K⁻¹), crossing zero; consequently its reciprocal does not support a finite ordinary 95% confidence interval for C_eff. The 269–298 J K⁻¹ spread across matched and pooled cooling, joint, and deep-probe heating estimators is therefore best described as estimator sensitivity, not statistical uncertainty. In particular, transferring the heating-derived effectiveness relation to cooling and representing gas heat capacity by its mean-temperature value and parasitic loss by a constant conductance are assumptions of this effective identification. The three cooling runs do not establish a flow dependence or resolve the capacitance among holder, insulation, and plenum hardware.

## Reproducibility and execution note

`R1_cooling_check.jl` was run with Julia 1.12.6 from the isolated `R1_validation_environment` project, including `receiver_reduction.jl` in include-only mode. It wrote both CSVs under `R1_cooling_outputs/`. Julia results match the independent Python/pandas calculations to reported precision, and the script records per-run probe spread and population CV. Running against the original project manifest remains blocked by `KeyError: key "IntervalSets" not found`; no package installation, manifest change, or environment repair was attempted. The isolated validation project was used as prepared and was not modified for this check.

