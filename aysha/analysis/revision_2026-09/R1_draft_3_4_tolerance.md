# R1 draft for thermocouple tolerance and uncertainty

Addresses R1-5 and supports R2-7. Revised on 2 December 2026.
The submitted Word documents and production uncertainty archive have not been edited.

## Replacement in section 3.4 and supplementary section S2

> The IEC 60584 class 1 tolerance adopted for the type N and type K probes, max(1.5 K, 0.004|t|), is a conformity limit rather than a standard uncertainty or a stated 95% coverage interval. In the absence of individual calibration evidence specifying an error distribution, a rectangular distribution over the adopted limits is used for the calibration contribution. For a half-width a, its standard uncertainty is a/sqrt(3). The earlier normal assumption used a/2; the rectangular treatment increases this input standard uncertainty by 2/sqrt(3), or 15.5%. At a tolerance of 3.7 K, the corresponding standard uncertainties are 2.14 K and 1.85 K, respectively.
>
> The calibration draw is shared across observations from a physical sensor, while the declared 0.5 K per-run drift contribution is treated separately. The assumed probability distribution and the correlation of errors across measurements are distinct choices: a shared offset does not establish that its distribution is normal. The inlet-reference uncertainty must be propagated from the two ambient probes into their mean and into every subsequent use of that reference. Installation effects, including radiative loading, contact resistance, stem conduction and spatial representativeness, are not specified by the IEC tolerance and are assessed separately.

## Numerical reporting rule

Four isolated 4,000-realization cases were executed with seed 20260902, fully correlated MFC
unit errors (rho = 1), and the main-text/code MFC full scale of 5.722 sL/min held fixed.
Calibration offsets remain shared across runs; Gaussian drift remains separate. These are
comparisons under stated error models, not new calibration measurements.

| Calibration and ambient treatment | Mean pooled Nu exponent | MC SD | Mean N_prof exponent | MC SD | Matched C_eff MC SD [J K^-1] |
| --- | ---: | ---: | ---: | ---: | ---: |
| Legacy normal, legacy ambient path | 1.44445 | 0.00318 | 0.34077 | 0.00309 | 37.6 |
| Rectangular, legacy ambient path | 1.44442 | 0.00334 | 0.34074 | 0.00323 | 37.0 |
| Normal, consistent ambient propagation | 1.44442 | 0.00324 | 0.34074 | 0.00316 | 37.6 |
| Rectangular, consistent ambient propagation | 1.44449 | 0.00334 | 0.34082 | 0.00326 | 36.3 |

The positive N_prof exponent survives these calibration/ambient scenarios. Its regression SE
of approximately 0.040 remains much larger than the propagated MC SD. This does not establish
robustness to unmeasured installation bias or the flow-dependent T3 scenarios of section 5.2.
Small changes between Monte Carlo cases include finite-sample variation and should not be
interpreted as a physically meaningful reduction in capacitance uncertainty.

The rectangular/consistent-ambient case gives a conditional matched-capacitance percentile
interval of approximately 221-363 J K^-1; its MC mean is 279.8 J K^-1, while the nominal point
estimate remains 275.5 J K^-1. Do not substitute the MC mean for the nominal estimate or treat
this conditional percentile interval as resolving the three-run regression limitation.

The repeated N inversion was accelerated with exact piecewise-linear-wall integration. On all
15 nominal runs and 20 randomized 15-run sets, its maximum difference from the original
400-step Heun inversion was below 4.9e-6 in N and 1.4e-6 in the fitted exponent. Legacy means
and SDs otherwise reproduce the archived values; the approximately 1.2e-6 shift in the legacy
N exponent is numerical integration error, not a physical change.

This is the proposed corrected uncertainty formulation. The legacy intervals in outputs/
were generated using the old formulation and must not be relabelled as corrected results.
Report the isolated rerun, its sample count, controller correlation assumptions and ambient
treatment before replacing any uncertainty values. A 15.5% change in an input standard
uncertainty is not an established bound on changes in nonlinear output intervals.

## Source and qualification

The manufacturer MFC accuracy and repeatability limits also require an explicit conversion
to a probability model. The isolated comparisons retain the existing MFC constants to separate
the thermocouple and ambient effects; they do not validate the legacy MFC assumption that the
0.5% full-scale repeatability bound represents approximately two standard deviations. Reconcile
that choice, the separate 1% accuracy specification, and F = 5.722 versus 10 sL/min with the
calibration documentation before promoting the revised uncertainty archive.

Use JCGM 100:2008 section 4.3.7 for the bounds-only rectangular treatment; the IUPAC guide may
also be cited after checking the relevant passage. Do not claim batch calibration, measured
95% coverage or robustness of every conclusion unless supported by calibration records or
the numerical comparison. A rectangular prior is a declared uncertainty model, not proof
that installed sensors remain within their supply tolerance.
