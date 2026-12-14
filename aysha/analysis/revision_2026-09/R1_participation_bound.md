# R1 conditional conductance amplification

Addresses R1-1, R2-2, R2-4 and R2-5. Revised on 2 December 2026.
This retains the selected scope of a quantitative sensitivity calculation without solving a
new flow-distribution mechanism. The submitted Word documents have not been edited.

## Construction and assumptions

Define an effective multiplier Psi through N_prof = Psi(Re_nom) N_ref, where N_ref is the
chosen fixed-conductance reference with exponent -1. This is a declared representation, not
an independently measured partition of channels, surface area or gas flow. Under it,

    Psi proportional to Re_nom^(b_measured + 1).

The normalization of N_ref is unspecified, so the absolute value of Psi is not identified.
The calculation describes the amplification required relative to this reference, conditional
on the inferred N_prof, wall reconstruction, solution branch and temperature measurements.

## Archive based calculation

The unrounded Reynolds limits are 23.2358988 and 93.5604053, a ratio of 4.0265456.

| Fit | N_prof exponent and regression SE | Psi exponent | Amplification across range | Range from exponent +/-1 SE |
| --- | --- | ---: | ---: | --- |
| Pooled | +0.340812 +/-0.040371 | +1.340812 | 6.473 | 6.12-6.85 |
| Grouped | +0.355850 +/-0.009933 | +1.355850 | 6.610 | 6.52-6.70 |

These are one-standard-error sensitivity ranges propagated through the power law, not 95%
confidence intervals or comprehensive measurement uncertainty bounds. The table uses the
archived baseline uniform-h lower branch; new wall reconstructions and flow-dependent probe
bias are evaluated separately.

## Proposed paragraph in section 5.2

> A conditional measure of the additional flow dependence is obtained by writing N_prof = Psi(Re_nom) N_ref, with N_ref proportional to Re_nom^-1 for the fixed-conductance reference. The archived pooled and grouped exponents then require Psi to increase by factors of 6.47 and 6.61, respectively, across the measured Reynolds-number range. This is an effective-conductance amplification within the stated representation. It does not measure a channel-flow fraction or a contacted fraction of the monolith, and it does not identify redistribution or bypass. In particular, bypass changes outlet enthalpy through mixing and need not map to a multiplicative NTU fraction.

## Optional conditional fraction statement

If Psi is additionally postulated to be a bounded participating fraction, with Psi <= 1 at the
high-flow end, its low-flow value would be <=1/6.473 = 0.1545. This conditional normalization
argument is mathematically valid but is not an experimentally identified fraction. Omit the
15% claim from the main physical conclusions; it is not required to report the amplification.

## Sources and existing CSV

Point values are from outputs/results.json (ntu_profile) and outputs/groups.csv, reviewed in
R1_scope_findings.md. R1_participation_bound.csv retains its legacy phi_* column names and
rounded values for provenance; those columns must be read only under the conditional
construction above, never as measured participation or calibrated fraction estimates.
