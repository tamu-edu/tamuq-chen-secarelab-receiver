# R1 draft, section 4.6: reading the energy-closure discrepancy

Answers **R1-3** and **R2-6**, and covers actions C1, C2 and C3. Section 4.6 in v10 is headed
"Delivered aperture irradiance". The material below is in SM S6 already; what follows lifts the
three elements that answer the reviewers directly into the main text, so that the discrepancy is
read as diagnosed rather than as unexplained.

## Drafted paragraph, replacing the closing sentences of section 4.6

> The disagreement between the two determinations is not reconciled by any single correction, and
> three observations locate it. First, outlet-probe bias cannot account for it: the uniform shift
> in T3 that would bring the closure to unity is -75 K at 456 kW m-2, -126 K at 304 and +75 K at
> 256, so the required correction changes sign between configurations and varies by some 250 K
> within a configuration across the flow range. Second, the assembly is not stationary when the
> runs end. The insulation probe rises from 308 to 356 K across the campaign, with a decay far
> slower than any run window, so a storage term of unknown sign is omitted from a closure that
> assumes stationarity, and the omission grows as run duration grows, which is to say as flow
> falls. Third, part of the gap is geometric and structural to the characterization rather than an
> execution error, since the Gardon gauge reports flux over a 499 mm2 exposed area against the
> receiver's 361 mm2 face, and in a focused Gaussian spot the gauge therefore averages a larger
> and more peripheral region than the receiver intercepts. The face-to-gauge ratio for a centred
> Gaussian spans 1.04 to 1.28 over plausible spot sizes, which brackets the 1.13 required at 456
> kW m-2 and covers roughly half the 1.32 required at 304, but not the 256 kW m-2 case, where the
> closure sits below nominal and a broader spot pushes the factor toward unity. No single cause
> accounts for all three configurations, and the delivered irradiance is therefore reported as a
> span rather than as a value.

## Second paragraph, answering whether the trends are affected (action C3)

> Whether the same uncertainties reach the heat-transfer results depends on which result is
> considered. Effectiveness, the transfer-unit count, the Nusselt correlation, the inversion
> criterion, the disequilibrium indices, the eigenvalue identification and the similarity collapse
> are formed from measured temperatures and flows alone and do not use the aperture irradiance at
> any step, so the closure discrepancy does not propagate into them. Only the efficiency and the
> delivered power per unit mass depend on it, and both are reported as spans for that reason. The
> one coupling that does remain is through non-stationarity rather than through irradiance: the
> residual storage identified above varies with run duration and therefore with flow, and a
> flow-varying bias of that kind would act on the fitted exponents. This campaign does not bound
> it, and it is carried as a limitation in section 5.4 rather than as a correction.

## Table 2 footnote (action C2)

> `eta_nom` is referred to the nominal radiometric irradiance of the configuration. Values at or
> above unity, which occur for E72 and E73 at 304 kW m-2, follow from the closure discrepancy
> quantified in this section and are not a measurement of efficiency exceeding unity. The
> efficiency spans quoted in the conclusions, based on 450-517, 304-402 and 200-256 kW m-2, are
> the figures to use.

## Values used, for checking

Required uniform T3 shifts, the insulation probe range, the gauge and face areas, the
face-to-gauge ratios and the closure ratios are all taken verbatim from SM S6, which sources them
to `outputs/flux_geometry.json` and `outputs/results.json` key `delivered_power`. Table 2 of v10
gives `eta_nom` = 1.223 for E72 and 0.985 for E73; confirm both before writing the footnote, since
only E72 exceeds unity.
