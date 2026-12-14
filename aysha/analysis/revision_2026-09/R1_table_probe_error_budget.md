# R1 probe uncertainty assessment

Addresses R2-7 and supports R1-5. Revised on 2 December 2026.
The table distinguishes a specified calibration model from unmeasured installation effects.
The submitted Word documents and production uncertainty archive have not been edited.

## Draft table for supplementary section S2

| Probe | Type and location | Calibration and drift treatment | Installation effects not independently quantified |
| --- | --- | --- | --- |
| T8 | N; 1.5 mm OD; side wall at 11 mm | Individual calibration offset; separate per-run drift | Contact resistance, radiation, stem conduction and spatial representativeness |
| T12 | N; 1.5 mm OD; side wall at 58 mm | Individual calibration offset; separate per-run drift | As for T8; differential error relative to T8 affects the inversion indicator |
| T11 | N; 1.5 mm OD; side wall at 107 mm | Individual calibration offset; separate per-run drift | As for T8; the unmeasured rear wall profile adds reconstruction uncertainty |
| T9 | N; 0.5 mm OD; flow-exposed at 58 mm | Individual calibration offset; separate per-run drift | Radiation, stem conduction, local flow obstruction, and local temperature representativeness |
| T10 | N; 0.5 mm OD; flow-exposed at 107 mm | Individual calibration offset; separate per-run drift | As for T9 |
| T3 | N; 1.5 mm OD; outlet plenum | Individual calibration offset and per-run drift; +/-25 K uniform-bias sensitivity reported separately | Radiation/convection/stem balance and representation of mixed outlet enthalpy; actual bias and flow dependence unmeasured |
| T2 | K; surrounding insulation | Calibration and drift may be sampled but do not enter the reported heat-transfer coefficients directly | Contact, radiation, spatial representativeness and insulation thermal history |
| T15 and T16 | K; behind and beside the cavity | Their separate offsets and drifts must enter the mean ambient reference and every downstream quantity using it | Whether two ambient points represent the receiver inlet under irradiation |

## Draft accompanying paragraph

> Type N and type K probes share the adopted IEC class 1 tolerance expression over the relevant range, but equal specifications do not imply identical or cancelling errors. Calibration contributions are assigned to individual sensors and correlated across their repeated observations. The ambient reference is the mean of T15 and T16, so its uncertainty must follow the same averaging operation. The sensor specification does not include radiation, contact, stem conduction or spatial sampling errors introduced by installation. Those terms remain unmeasured and are distinguished from the propagated calibration and drift contributions in the table.
>
> The interior readings represent probe temperatures rather than independently measured bulk gas temperatures. Radiative loading can move them towards the surrounding solid temperature, but stem conduction, spatial gradients and wall-probe bias prevent treating the apparent wall-to-interior deficit as a rigorous lower bound on the true interfacial temperature difference. Similarly, the +/-25 K T3 band is a declared sensitivity scenario, not an experimentally demonstrated bound on installed-probe error. A bias varying with flow is assessed separately from a uniform shift.

## Legacy implementation discrepancy and reporting rule

The production Monte Carlo perturbs T2, T3 and the five wall/interior receiver channels, but
does not perturb the steady ambient reference before calculating effectiveness, NTU, Nu and
enthalpy. A separate ambient draw enters a transient property term. Its documentation therefore
must not say that T15/T16 errors were already propagated consistently through every quantity.

The corrected sensitivity ensemble must state how separate T15/T16 calibration draws and
their averaged drift are propagated. Independent per-probe drift of 0.5 K gives a standard
uncertainty of 0.5/sqrt(2) K for their mean, not sqrt(2)*0.5 K. Common-mode ambient error would
require an additional assumption and is not measured by the two probes alone.

Use R1_uncertainty_findings.md for execution status and numerical results. The legacy outputs/
archive remains a baseline, not a corrected uncertainty archive.

## Remaining measurement limitation

This assessment makes the uncertainty model explicit; it does not quantify the unknown
installation effects. Corrected narrow calibration intervals alone cannot validate a temperature
gradient or a physical mechanism in the presence of those unmeasured systematics.
