# R1 draft connecting observations to model development

Addresses R2-9 and supports R2-8 and R2-13. Proposed insertion in section 5.1 or 5.3.
The submitted Word documents have not been edited. This is a validation specification,
not evidence that a new distributed receiver model was solved or validated.

## Drafted paragraph

> The measurements provide separate targets for model development and parameter identification. An outlet-temperature fit tests an integral response but does not independently determine the axial temperature field or interfacial coefficient. The wall temperatures should therefore be compared at their measured locations, and interior and plenum signals should be compared through observation models appropriate to their installation. A continuum model may include axial and radial solid transport and, where required, multiple pressure-coupled gas paths, but these additions must be tested rather than inferred uniquely from an apparent coefficient. Flow-dependent coefficients remain an admissible empirical closure if their calibration range and reference-temperature convention are stated. The present data constrain an effective assembly response; extracting transferable macroscopic convective, radiative and conductive coefficients requires additional independent information or explicit bounds on their confounding.

## Proposed validation targets

| Observation or limitation | Model representation to examine | Validation or identification target |
| --- | --- | --- |
| Axial wall inversion and different front/rear flow sensitivities | Axial solid transport and distributed absorbed energy | Simultaneous wall-temperature profiles across all three irradiance configurations |
| Wall/interior temperature differences | Radial gradients plus probe radiation/contact/stem effects | Co-located measurements or probe-model sensitivity; do not identify the difference directly as gas-solid disequilibrium |
| Nearly flow-invariant outlet readings | Outlet mixing and plenum-probe observation model | Outlet enthalpy or independently characterized bulk-gas temperature |
| Flow-dependent apparent transfer units | Flow-dependent closure or multiple gas paths as competing hypotheses | Trends and residuals across flow, with measurement-bias scenarios stated |
| Slow heating/cooling response | Distributed assembly thermal mass and temperature-dependent losses | Transient shapes across flow; conditional cooling identification and window sensitivity |
| Unresolved pressure boundary and possible bypass | Separate monolith, clearance and surrounding-flow resistances | Face-to-face pressure series, zero checks and sealed-clearance comparison |

## Integration rule

If an explicit numerical closure is fitted later, separate its calibration observations from its
validation observations. The current fitted profiles and pooled/grouped regressions use the same
campaign data and are not held-out predictive validation. No performance gain or uniquely identified
flow distribution is claimed here.
