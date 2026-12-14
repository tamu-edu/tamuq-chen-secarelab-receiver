# R1 draft for interpretation of the flow response

Addresses R1-1, R1-2, R2-2, R2-4, R2-5, R2-8 and R2-15.
Revised after the independent checks on 2 December 2026.
This replaces the affected argument, rather than only reordering the previous claims.
The submitted Word documents have not been edited.

## Proposed replacement discussion in section 5.2

> The temperature measurements show a systematic dependence on metered flow, expressed by increasing apparent transfer units under the adopted temperature reference. The profile-based inversion gives a pooled exponent of +0.341 in the baseline wall reconstruction. This scalar is conditional on a uniform coefficient and should not be equated to an independently measured integral for arbitrary h(z). The direct shared-profile tests provide stronger evidence against the particular fixed h(z) and Nu(z) families fitted here: under the baseline reconstruction, substantial outlet residuals remain ordered by Reynolds number. These numerical tests establish limitations of the tested closures, rather than an exhaustive impossibility result for all single-stream or continuum formulations.
>
> Wall extrapolation gives a further identifiability limitation. All six reconstructions have positive lower-branch solutions for all 15 runs, and their pooled exponents range from +0.319 to +0.343. Linear rear extrapolation produces a second positive solution in five runs. Those cases cannot be discarded solely because their exit wall temperatures fall below the outlet gas reading; gas can cool against a downstream wall. The lower branch is used for the sensitivity comparison, and the alternative roots are reported separately.
>
> Within a conditional representation N_prof = Psi(Re_nom) N_ref with a fixed-conductance reference N_ref proportional to Re_nom^-1, the baseline exponents imply a 6.47- to 6.61-fold amplification of Psi across the measured flow range. This is a requirement on an effective multiplier in that representation. It does not determine the fraction of flow in hot channels or bypass, and no new flow-distribution model has been fitted.
>
> Temperature-dependent redistribution among channels and peripheral bypass remain candidate explanations. Both can alter the relation between metered total flow, local heat exchange and mixed outlet temperature. However, the present campaign does not measure the individual flows, bypass fraction or true mixed outlet enthalpy, and the installed pressure records cannot distinguish the mechanisms (section 4.7). A flow-dependent coefficient or a more detailed coupled thermal and observation model remains an alternative description.
>
> Measurement and reduction effects must also be considered. Changing the steady averaging window from 60 to 240 s changes the baseline pooled N_prof exponent only from +0.3425 to +0.3374, and the grouped exponent from +0.3576 to +0.3519. This supports local window robustness but does not prove complete assembly stationarity. A declared outlet-bias scenario varying linearly with ln(Re_nom), with opposite endpoint biases of +/-25 K over the campaign range, reduces the grouped exponent from +0.3558 to +0.1163 for the bias direction that overstates high-flow outlet temperature. The grouped trend is removed at an endpoint amplitude of about 37.7 K. This scenario is not a measured error or confidence bound; it shows why robustness to a uniform outlet offset cannot establish robustness to an unmeasured flow-dependent bias.
>
> The auxiliary dimensionless groups characterize local transport scales but do not uniquely identify the missing mechanism. In particular, the reported radiation-conduction number uses gas conductivity and cannot establish that radiation dominates redistribution within the solid. A Biot number formed with an apparent coefficient also does not rule out every solid-side or assembly resistance. These quantities should therefore not be used to exclude all local thermal explanations or to establish lateral flow stabilization.
>
> The data support testing effective closures against spatial temperatures and transients over several operating conditions. They do not establish that maldistribution is responsible for the observed exponent. Face-to-face pressure measurements with a sealed-clearance control, independently measured outlet enthalpy, and radial temperature information would constrain the competing explanations. End-window slopes and thermal histories are needed separately to assess storage; pressure alone does not measure it.

## Required changes elsewhere

- Remove the abstract's categorical list of four excluded repairs and its unsupported ranking
  of flow distribution as the most likely missing element.
- Qualify conclusion statements in the same terms as the scope and measurement assumptions.
- Replace the radiation-based solid redistribution/stabilization claims rather than simply
  changing the conductivity denominator and retaining the causal conclusion.
- The Song comparison may retain the grouped exponent if explicitly labelled as grouped.
  Pooled and grouped fits need not be forced to the same numerical exponent.
- Use R1_draft_model_implications.md to connect the observations to numerical-model targets.
- Sources: R1_scope_findings.md and R1_thermal_findings.md. The new sensitivity outputs remain
  separate from the archived production analysis.
