# R1 draft for applicability and scope of the transfer unit tests

Addresses R1-2 and R2-8. Revised after the numerical scope check on 2 December 2026.
The submitted Word documents and production outputs have not been edited.

## Replacement after the reference scaling in section 4.2

> For a single gas stream with constant per-run heat capacity, the equation m_dot c_p dT_g/dz = h(z) P [T_s(z) - T_g(z)] gives an integrated transfer-unit count N = integral[h(z) P dz]/(m_dot c_p). If h(z) is fixed across flows, its numerator is fixed. The resulting inverse-flow dependence is a reference prediction of that closure; the small property correction depends on whether dimensional h or Nusselt number is held fixed.
>
> Here N_prof is obtained by adjusting one spatially uniform coefficient to each run's measured axial wall profile and outlet temperature. It is an inferred assembly index under that representation, not an independently measured integral of an arbitrary interfacial h(z). Because wall profiles change between runs, the increase in this fitted scalar alone does not exclude every mathematically possible flow-independent spatial profile. The direct shared-profile fits in section 5.2 provide a separate test of the stated finite-dimensional h(z) and Nu(z) families. Their flow-ordered residuals show inadequacy of those tested closures under the adopted wall reconstruction; they do not prove failure of every unconstrained h(z).
>
> The comparison does not generally exclude Reynolds-dependent coefficients, multi-stream formulations, or coupled continuum transport models. Uniformly distributed inlet flow alone does not establish a model's adequacy; its transport and observation assumptions must still be tested. The applicability of NTU_app = -ln(1 - effectiveness) is likewise conditional on the isothermal-wall reference, while N_prof additionally depends on wall reconstruction, the uniform-coefficient inversion and its solution branch.

## Replacement for the wall extrapolation sensitivity paragraph

> The unmeasured first 11 mm and final 30 mm were examined with six front/rear extrapolation combinations. A rear wall temperature below the outlet gas temperature is not an exclusion criterion: gas heated upstream may cool downstream. An exact integration of the piecewise-linear wall segments gives positive solutions for all 15 runs under every extrapolation. For linear rear extrapolation, five runs have two positive solutions in the numerical scan. We report the lower positive branch, connected to the lower-NTU solutions in the other reconstruction cases, and tabulate the second roots separately rather than describing the inverse as globally unique.

| Rear / front extrapolation | Pooled exponent on lower branch | Runs with two roots in scan |
| --- | ---: | --- |
| Constant / constant | +0.340811 | None |
| Constant / linear | +0.342934 | None |
| Half-slope / constant | +0.330705 | None |
| Half-slope / linear | +0.332892 | None |
| Linear / constant | +0.319407 | E71, E75, E76, E80, E81 |
| Linear / linear | +0.321668 | E71, E75, E76, E80, E81 |

> The lower-branch exponent remains positive, spanning +0.319 to +0.343 across these reconstructions. This sensitivity range does not include uncertainty in the radial wall field or installed-probe bias. The multiple solutions show that outlet temperature and a reconstructed wall profile need not uniquely identify even a single effective coefficient.

## Numerical basis

R1_scope_check.jl uses the exact segment solution of the stated ODE and scans 3,201 points
over 1e-8 <= N <= 1e5 before solving sign-changing brackets. Root counts refer to that finite
numerical scan, not a proof over all positive N. The lower-branch Heun check at 400 and 800
steps changes fitted exponents by at most 1.1e-6.

The production routine still applies the old exit-wall screening and has not been changed.
Replace SM S4's infeasible labels and its 0.012 sensitivity claim when the author incorporates
these results. The archived shared-profile fits use the baseline reconstruction; they were not
rerun for all six extrapolations.

## Abstract and conclusion consistency

Remove universal wording such as any fixed h(z), no recalibration removes the error, or every
local repair is excluded. Describe inadequacy of the tested fixed-conductance closures under
the declared reconstruction, branch and measurement assumptions. Keep the distinction between
observed temperature trends, inferred indices and proposed physical mechanisms.
