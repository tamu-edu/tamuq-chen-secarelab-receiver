# R1 scope check: verified findings and drafting guidance

Status: the numerical wall-profile check and archived-output review are complete. No
manuscript draft, original dataset, production reduction, archived output, project file, or
manifest was modified. The new script writes only `R1_scope_outputs/`.

## 1. What the uniform-h inference establishes

The inversion of the outlet temperature with a uniform conductance is conditional on a uniform
axial conductance. Thus, an increasing fitted `N(Re)` by itself does **not** logically exclude an
arbitrary flow-independent function `h(z)`: the experiment's wall temperature profile varies
from run to run, and the scalar `N` obtained by fitting those profiles under uniform `h` need not
equal the transfer-unit integral for a different spatial weighting. Under the single-stream
equation, a fixed `h(z)` still has a `1/mdot` multiplier, but that structural observation is not
the same as showing that the uniform-h inversion recovered the correct multiplier for every
possible fixed profile.

The archive contains a stronger, direct check: `fixed_profile_test` fitted shared fixed
`h(z)` and shared fixed `Nu(z)` profiles to the run-specific wall temperatures. It reports
large residuals and residual trends with `ln(Re)` for the tested finite profile families. For
shared `h(z)`, the RMS residuals span 54.2–64.2 K and `r` versus `ln(Re)` is about -0.942 to
-0.947 across 2-, 3-, 5-, and 7-node representations. Shared `Nu(z)` at 3 and 5 nodes gives RMS
residuals 55.8 and 54.6 K and correlations -0.946 and -0.948. This is evidence against those
tested fixed-profile representations. It is not a proof against every mathematically possible,
unconstrained `h(z)`.

### Paste-ready scope wording

> The measured increase in the transfer-unit count is inconsistent with a flow-independent
> conductance under the uniform-conductance inversion. Because the measured axial wall profile
> changes between runs, that scalar inversion alone does not exclude every possible fixed
> spatial conductance distribution. We therefore also fitted shared fixed `h(z)` and `Nu(z)`
> profiles to the run-specific wall temperatures. The tested 2- to 7-node profiles retain large,
> Reynolds-ordered residuals (section 5.2), which rejects those fixed-profile families over the
> measured envelope. The result is not an exhaustive exclusion of arbitrary unconstrained
> functions `h(z)`.

## 2. Wall extrapolation: all positive roots and fitted exponents

The archived `wall_extrapolation_sensitivity` routine screened out a run whenever
`Tw(z=L) <= T3`. That condition does not establish that the inverse is unsolvable: the gas may
heat and then cool downstream, so `Tg_exit(N)` can reach the measured `T3` at finite `N` even
when the exit wall temperature is below `T3`. The routine's label "infeasible" and its null
exponent for the two linear-rear profiles are therefore not justified by this exit-temperature
test.

The replacement scan uses the governing ODE with the same piecewise-linear wall profile through
the sensor locations and selected front/rear extrapolations. On each linear wall segment, it
uses the exact update

`Tg_end = Tw_end - b/N + (Tg_start - Tw_start + b/N) exp(-N ds)`.

For every run and each of the six profiles, the script scanned 3,201 logarithmically spaced
positive `N` values from `1e-8` through `1e5`; every sign-changing bracket was solved by
bisection. The exact segment solution avoids the high-`N` instability of explicit Heun steps.
Root residuals were below `6e-10 K`. Every root also had a matching bracket and was independently
checked against 400- and 800-step Heun integrations on the lower branch.

| Rear / front profile | Runs with no root | One root | Multiple roots | Exact ODE exponent | Heun exponent, 400 / 800 | Upper-branch exponent |
|---|---:|---:|---:|---:|---:|---:|
| const / const | 0 | 15 | 0 | +0.340811 | +0.340812 / +0.340811 | — |
| const / linear | 0 | 15 | 0 | +0.342934 | +0.342935 / +0.342934 | — |
| half / const | 0 | 15 | 0 | +0.330705 | +0.330706 / +0.330705 | — |
| half / linear | 0 | 15 | 0 | +0.332892 | +0.332893 / +0.332892 | — |
| linear / const | 0 | 10 | 5 | +0.319407 | +0.319408 / +0.319407 | +3.37529* |
| linear / linear | 0 | 10 | 5 | +0.321668 | +0.321669 / +0.321668 | +3.37529* |

`*` The upper-branch slope is fit only to the five multiple-root cases; it is not a full-cohort
exponent. For both linear-rear profiles, the two roots occur for E71, E75, E76, E80, and E81.
Their upper roots are respectively `40.928176`, `56.756490`, `20.306469`, `199.846995`, and
`31.514124`. Their lower roots, as well as all roots for all profiles, are in
`R1_scope_outputs/R1_scope_roots.csv`.

The exact-ODE root scan was repeated with 3,201 points over `1e-8 <= N <= 1e5`; the listed root
counts and root values were stable under denser bracketing. This finite-range scan is numerical
coverage, not a formal proof about every positive `N`; the exact segment solution approaches the
rear/exit wall temperature as `N` increases. The 400-to-800-step Heun change in the
lower-branch fitted exponent is at most `1.10e-6`; the largest per-run lower-root shift is
`6.53e-6` transfer units. For the linear-rear cases with two
roots, use the lower branch for continuity with the existing reduction's small-`N` bracket and
state that branch choice. Do not describe the inverse as globally unique. These exact-root
exponents are close to the archived one-root values for the four profiles the old screen
retained; the formerly screened linear-rear profiles now have finite all-run lower-branch fits.

### Paste-ready correction for the wall-profile table

> A linear rear-wall extrapolation gives a non-unique inverse for five runs because the gas can
> cool downstream. We retain the lower positive root, which is continuous with the low-`N`
> solution branch retained for the other profiles, and report the second roots separately. All 15 runs have a
> positive lower root for each extrapolation. The all-run lower-branch exponents are +0.3194 for
> linear-rear/constant-front and +0.3217 for linear-rear/linear-front. These remain sensitivity
> cases, not alternative preferred estimates.

## 3. Participation scaling and its interpretation

The archived fitted exponent is `+0.340812` (standard error `0.040371`); the grouped exponent is
`+0.355850` (standard error `0.009933`). Relative to the single-stream requirement `-1`, the
exponent difference is `+1.340812` pooled and `+1.355850` grouped. Across the measured `Re`
envelope (23.2359–93.5604), the implied *ratio* in `phi` is 6.47 [6.12, 6.85] pooled and
6.61 [6.52, 6.70] grouped; these intervals propagate the regression standard error only.

The `<= 15%` statement is conditional on interpreting `phi` as a fraction bounded by one at the
high-flow end within the assumed `N = phi N_fixed` construction. The experiment did not measure
the physical fraction of conductance contacted by the metered flow, and the absolute
normalization of `N_fixed`/`phi` is not independently measured here. Present 15% as a model-based
conditional upper bound, not a directly measured participation fraction. Preserve the decision
not to solve a new flow-distribution or mechanism model.

### Paste-ready qualification

> Within the representation `N = phi(Re) N_fixed(Re)`, the exponent difference requires `phi`
> to increase by a factor of about 6.5–6.6 over the measured Reynolds-number range. If `phi` is
> interpreted as a bounded participating fraction with `phi <= 1` at the high-flow end, this
> corresponds to a conditional upper bound of about 15% at the low-flow end. This is a
> normalization-dependent model interpretation, not a physical fraction measured in this
> campaign, and it does not identify a mechanism.

## 4. Artifacts and validation state

- Verified inputs: `R1_draft_4_2_scope.md`, `R1_draft_5_2.md`,
  `R1_participation_bound.md`, relevant `receiver_reduction.jl` routines,
  `outputs/groups.csv`, and archived `outputs/results.json`.
- Executed `R1_scope_check.jl` with Julia 1.12.6 and the existing `--project=.` environment.
  CSV/DataFrames loaded successfully; no package installation or environment change was made.
- Script and two generated tables are task-local. The exact-root model comparison and
  lower-branch Heun convergence check are complete. A second equilibrium/mechanism model was
  not run, consistent with the no-new-mechanism-model decision.
