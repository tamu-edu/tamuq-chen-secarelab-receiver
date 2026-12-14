# R1 analysis review and revised draft package

Updated on 2 December 2026 after five lower-cost independent analysis tasks and parent review.
The R1 replacement text now separates observations, conditional inversions, statistical
uncertainty and proposed physical mechanisms. The submitted Word documents were not edited.

## Main findings

| Check | Result | Consequence for the manuscript |
| --- | --- | --- |
| Wall extrapolations | All six have positive lower-branch solutions; five linear-rear cases also have a second root. Lower-branch pooled exponent spans +0.319 to +0.343. | Remove the exit-wall-based infeasible rule and report branch choice/non-uniqueness. |
| Closure rejection | Uniform-h inferred N alone does not reject arbitrary h(z). Archived direct profile fits test specific families under the baseline reconstruction. | Restrict model-rejection claims to tested representations and assumptions. |
| Steady averaging windows | Pooled N_prof exponent is +0.3425, +0.3408 and +0.3374 for 60, 120 and 240 s. | Report local-window robustness without claiming complete stationarity. |
| Flow-dependent outlet bias | A hypothetical log-flow bias with endpoint amplitude +/-37.7 K removes the grouped N_prof exponent. | Uniform-offset robustness does not exclude a flow-dependent thermocouple bias; the scenario is not a measured error. |
| Cooling windows | Matched C_eff is 288.1, 275.5 and 261.9 J K^-1 for final 40%, 50% and 60% fits. | Treat capacitance as conditional and report window sensitivity. |
| Three-run cooling regression | Conventional slope 95% interval crosses zero with one residual degree of freedom. | Its reciprocal does not support a finite ordinary 95% capacitance interval; distinguish conditional Monte Carlo intervals. |
| Participation multiplier | Baseline effective amplification is 6.47-6.61 relative to the chosen fixed-conductance reference. | Do not call it measured channel/flow participation; the 15% argument needs an additional bounded-fraction assumption. |
| Regression bands | Full intercept/slope covariance and pointwise 95% bands were calculated. | Existing exponent-only shading must be corrected or labelled as slope sensitivity. |
| Calibration and ambient Monte Carlo | Four 4,000-draw cases completed. N_prof mean remains near +0.341; its MC SD changes from 0.00309 to 0.00326 in the rectangular/consistent-ambient case. | Correct the tolerance argument and ambient propagation; retain separate regression and installation-bias limitations. |
| Energy and instrumentation | E72 is 1.223; E73 is 0.985. Metering is downstream. Pressure accuracy is not resolution. | Correct the footnote, apparatus description and causal energy-accounting claims. |

## Revised text and evidence

R1_corrective_actions.md is the main index, with all 27 editor/reviewer comment positions,
replacement-block status and remaining author actions. E3 remains IGNORE as instructed by
the current comments file.

Revised blocks cover nominal flow, thermocouple uncertainty, model scope, capacitance,
energy accounting, pressure limitations and mechanism interpretation. The probe table,
conditional-amplification note, numerical-correction list, figure plan and captions were
reconciled. R1_draft_model_implications.md adds the requested connection to numerical-model
development without claiming that a new mechanism model was solved.

The five findings reports and R1_*_outputs directories contain scripts, calculations and
execution provenance. Original R1 drafts and concurrent author updates were preserved under
R1_review_originals_20261202.

## Validation and protected inputs

The scope, thermal-window/bias, cooling and regression-covariance checks executed successfully
with Julia 1.12.6. A separate metadata-restored project was used where original imports failed;
its package UUIDs, versions and git-tree hashes were verified unchanged. No package resolution
or installation was performed. The author-reported successful figure rendering is retained;
agent-side permission failures do not override it.

The four 4,000-draw uncertainty cases also completed in that isolated project. Exact
piecewise-linear-wall integration was checked against the original 400-step Heun inversion
on nominal and randomized records before accelerating the repeated inversions. The MFC
parameters were held fixed, so the results do not resolve the full-scale documentation mismatch.

R1_protected_input_check.csv verifies that all 34 protected source/document/environment/output
files matched their starting SHA-256 hashes. The agents did not overwrite the author's
production figures or archived results.

Final checks parsed all eight R1 Julia scripts without syntax errors, decoded all 20 current
R1 Markdown files as valid UTF-8 without replacement characters, and confirmed 4,000 retained
draws for each of the 17 quantities in every uncertainty case. A separate read-only review of
the revised scientific drafts found no material arithmetic inconsistency; its caption and
execution-status qualifications were incorporated.

## Remaining before manuscript incorporation

1. Reconcile MFC calibration/error assumptions and main-text F = 5.722 versus supplementary
   F = 10 sL/min before promoting a new uncertainty archive.
2. Select the actual statistical-band implementation and use its matching caption. The current
   R1 plotting code was inspected, not rewritten during this draft integration.
3. Incorporate accepted Word changes, then synchronize abstract, conclusions, SM and references.
4. Finalize title, novelty comparison, author contributions and submission-system metadata.
5. Prepare the response letter with actual completed changes and final page/line references.

Unknown installed-probe bias, flow distribution and total assembly storage remain limitations;
none has been converted into an experimentally measured correction by these calculations.
