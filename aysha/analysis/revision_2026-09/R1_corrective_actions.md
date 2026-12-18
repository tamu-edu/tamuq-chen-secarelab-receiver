# R1 corrective actions and incorporation status

Updated on 2 December 2026 after five independent analysis tasks and parent review.
Baseline: R0 manuscript_v10.docx, R0 SupplementaryMaterial_v3.docx and the current
R0_review_comments.txt. Older markdown masters are not the submitted baseline.

## Scope and protected files

The author edits the submitted manuscript and supplementary Word documents. This round revises
R1 replacement blocks and analysis notes only. Production receiver_reduction.jl, make_figures.jl,
R1_make_figures.jl, Project.toml, Manifest.toml, outputs/ and figures/ are protected from these
analysis tasks. New calculations write to separate R1 directories.

Original R1 markdown drafts were saved in R1_review_originals_20261202. Concurrent author-side
updates to the figure status, captions and environment note were also preserved there before
integration. The author-reported successful R1 figure rendering remains part of the record;
agent-side render failures do not override it.

Comment IDs: E1-E7 for editor, R1-1 to R1-5 and R2-1 to R2-15 for reviewers.
E3 is IGNORE in the current comments file and remains outside this work.

## Decisions retained

- No new pressure-coupled or flow-distribution mechanism model is required for this round.
  The quantitative multiplier is retained only as a conditional effective-conductance comparison.
- Use fitted-correlation bands rather than per-point bars. Correct covariance-aware bands were
  computed independently; the existing exponent-only shade is not a 95% confidence band.
- Do not overwrite production results with a sensitivity calculation.
- Do not infer missing calibration records, institutional emails or author-contribution roles.

## Principal scientific conclusions of the checks

1. The baseline lower-branch N_prof exponent is reproduced. Across all six wall extrapolations
   it spans +0.319 to +0.343. Linear rear extrapolation is not infeasible: five runs have a second
   positive root. Report branch selection and non-uniqueness.
2. Increasing uniform-h inferred N_prof alone does not reject arbitrary fixed h(z). The archived
   direct fits reject the tested finite profile families under the baseline reconstruction and
   measurement assumptions; they are not an exhaustive theorem about every h(z).
3. Changing steady averaging windows from 60 to 240 s changes the pooled N_prof exponent from
   +0.3425 to +0.3374. A hypothetical log-flow-dependent T3 bias reaches zero grouped exponent at
   an endpoint amplitude of about +/-37.7 K. Local-window stability does not exclude that bias.
4. Cooling windows give matched capacitance point estimates of 262-288 J K^-1. With only three
   cooling runs, the conventional 95% OLS slope interval crosses zero; its reciprocal does not
   yield a finite ordinary confidence interval for capacitance. Monte Carlo measurement intervals
   and estimator sensitivity must be reported separately.
5. The thermocouple tolerance conversion was reversed in the earlier draft: a/sqrt(3) is 15.5%
   larger than a/2. The steady ambient uncertainty was not consistently propagated in the legacy
   code. New uncertainty scenarios are kept separate from that legacy archive.
6. Only E72 exceeds nominal efficiency unity. Storage sign, irradiation/enthalpy boundaries,
   gauge averaging and flow-dependent probe error need explicit qualification. End-window
   temperature slopes do not measure total assembly storage.
7. The gas-referenced radiation-conduction number cannot establish solid radiation dominance.
   Equal flow division is a nominal reporting convention; metering is downstream in suction.

## Independent analysis products

| Task                              | Findings                         | Reproducible calculation      | Separate outputs              |
| --------------------------------- | -------------------------------- | ----------------------------- | ----------------------------- |
| Scope and wall roots              | R1_scope_findings.md             | R1_scope_check.jl             | R1_scope_outputs/             |
| Uncertainty formulation           | R1_uncertainty_findings.md       | R1_uncertainty_check.jl       | R1_uncertainty_outputs/       |
| Energy, windows and outlet bias   | R1_thermal_findings.md           | R1_thermal_check.jl           | R1_thermal_outputs/           |
| Cooling identification            | R1_cooling_findings.md           | R1_cooling_check.jl           | R1_cooling_outputs/           |
| Regression covariance and figures | R1_figure_statistics_findings.md | R1_figure_statistics_check.jl | R1_figure_statistics_outputs/ |

Each findings file records actual execution and assumptions. Smoke results, if any, are not
production samples. The production MFC model is held fixed in uncertainty scenarios; main text
uses air-equivalent full scale 5.722 sL/min while supplementary S2 gives F = 10 sL/min. Reconcile
the documentation with instrument records before promoting updated uncertainty intervals.

The uncertainty comparison completed four cases of 4,000 draws (seed 20260902; MFC rho = 1),
including normal/rectangular calibration distributions and legacy/consistent ambient paths.
The rectangular/consistent-ambient N_prof exponent has MC mean 0.34082 and SD 0.00326,
compared with legacy 0.34077 and 0.00309. Its regression SE remains approximately 0.040.
These are conditional sensitivity results under the retained MFC model, not a completed
replacement of the production uncertainty archive or a bound on installed-probe bias.

## Manuscript edit maps and status

On 15 December 2026, all nine `R1_draft_*.md` files were recast as local edit maps against
`R0 manuscript_v10.docx` (and the identified SM S2/S4 passages). Each gives the opening sentence
of the paragraph to edit and separates retained text from insertions, short replacements and
response-letter positions. These maps do not indicate that the submitted Word files were edited.
The longer numerical findings remain in the separate `R1_*_findings.md` files.

| Draft                          | Purpose                                                                | Incorporation status                                                                                                                                                                                          |
| ------------------------------ | ---------------------------------------------------------------------- |:------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| R1_draft_3_1_renom.md          | Nominal flow, downstream metering and temperature-only NTU identity    | Local edits in sections 2.1, 2.2, 3.1<br/> [KK: adopted modified versions of the recommendations and added some responses]                                                                                    |
| R1_draft_3_4_tolerance.md      | Justified rectangular calibration model and separate drift             | Local edits in 3.4 and SM S2; numerical promotion conditional on MFC reconciliation<br/>[KK: from the suggestions I adopted all but ignored #2]                                                               |
| R1_table_probe_error_budget.md | Calibration versus installation effects and ambient implementation gap | Revised<br/>[KK: the table is added in SM S2 but not the paragraph since it was too much]                                                                                                                     |
| R1_draft_4_2_scope.md          | NTU applicability, limited closure rejection and multiple roots        | Local edits in 3.1 [KK: OK], 4.2 [KK: OK but with modified suggestions] and SM S4 [KK: OK] [KK Note: the revisions do not seem to respond directly to R2-8 and R1-2, we will need to work on those responses] |
| R1_participation_bound.md      | Conditional amplification, not measured participation fraction         | Revised [KK not adopted]                                                                                                                                                                                      |
| R1_draft_4_4_cooling_n.md      | Finite-sample, window and estimator limitations                        | Sentence changes and one addition in 4.4<br/>[KK Note: I did not follow the suggested modifcations because they appear complex. I used my own version]                                                        |
| R1_draft_4_6.md                | Energy boundary, drift and common measurement uncertainty              | Local edits and two additions in 4.6; Table 2 note<br/>[KK Note: after a few revisions the changes have adopted]                                                                                              |
| R1_draft_4_7.md                | Pressure accuracy, tap boundary and discrimination limits              | Local edits in 2.2, 4.7 and 5.3<br/>[KK note: adapted all the suggestions but with my own revisions]                                                                                                          |
| R1_draft_5_2.md                | Observations, conditional tests and candidate mechanisms               | Paragraph-specific claim edits in 4.3, 5.2–5.4, abstract and conclusions                                                                                                                                      |
| R1_draft_introduction.md       | Title, novelty and limited literature comparison                       | Sentence-level edits in title, Introduction and abstract pointer<br/>[KK some edits but most based on other mds]                                                                                              |
| R1_draft_model_implications.md | Connection to numerical-model development and identification           | One proposed paragraph after section 5.1<br/>[adopted]                                                                                                                                                        |
| R1_figure_changes.md           | Existing code status and covariance-band requirement                   | Revised; code promotion pending                                                                                                                                                                               |
| R1_figure_captions.md          | Submitted numbering and alternative band descriptions                  | Revised; match the actual selected shade                                                                                                                                                                      |
| R1_v10_corrections.md          | Cross-document numerical and interpretation corrections                | Revised                                                                                                                                                                                                       |

The legacy R1_participation_bound.csv retains phi column names for provenance. They do not
represent physically measured fractions; the corresponding markdown defines their assumptions.

## Point by point coverage

| Comment | Action or source                                                    | Remaining requirement                                                      |
| ------- | ------------------------------------------------------------------- | -------------------------------------------------------------------------- |
| E1      | Less categorical title, preferably <=15 words                       | Author title selection and SM synchronization                              |
| E2      | Distinguish novelty from earlier receiver and monolith measurements | Focused literature verification and introduction paragraph                 |
| E3      | IGNORE in source comments                                           | None in this work                                                          |
| E4      | R1_v10_corrections.md and all replacement blocks                    | Full Word proofreading after incorporation                                 |
| E5      | R1_figure_changes.md and R1_figure_captions.md                      | Statistical shade selection/implementation and final-size inspection       |
| E6      | Two authors but multiple affiliations                               | Confirm actual contributions; retain author list/order                     |
| E7      | Compare manuscript author metadata with submission system           | Author verification and available institutional emails                     |
| R1-1    | Scope, conditional amplification, pressure and mechanism drafts     | Incorporate evidence tiers and measurement limits                          |
| R1-2    | R1_draft_4_2_scope.md and section 5.2                               | Mirror scope in abstract and conclusions                                   |
| R1-3    | Thermal checks and R1_draft_4_6.md                                  | Incorporate energy balance and bias/window sensitivities                   |
| R1-4    | Suggested PV/PVLib study considered previously as broad context     | Decide a relevant citation or reasoned response; verify current literature |
| R1-5    | R1_draft_3_4_tolerance.md and uncertainty checks                    | Report actual assumed distribution and scenario results                    |
| R2-1    | Reordered scientific argument and corrections                       | Final manuscript organization and proofreading                             |
| R2-2    | R1_draft_5_2.md                                                     | Keep mechanism attribution conditional everywhere                          |
| R2-3    | R1_draft_4_4_cooling_n.md                                           | Distinguish uncertainty types and identification assumptions               |
| R2-4    | R1_participation_bound.md plus T3 sensitivity                       | State no mechanism model solved; do not claim unique mechanism             |
| R2-5    | R1_draft_3_1_renom.md                                               | Nominal versus local Reynolds numbers and unmeasured split                 |
| R2-6    | R1_draft_4_6.md                                                     | Consistent system boundary and alternative-input spans                     |
| R2-7    | Probe table and uncertainty checks                                  | Unmeasured installation effects remain limitations                         |
| R2-8    | Scope draft and multiple-root check                                 | Explicit reduction assumptions and branch choice                           |
| R2-9    | R1_draft_model_implications.md                                      | Incorporate model/validation target mapping                                |
| R2-10   | R1_v10_corrections.md                                               | Full reference audit in EndNote/Word                                       |
| R2-11   | Covariance tables, figure plan and captions                         | Correct or relabel shade; do not infer missing pointwise bars              |
| R2-12   | R1_draft_4_7.md                                                     | Accuracy versus resolution and measurement boundary                        |
| R2-13   | Revised interpretation blocks                                       | Integrate discussion without repeating claims                              |
| R2-14   | Less categorical title                                              | Author selection                                                           |
| R2-15   | Summary of linked scientific revisions                              | Final response after incorporation                                         |

## Author side integration order

1. Review the corrected scope and measurement limitations before accepting replacement text.
2. Reconcile the MFC specification and choose which uncertainty scenario to incorporate.
3. Apply the paragraph-specific edits in the nine R1 drafts to the submitted Word manuscript,
   then make only the mapped SM S2/S4, Table 2, abstract and conclusion changes. Reconcile
   the MFC documentation before promoting revised uncertainty values.
4. Correct or explicitly relabel the figure shade, finalize captions and check publication-size layout.
5. Finalize title, novelty, references, contributions and submission metadata.
6. Prepare response blocks using the reviewer's exact comment, actual change and final page/line
   location. Distinguish revisions completed in Word from analyses supplied for author review.
7. Assemble clean and marked manuscripts using the journal's current submission requirements.
   Example files guide layout; they do not prove that only changed pages are accepted.

## Environment and reproducibility

The original source environment produced weak-dependency lookup errors in this agent context.
R1_prepare_validation_env.jl creates a separate metadata-restored copy without resolving packages
or changing pinned UUIDs, versions or git-tree hashes. Its note lists the three repaired metadata
owners. Production Project.toml and Manifest.toml remain untouched.

Some independent checks run with the original project; others use the isolated copy. The author
also reported successful figure execution without repairing the original manifest. Preserve these
context-specific observations. Do not equate any single import/render failure with universal
inability to reproduce, and do not claim that Pkg.resolve measures runtime.

## Completion rule

These files are draft text and analysis evidence, not a resubmitted manuscript or a finished
response letter. Page references and statements of completed manuscript changes are assigned only
after the author incorporates the accepted revisions. Unmeasured flow distribution, installed-probe
bias and total storage must remain explicit limits rather than corrected quantities.
