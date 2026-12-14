# R1 corrections and qualifications for the submitted version

Revised after the independent checks on 2 December 2026.
Baseline: R0 manuscript_v10.docx and R0 SupplementaryMaterial_v3.docx.
No correction below has been applied to those Word documents.

## F1 Pooled and grouped Nusselt correlations

The section 4.2 display combines the pooled prefactor 3.14e-4 and R^2 = 0.968 with grouped
exponent 1.472. The archived pooled exponent is 1.4444975. If retaining the pooled display:

    Nu_app = (3.14 +/-0.11)e-4 Re_nom^1.444, R^2 = 0.968, n = 15.

The grouped fit has common exponent 1.4723720, regression SE 0.0114, separate irradiance
prefactors and R^2 = 0.9993. Both fits may be reported; label their bases and uncertainty terms.
Source: outputs/results.json, nusselt; independently reproduced in the statistics check.

## F2 Song comparison and reference-temperature cases

The grouped exponent 1.472 is not erroneous merely because Table 5 quotes pooled 1.444 for its
adopted reference. Name the basis explicitly; do not force every section to quote one number.

Figure 7a now includes all six cases in the R1 script. Table 5 has six reference-temperature
definitions, rather than five solid probes. Align the caption and terminology accordingly.

## F3 Abstract and conclusions

The phrase Heat exchange is limited at assembly rather with is incomplete. Its replacement
must also avoid treating an apparent coefficient as proof of the limiting physical resistance.
A defensible description is:

> The apparent assembly Nusselt number lies well below the fully developed square-duct reference, while the effective capacitance point estimate exceeds that of the bare monolith; both quantities depend on temperature representation and identification assumptions.

The sentence connecting reference-temperature sensitivity to efficiency conflates identified
coefficients with irradiance normalization. State the coefficient-identification sensitivity
separately from energy accounting.

Remove or qualify universal fixed-h(z) rejection, the list of four definitively excluded local
repairs, unsupported attribution to maldistribution and the assertion that all temperature-based
conclusions are unaffected by the energy discrepancy. Use the revised section 4.2 and 5.2 drafts.

State capacitance as a conditional effective point estimate, not a statistically established
partition of thermal mass. The selected 269-298 range is estimator sensitivity, not its uncertainty.
Add the missing final period to the abstract.

## F4 Closed and remaining editorial items

The repository placeholder is absent from the submitted version. Repository visibility has not
been reverified by this local revision.

The older proofreading list is a search aid, not a complete audit. Submitted-version defects
include Base on, rather with, was not unquantified, for repeatability check, and the missing verb
in and ours apparent and wall-referenced. Correct grammar while preserving scientific limits.

The submitted Fend COMSOL reference already prints COMSOL Conference2011. Improve spacing and
bibliographic completeness, but do not claim no visible year without checking the EndNote record.

## F5 Radiation conduction interpretation

The code computes 4 sigma T_w^3 D_h / k_air(T_w), a comparison with gas conduction. It cannot
establish dominance of radiation over solid conduction or lateral stabilization by radiation.
Changing the denominator to a selected solid conductivity defines a different comparison; it
does not establish a complete effective axial/radial transport model. Remove the unsupported
physical attribution and imposed-flux exclusion based on it. This is a required interpretation
correction, not an optional choice between equally supported causal claims.

## F6 Environment evidence and reproducibility

Preserve the author-side report that R1_make_figures.jl executed successfully on a networked
machine without manifest repair. Do not claim that the shipped manifest universally prevents
execution or that missing optional packages alone make a manifest invalid.

In this separate agent runtime, the original project reproduced weak-dependency lookup errors
during imports. R1_prepare_validation_env.jl derived an isolated R1_validation_environment by
replacing ambiguous array-form weak dependencies with explicit UUID metadata for ADTypes,
ConstructionBase and Optim, read from matching installed package sources. All pinned UUIDs,
versions and git-tree hashes were verified unchanged. No resolution, installation or production
Project/Manifest write occurred. Original reduction include and the numerical checks passed
in that isolated context.

These observations concern different runtime paths. Do not attribute a weak-dependency lookup
failure solely to network absence without demonstrating that causal connection. Python/Conda
initialization and depot permissions are separate possible execution requirements.

The production manifest still has no project_hash. Pkg.resolve() may rewrite package selections
and is not a read-only check, proof of the present pins, runtime measurement or figure test.
R1_fix_manifest.jl was not executed in this revision. Do not require author-side environment
repair when the reported workflow already runs.

## F7 Wall reconstruction and multiple roots

Replace the exit-wall-based infeasible rule in the interpretation and SM S4. The exact ODE check
finds lower-branch solutions for all six reconstructions and a second branch for five
linear-rear cases. Pooled lower-branch exponents span +0.319 to +0.343. The old 0.012 sensitivity
statement does not cover the restored cases. See R1_scope_findings.md.

## F8 Energy and uncertainty consistency

- Only E72 exceeds nominal efficiency unity; E73 is 0.985.
- Report storage sign and the physical energy boundary explicitly.
- A uniform T3 correction is not a test of a flow-dependent bias.
- Thermocouple a/sqrt(3) is larger than a/2, not smaller.
- Propagate the averaged ambient reference consistently in the corrected sensitivity analysis.
- Reconcile main-text/code MFC full scale 5.722 sL/min with supplementary equation F = 10 sL/min.
- Do not silently replace archived outputs with new sensitivity scenarios or call them verified
  calibration corrections.

## Sources for incorporation

R1_scope_findings.md, R1_uncertainty_findings.md, R1_cooling_findings.md,
R1_thermal_findings.md and R1_figure_statistics_findings.md record the numerical basis and
execution qualifications. Apply the corresponding R1_draft_* blocks after checking these
sources and updating cross-references in the author-edited Word documents.
