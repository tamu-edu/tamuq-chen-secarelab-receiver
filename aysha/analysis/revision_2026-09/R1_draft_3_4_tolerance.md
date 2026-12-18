# R1-3.4: thermocouple tolerance (R1-5, R2-7)

**Baseline:** `R0 manuscript_v10.docx` and `R0 SupplementaryMaterial_v3.docx`. This is a small correction to the uncertainty assumption, plus a clearly labelled sensitivity result. Do not relabel the archived output intervals as recalculated intervals.

1. **Main text section 3.4, subsection “Instrument (random and calibration) error”, paragraph beginning “For the thermocouples”.** Replace its first sentence, ending “per run”, with:

   > The IEC 60584 class 1 tolerance for type N and K probes, max(1.5 K, 0.004|t|), is a maximum permissible error, not a specified 95% coverage interval. In the absence of an individual calibration distribution, we model its calibration contribution as rectangular over ±a, giving a standard uncertainty a/√3; the sensor-specific draw is shared across runs. A separate 0.5 K per-run drift term is retained.

   Keep the existing property-uncertainty sentence. The previous treatment used a normal standard uncertainty of a/2; the corrected input is 15.5% larger. Do not imply this is the percentage change in final output uncertainty.

2. ~~**Section 3.4, paragraph beginning “The uncertainty of the calculated quantities”.** At the end, add: “For the corrected sensitivity calculation, both ambient probes are perturbed before their mean is formed, and that mean is used consistently wherever the inlet reference enters.” This describes the isolated rerun, not the original archived analysis.~~

3. **SM S2, first paragraph beginning “Random and calibration error is propagated”.** Replace only the sentence that reads the tolerance as a 95% bound and halves it. Use the same rectangular-distribution sentence as edit 1, stating that the shared calibration draw is scaled by the temperature-dependent tolerance. Add one short sentence after it: “The earlier normal a/2 treatment is retained only as a comparison case.” Do not overwrite the remaining error model or the numerical tables until their provenance and MFC full scale agree.

4. **SM S2, controller-model paragraph beginning “The controller model is two-term”.** Reconcile `F = 10 sL min⁻¹` in the displayed equation with main-text/code `F = 5.722 sL min⁻¹` from instrument/calibration records before editing the equation. Until then, explicitly flag the inconsistency; do not silently replace its numerical value or promote new output intervals as final.

5. **In SM S2, after the paragraph beginning “Where a quantity is a fitted slope” and before “Systematic bias in the outlet gas probe”, after the corrected calculation is chosen**, add only this compact numerical comparison:

   > In a separate 4,000-realization sensitivity calculation with the retained MFC model and shared controller errors, the pooled profile-transfer exponent was 0.34082 ± 0.00326 (Monte Carlo standard deviation) for rectangular calibration and consistent ambient propagation, versus 0.34077 ± 0.00309 under the earlier normal/legacy-ambient path. These conditional instrument-error spreads are distinct from the approximately 0.040 regression standard error and do not cover installed-probe bias.

   Source: `R1_uncertainty_findings.md`. The separate rerun's matched-capacitance point estimate and percentile interval should be used only if the MFC documentation is reconciled and the tables are regenerated consistently. No numerical claim of a full revised uncertainty archive is warranted yet.

**Response-letter position:** We acknowledge that a tolerance is not a 95% interval, correct its declared input model, and report a conditional numerical sensitivity. Radiative loading, contact resistance, stem conduction, spatial representativeness and flow-dependent outlet bias remain unmeasured installation effects; the IEC specification does not bound them.
