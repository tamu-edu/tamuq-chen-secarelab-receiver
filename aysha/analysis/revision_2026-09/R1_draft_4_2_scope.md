# R1-4.2: scope of transfer-unit comparison (R1-2, R2-8)

**Baseline:** `R0 manuscript_v10.docx`; SM `R0 SupplementaryMaterial_v3.docx`. Keep the equations, Figure 5 and observed trends. The changes distinguish an algebraic reference from what the profile inversion and direct fits establish.

1. **Section 3.1, paragraph beginning “Base on the aforementioned analysis”.** Correct “Base” to “Based”. In its first qualification, add after the statement about the fixed-temperature-wall identity: “It is therefore an apparent temperature-based index for this nonisothermal receiver.” Retain the subsequent wall-profile and inversion descriptions.[KK: OK]

2. **<mark>Section</mark> 4.2, paragraph beginning “As shown in section 3.1”.** Retain the inversion procedure, displayed fitted result and 1.4–8.7% comparison. Replace only the passage beginning “Of the six plausible extrapolations considered” through the end of that paragraph with:

   > ~~All six front/rear extrapolation combinations yield positive solutions for the 15 runs on the lower branch. The pooled exponent spans +0.319 to +0.343 across these reconstructions. Linear rear extrapolation also yields a second positive solution in five runs, so the chosen lower branch must be stated; an exit wall cooler than the outlet gas does not by itself make a profile infeasible, since the gas may cool downstream. The unmeasured radial field and installed-probe bias are not covered by this range (SM S4).~~
   >
   > [KK replaced it with this:
   >
   > To address this gap and estimate the transfer quantity across the full receiver length, three plausible extrapolation schemes for the front/rear remaining lengths are selected: constant temperature (zero temperature gradient), half the gradient of the two nearest thermocouples, and the full gradient of the two nearest thermocouples (linear). All six front/rear extrapolation combinations (see detailed analysis in SM S4), yield positive solutions for the 15 runs on the lower branch. The pooled exponent spans +0.319 to +0.343 across these reconstructions. Linear rear extrapolation also yields a second positive solution in five runs, that is also a plausible scenario when an exit wall is cooler than the outlet gas since the gas may cool downstream. The unmeasured radial field and installed-probe bias are not covered by this range]

3. **Section 4.2, paragraphs beginning “The transfer-unit count increases with flow” and “with no adjustable constant”.** Retain the displayed integral and the fixed-conductance derivation, but change the paragraph's opening to “The transfer-unit count inferred with a uniform coefficient increases with flow, whereas a single-stream closure with a fixed integrated conductance predicts an inverse-flow reference trend.” Replace the categorical passage beginning “The measured exponent is +0.341” through the paragraph's end with:

   > The baseline uniform-coefficient inversion gives +0.341, of opposite sign to the approximately −1 reference. This fitted scalar is conditional on the reconstructed wall profile and inversion branch; ~~it is not an independent measurement of the integral of an arbitrary h(z).~~ Accordingly, this exponent by itself does not exclude every fixed spatial h(z). Direct fits of the particular shared h(z) and Nu(z) profile families are examined in section 5.2. A uniform ±25 K outlet offset preserves the fitted sign ~~but does not bound a flow-dependent probe error.~~[KK as explained before in the style writelikekk, I don't like negative or contradicting secondary sentences. I adopted most of the text in this format: 
   >
   > The baseline uniform-coefficient inversion gives
   > +0.341, of opposite sign to the approximately −1 reference. This fitted scalar
   > is conditional on the reconstructed wall profile and inversion branch.
   > Accordingly, this exponent by itself does not exclude every fixed spatial h(z).
   > Direct fits of the particular shared h(z) and Nu(z) profile families are
   > examined in section 5.2. A uniform ±25 K outlet offset preserves the fitted
   > sign but cannot eliminate the possibility of a flow-dependent probe error.]

   The exact inverse-flow result concerns a fixed conductance integral under the stated single-stream assumptions. Distinguish that mathematical statement from the empirical inference based on the uniform-coefficient inversion. Do not extend the conclusion to Reynolds-dependent h, unconstrained spatial profiles, multi-stream transport or all continuum models.

4. **SM S4, first paragraph beginning “The length-averaged wall temperature”.** Replace only the sentences beginning “Four admissible extrapolation combinations” through “can produce” with:

   > All six front/rear extrapolation combinations have positive lower-branch solutions for all 15 runs. The lower-branch pooled exponent spans +0.319 to +0.343; for the two linear-rear cases, five runs also have a second positive root in the numerical scan (E71, E75, E76, E80 and E81). We select the lower branch for comparison. An exit wall below the measured outlet temperature can cause downstream gas cooling and is not, on its own, an infeasibility test.

   Replace the old 0.012 sensitivity claim wherever repeated. The root count is from a finite scan (`R1_scope_findings.md`), not an analytic proof that no other roots exist. The production inversion and archived shared-profile fits were not rerun for all six profiles.

   [KK didn't replace this need to rerun at the end]

5. **Abstract, introduction and conclusions:** apply the small corresponding claim edits mapped in `R1_draft_introduction.md` and `R1_draft_5_2.md`; remove “any h(z)” and universal falsification wording, while retaining the observed sign comparison.

   [KK didn't replace this need to rerun at the end]

**Response-letter position:** The −1 result is a reference for fixed integrated conductance in a single stream. We now state the additional assumptions behind the inferred +0.341 and restrict the direct rejection to the finite profile families actually fitted. We also correct the wall reconstruction and disclose multiple roots.
