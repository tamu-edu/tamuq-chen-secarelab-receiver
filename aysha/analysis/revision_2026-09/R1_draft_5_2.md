# R1-5.2: scope of the fitted response and candidate mechanisms

**Baseline:** `R0 manuscript_v10.docx`. This is a sentence-level edit map, not a replacement section. Keep the existing literature, equations, numerical residuals and three tested profile families. The table below assigns each edit to specific reviewer comments so the same manuscript change can be cited in more than one point-by-point response. A quantitative flow-distribution model has **not** been solved; the T3-bias sensitivity tests an alternative explanation, not either mechanism.

## Manuscript edits

1. **Section 4.3, paragraph beginning “Local thermal non-equilibrium is built”.** Replace only “Read directly, both indicate a participating gas–solid contact that increases with flow” with “Taken together, these trends indicate a flow-dependent apparent assembly response”. Retain the pointer to section 5.2. This removes an unmeasured participation claim.

   **Reviewer note:** R1-1; R2-2, R2-13.

2. **Section 5.2, paragraph beginning “In the reviewed studies”.** Keep its examples and displayed equation. Replace “Every such model ultimately reduces to the single-stream form” with “For the present comparison, consider a single-stream form with conductance fixed in axial position”. This introduces the tested reference without attributing it to every cited model.

   **Reviewer note:** R1-2; R2-8.

3. **Next paragraph beginning “Section 4.2 establishes”.** Its two sentences contain the unsupported claim that four local repairs have been excluded. Replace those two sentences only with:

   > Section 4.2 compares the profile-inferred +0.341 exponent with the inverse-flow reference for fixed integrated conductance in one stream. The large axial gas Péclet number and small web Biot number are local scale checks; the reported radiation–conduction number uses gas conductivity and does not establish radiation-dominated transport through the solid. The shared-profile fits below test particular closures against the observed outlet response.

   The developing-flow upper-bound assertion and the universal solid-side and imposed-flux exclusions should not be carried over.

   [KK, modified the manuscript as:

   Earlier, Section 4.2 compares the profile-inferred +0.341 exponent with the inverse-flow
   reference for fixed integrated conductance  in one stream. To explore further this behavior, four local repairs were tested: a developing-flow correlation {Cornejo, 2020
   #6985;Shah, 1978 #7019} scales h no faster than  and worsens the disagreement; solid-side resistance is ruled out by Bi ≤ 3.4×10⁻⁵ and the axial gas conduction by  ≥ 1481; and a uniform imposed flux is also rejected because an  of 1.53 to 5.57 means the solid redistributes absorbed energy axially by radiation {Mendes, 2014 #6993;Moro Filho, 2020
   #6989;Hayes, 2021 #6991}.]

   **Reviewer note:** R1-2; R2-8, R2-13.

4. **Paragraph beginning “Reynolds exponents above unity”.** Retain Song et al., its distinct coefficient definition, the explicitly grouped 1.472 exponent and the cited comparison. Replace only “its gap from the laminar channel value reflects how little of the structure participates” with “its gap from the laminar channel reference characterizes an apparent assembly-scale response”.

   **Reviewer note:** R2-2, R2-13.

5. **Paragraph beginning “The transfer-unit solution of section 4.2 assumes”.** Retain the three fitted families, the residual correlation and flow ordering, and the SM S4 citation. Replace “None reproduces the fifteen measured outlet temperatures” with “The tested profiles leave substantial outlet residuals under the baseline wall reconstruction”. In the sentence beginning “A fixed conductance over-predicts”, remove only “a trend the ±25 K outlet-bias band cannot absorb”; keep the observed residual ordering and fit-details citation. In the final sentence remove “bounded” from “bounded but unmeasured wall extrapolations”, and replace “neither limitation affects the sign or flow ordering of the residual” with “the inference is conditional on the fitted families, reconstructed wall field and installed outlet-temperature measurement”. Do not infer an exhaustive result for arbitrary h(z).

   **Reviewer note:** R1-2; R2-8, R2-13.

6. **Next paragraph beginning “Read directly, the measurement indicates”.** Replace the first sentence with “The fitted indices indicate a flow-dependent apparent assembly response.” Keep the two stated confounders. Append:

   > As a sensitivity, a hypothetical flow-correlated T3 bias with opposite ±25 K endpoint shifts reduces the grouped transfer-unit exponent from +0.356 to +0.116; endpoint shifts of about ±37.7 K remove that grouped trend. These are imposed scenarios, not measured probe errors.

   This qualifies the uniform-offset check in section 4.2. It does not quantify channel redistribution or bypass.

   **Reviewer note:** R1-1; R2-2, R2-4 (partial), R2-13.

7. **Paragraph beginning “Physically, a single-stream model cannot represent”.** Keep its two candidate mechanisms and relevant citation, but change the causal claims in place:

   - Replace “Two mechanisms can produce a transfer-unit count that rises with flow” with “Two candidate flow mechanisms could contribute to this response”.
   - Recast “hot core channels choke ... the participating fraction grows, predicting ... as observed” as “hotter core channels could carry less flow than cooler perimeter channels at common pressure drop, as a possible application of the coupling reported in [9]; their split and its dependence on metered flow were not measured”. Keep the Wang et al. citation as precedent, not validation of this mechanism.
   - Recast “a leakage path ... whose share falls as flow rises ... gives the same sign” as “a peripheral clearance path could bypass some channels and change the mixed outlet temperature; its share and flow dependence were not measured”.
   - Retain the distinction between an internal split and bypass, but replace “The two cannot be distinguished from temperature data alone” with “The installed temperature and pressure measurements do not distinguish these two flow paths (section 4.7)”.

   **Reviewer note:** R1-1; R2-2, R2-4 (partial), R2-12 (pressure interpretation).

8. **Paragraph beginning “The first mechanism is related”.** Delete this single paragraph. It assigns a stable-regime mechanism and radiation-driven stabilization to this receiver without measuring the channel flows or solid radiation–conduction balance. This is the one full-paragraph deletion needed for scientific consistency.

   **Reviewer note:** R1-1; R2-2, R2-13.

   [KK No deletion, I like that it is referencing literature to support observations even if this work cannot discriminate]

9. **Paragraph beginning “A more promising remedy”.** Change its opening to “One modelling option is a multi-stream or distributed formulation with a pressure-coupled flow split”. Keep the cited model examples. Qualify “A flow-dependent split needs an inertial contribution or a path-to-path viscosity difference” as “In the cited parallel-path models, inertial resistance or path-to-path viscosity differences can make the split flow-dependent”; retain the isothermal Darcy example under its stated common-viscosity assumption. Replace only the passage from “The data therefore rule out” to the paragraph end with:

   > The tested fixed-conductance profile families leave flow-ordered residuals under the baseline reconstruction. The cited continuum results retain their stated uniform-flow or static-gas conditions; the present measurements do not identify the actual flow distribution in this receiver.

   **Reviewer note:** R1-2; R2-4 (partial), R2-9 (model option), R2-13.

   [KK No, I don't understand why needs to change]

## Linked local corrections

- **SM S7, “What a flow-dependent split requires”.** Retain the cited examples. Change the heading to “Candidate models of flow distribution”. In the second paragraph replace the three sentences beginning “A split that changes with flow rate” through “The direction matches too” with: “In the cited idealized models, inertia or differences among flow paths can make the split flow-dependent under specified assumptions. The present measurements do not establish channel participation or which mechanism, if any, operates here.” In the third paragraph replace its final two generalizing sentences with: “These examples motivate testing additional flow paths and momentum closures; they do not establish the sign or size of a split in this receiver.” Change the first paragraph's “the remedy being” to “represented there by”.
  **Reviewer note:** R1-1; R2-2, R2-4 (partial).
- **Section 5.3:** apply the pressure-measurement edits once, from `R1_draft_4_7.md`.
  **Reviewer note:** R1-1; R2-12 (primary pressure edits in linked draft).
  - **Section 5.4:** replace only item ii) beginning “the unmeasured wall extrapolations” with “the unmeasured front/rear and radial wall fields and branch-dependent profile inversion (SM S4)”; correct “was not unquantified” to “was not quantified”, and name unmeasured flow distribution and flow-dependent outlet bias among the limitations. The underlying wall-root results belong in `R1_draft_4_2_scope.md`.
    **Reviewer note:** R2-8, R2-15 (wall-field and measurement limitations).
- **Abstract:** coordinate with `R1_draft_introduction.md`. Replace only the three sentences beginning “The number of transfer units rises” through the fitted-profile residual claim with: “The profile-inferred transfer-unit count rises with nominal Reynolds number (pooled exponent +0.341 ± 0.040), opposite to the approximately −1 reference for fixed integrated conductance in one stream. Tested shared conductance profiles leave Reynolds-ordered outlet residuals under the adopted wall reconstruction.” Replace “Heat exchange is limited at assembly rather” with “The apparent assembly Nusselt number lies below the laminar duct reference”, and delete “Flow distribution among the channels is the most likely missing element”. Retain the capacitance result with the qualification from `R1_draft_4_4_cooling_n.md`; do not repeat the irradiance edits.
  **Reviewer note:** R1-1, R1-2; R2-2, R2-8.
- **Conclusion “First, heat exchange”:** replace only its categorical opening with “First, the measured temperatures yield an apparent assembly-scale heat-transfer coefficient.” Keep the next sentence's numerical Nusselt comparison. Replace its clause from “and a web Biot number” through “as the limiting step” with “and the small web Biot number constrains through-web resistance under the adopted apparent coefficient”. Retain the inversion and observed temperature-difference results.
  **Reviewer note:** R1-2; R2-13, R2-15.
- **Conclusion “Third, the transfer-unit count”:** replace the whole sentence beginning “The sign disagreement rules out” with “The opposite trends and direct fits expose limitations of the tested fixed-conductance profile families under the adopted reconstruction.” Replace the last sentence beginning “Provided neither the outlet-probe bias” with “The measured response and tested-profile residuals motivate flow redistribution and bypass as candidate explanations; their roles remain unresolved alongside flow-dependent coupling and observation bias.”
  **Reviewer note:** R1-1, R1-2; R2-2, R2-4 (partial), R2-8.
- **Conclusion “Fourth, the data commonly used”:** change “cannot detect such a failure” to “provide weak constraints on internal model structure” and “still be structurally wrong” to “still have incorrect internal predictions”. Retain the reference-choice sensitivity and validation recommendation. The second and final conclusions are handled in the cooling and irradiance drafts.
  **Reviewer note:** R2-13, R2-15.
- **Numerical-model link (R2-9):** apply `R1_draft_model_implications.md` once; do not insert a second modelling roadmap here.
  **Reviewer note:** R2-9, R2-13.

## Comment-to-edit attribution

| Comment | Cite these edits above                                    | Revised locations to name in the response        | What the response can claim                                                                                                                                                                  |
| ------- | --------------------------------------------------------- | ------------------------------------------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| R1-1    | 1, 6–8; SM S7; §5.3, abstract, third conclusion           | §§4.3, 5.2; §4.7 and SM S8 for pressure          | Observations separated from candidate mechanisms; installed pressure does not discriminate them. The T3 scenario tests inference robustness, not flow redistribution.                        |
| R1-2    | 2, 3, 5, 9; abstract, first and third conclusions         | §§4.2, 5.2; SM S4                                | The −1 reference has a specified single-stream, fixed-conductance scope; direct residual tests concern finite fitted profile families.                                                       |
| R2-2    | 1, 4, 6–8; SM S7, abstract, third conclusion              | §§4.3, 5.2; SM S7; abstract and conclusions      | Causal maldistribution claims changed to candidate explanations.                                                                                                                             |
| R2-4    | 6, 7, 9; SM S7, third conclusion                          | §5.2; SM S7                                      | **Partial:** a quantitative *outlet-bias sensitivity* was added, but no flow-split model or measured mechanism was supplied. State this plainly.                                             |
| R2-8    | 2, 3, 5; §5.4, abstract, third conclusion                 | §§3.1, 4.2, 5.2; SM S4                           | Uniform-coefficient inversion, wall reconstruction, lower-root choice, and limits of the NTU comparison are specified. The SM S4 correction must be incorporated before using this response. |
| R2-13   | 1, 3–6, 8, 9; first and fourth conclusions; model link    | §§4.2–4.3, 5.2                                   | Residual ordering, scale checks, and observational sensitivity are interpreted without replacing the results section.                                                                        |
| R2-15   | §5.4, first and fourth conclusions; other targeted drafts | §§3.1, 4.2–4.7, 5.2–5.4 and relevant SM sections | Summarize the linked theoretical, uncertainty and measurement corrections only after they are incorporated.                                                                                  |

R2-5 (nominal equal-flow convention), R2-9 (numerical-model targets), and R2-12 (pressure limitations) have their **primary** edit maps in `R1_draft_3_1_renom.md`, `R1_draft_model_implications.md`, and `R1_draft_4_7.md`. Cite §5.2 only where it carries a matching interpretation; do not claim this draft alone answers those comments.

## Point-by-point response drafts

Use the following after the cited manuscript and SM edits are incorporated. Do not copy one combined section-5.2 answer into multiple reviewer responses.

**R1-1.** We agree that channel redistribution and peripheral bypass were not directly measured. In §§4.3 and 5.2 and SM S7 we now distinguish the observed temperature trends and residuals of the fitted profiles from these candidate mechanisms. Section 4.7 and SM S8 explain why the installed pressure taps and instrument accuracy cannot distinguish the two paths. We also quantify how a hypothetical outlet-probe bias varying with flow changes the inferred transfer-unit trend; this tests the robustness of the inference, not either physical mechanism. We therefore withdraw a unique causal attribution and identify the additional pressure, outlet and spatial measurements required to test the candidates.

**R1-2.** We have restricted the inverse-flow reference in §§4.2 and 5.2 to a single-stream formulation with fixed integrated conductance. The measured-outlet inversion assumes a reconstructed wall profile and a uniform coefficient; its +0.341 exponent is conditional on those choices. We separately report the residuals from the finite shared-conductance and Nusselt-profile families actually fitted (SM S4). The revised claim does not exclude Reynolds-dependent conductances, arbitrary spatial profiles or coupled multi-stream formulations.

**R2-2.** We agree that the measurements do not identify maldistribution as the cause. The abstract, §§4.3 and 5.2, SM S7 and the third conclusion now distinguish the measured flow response from redistribution and bypass as candidate interpretations. The installed temperature and pressure measurements cannot determine their respective flow fractions. We have removed the causal and radiation-stabilization statements that the data do not establish.

**R2-4.** We have narrowed the mechanistic claim in §5.2 and SM S7 and added a quantitative sensitivity of the inferred transfer-unit exponent to a hypothetical flow-correlated outlet-temperature bias. That calculation examines an alternative source of the trend; it is not a quantitative flow-distribution model. We have not fitted a channel/bypass split because neither component flow was measured and the split could not be identified from these temperatures and installed pressure data. We now present the mechanisms as hypotheses and specify the independent measurements needed to test them.

**R2-8.** Sections 3.1 and 4.2 now distinguish the apparent isothermal-wall NTU identity from the profile-based inversion of the gas energy equation. The latter uses the measured axial wall temperatures, stated extrapolations and a uniform coefficient; SM S4 reports the choice of the lower positive root where the inverse has two solutions. Section 5.2 confines the interpretation of the resulting exponent and direct profile fits to their stated single-stream and observation assumptions. These qualifications define the use and limits of the NTU methodology for this receiver.

**R2-13.** We strengthened the interpretation in §§4.2–4.3 and 5.2 while retaining the reported temperature trends and fitted residuals. The text now explains what the scale checks, finite conductance-profile tests and hypothetical outlet-bias sensitivity establish, and distinguishes those results from the candidate physical mechanisms.

**R2-15 (complete after all drafts are incorporated).** We have clarified the scope of the transfer-unit comparison and fitted profile tests (§§4.2 and 5.2), the distinction between observations and proposed flow mechanisms (§5.2 and SM S7), and the pressure, probe, cooling and energy-accounting limitations in their respective sections and supplementary analyses. The abstract and conclusions have been aligned with those qualified findings.
