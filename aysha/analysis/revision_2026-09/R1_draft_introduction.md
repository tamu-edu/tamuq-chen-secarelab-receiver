# R1 Introduction, abstract and title (E1/E2, R2-14)

**Baseline:** `R0 manuscript_v10.docx`. Keep the introduction's literature sequence and citations. These are local changes, not two replacement paragraphs. Verify references and final title against the Word/EndNote record.

1. **Title:** the current “Outlet temperature validation cannot detect structural errors in volumetric solar receiver models” is 12 words but categorical. Suggested minimal edit: **“Assessing outlet temperature validation in a volumetric solar receiver”** (9 words). Choose the final title with the authors; synchronize it in the SM and response letter. This is a proposed edit, not a title already changed.

2. **Channel-scale literature paragraph beginning “The channel-scale physics has been analysed”.** Keep the cited studies [19–23]. Replace only the final sentence beginning “These assumptions can therefore be checked” with: “The applicability of those assumptions to an irradiated, installed receiver should be tested using measurements at several positions and flow rates.”

3. **Paragraph beginning “None of the experimental or computational studies we reviewed”.** Replace its first sentence with: “The experimental studies discussed above emphasize absorber design and steady performance [5–12], while the cited receiver models [13–18] often rely on limited temperature observations for calibration or assessment. Here, spatial and transient measurements allow us to test the sensitivity of effective parameters to the chosen observations and reduction assumptions.” This compares the actual cited groups without claiming priority for transient measurements or direct, assumption-free parameter determination. Keep the specific Capuano et al. comparison that follows; avoid implying that the cited models have been proved structurally wrong by their outlet discrepancy alone.

   [KK Note: changed it but differently]

3a. **R1-4, paragraph beginning “None of the experimental or computational studies we reviewed”.** After its final Capuano et al. sentence and before “First, this work provides”, add these two sentences to the same paragraph:

   > Lin et al. [new reference] tested PV tilt predictions against PVLib simulations across climate zones, illustrating the broader need to assess model performance under varied conditions.

   This is a brief methodological parallel, not evidence about receiver heat-transfer closures. Add the reference through EndNote and update numbering. **Reviewer note:** R1-4.
4. **Next paragraph beginning “First, this work provides”.** Keep the dataset, section map, reference-temperature sensitivity and distinction between observation and model. Replace the three-sentence claim beginning “Instead of fitting a coefficient's value” through “independent of the coefficient value” with:

   > We compare the flow trend of a profile-inferred transfer-unit index with the inverse-flow reference for a fixed integrated conductance in a single stream, and test finite families of shared conductance profiles directly against the outlet measurements. Both comparisons depend on the stated wall reconstruction and measurement assumptions (sections 4.2 and 5.2).

   Replace the final clause “a uniform-temperature or uniform-flux coefficient evaluated on the fixed channel geometry cannot reproduce its flow response at any calibration” with “the tested fixed-conductance profile families leave flow-ordered residuals under the baseline reconstruction.” Retain the rest of the paragraph unless proofreading requires a small grammar change.

   [KK Note: changed it but differently]

5. **At the end of that paragraph, before “Experiment”,** add one focused novelty sentence:

   > The new contribution is a quantitative assessment of how spatial sampling, transient fit choices and wall reconstruction affect effective parameter identification and tests of reduced-order closures across three irradiance levels and several flows.

   This is the manuscript's *specific* contribution relative to the already cited design, steady-performance and modelling studies. Avoid a general literature inventory or claims that none of the earlier studies measured transients. The 2026 Solar Energy papers noted for the reviewer response should be checked against their actual methods and cited only where relevant; do not make a novelty priority claim without that comparison.

6. **Abstract:** use the sentence-level edit map at the end of `R1_draft_5_2.md`. Keep the experimental setup and primary observations.

**Response-letter position:** The Introduction now identifies the combination of spatial and transient sensitivity tests as the contribution relative to the cited steady-design and modelling literature. The title and scope statements have been narrowed. For R1-4, cite Lin et al. in the Introduction as a distinct example of evaluating a PVLib-trained model across held-out locations and climate regimes. Explain that its reference target is PVLib-generated optimal tilt, whereas this study evaluates measured receiver temperatures across flows and irradiance levels. Do not present it as validation of a receiver heat-transfer closure.
