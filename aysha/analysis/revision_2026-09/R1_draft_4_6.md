# R1-4.6: irradiance and energy accounting (R1-3, R2-6)

**Baselines:** `R0 manuscript_v10.docx`, section 4.6, and `R0 SupplementaryMaterial_v3.docx`, S6. Retain the published radiometric method, nominal flux values, closure ratios, and measured temperatures. Make local edits to distinguish uncertainty in absolute input from uncertainty in temperature/flow measurements and the conditional energy closure.

## Manuscript: section 4.6

1. **Paragraph beginning “Most of the results are temperature-based”.** Replace its first two sentences with:

   > The measured temperature and flow fields, and the effectiveness, profile-inferred transfer units and apparent Nusselt number calculated from them, do not require the numerical value of aperture irradiance. Changing that value alone therefore leaves these reductions unchanged; nominal efficiency and power-normalized quantities do depend on it. Because the delivered input remains important for receiver performance, we compare the nominal radiometric flux map with an apparent energy closure.

   Keep the existing account of the calibrated flux map, its earlier publications, and the three nominal irradiances. Replace the two sentences beginning “The apparent steady energy closure takes” and “Both assumptions are weak” with:

   > The apparent steady energy closure is a model-dependent consistency check: it uses the cooling-derived loss conductance and assumes negligible assembly storage at run end. Neither assumption is verified under irradiation; measured end-window temperature drifts do not determine assembly storage power, and outlet-probe bias enters the calculated gas heat gain.

   After the reported closure-to-radiometric ratios, replace the sentence beginning “The aperture irradiance is therefore not determined” with:

   > The disagreement is a closure residual under the assumed loss and storage treatment, not an uncertainty interval or correction for the radiometric irradiance. The alternative input-power spans are conditional sensitivities; the reported nominal efficiencies use the radiometric input (SM S6).

2. **Immediately after that paragraph**, add this short explanation of the above-unity entry:

   > For E72, the gas heat gain divided by nominal radiometric power over the monolith face is 1.223 (E73: 0.985). This apparent ratio identifies an unresolved system-boundary or measurement discrepancy, not an efficiency above unity. A consistent transient balance includes incident input, gas enthalpy gain, losses and assembly storage over the same boundary; positive storage during warming cannot by itself cause gas output to exceed nominal input.

3. **Paragraph beginning “Closing the residual requires a flow-dependent term”.** Replace its two sentences with:

   > The discrepancy could reflect input-area and spatial-averaging assumptions, uncertain loss or storage, outlet-probe response, or unmeasured flow paths. These data do not isolate one cause; section 5.2 discusses the candidate flow mechanisms. Repeating the steady reduction with 60, 120 and 240 s windows gives pooled profile-transfer exponents of +0.3425, +0.3408 and +0.3374, respectively, although this local stability cannot exclude a flow-dependent probe bias or determine total assembly storage.

4. **Table 2 efficiency note:** define `eta_nom` as gas heat gain divided by nominal radiometric power over the monolith face; identify E72 = 1.223 as an unresolved apparent ratio. Do not say E73 exceeds unity. Apply the corresponding concise conclusion correction in `R1_draft_5_2.md`.

## Supplementary material: S6

1. Replace the opening “The aperture irradiance is determined two ways” with:

   > Nominal aperture irradiance is obtained from the calibrated radiometric flux map. The apparent steady energy closure provides a model-dependent consistency check, not an independent measurement of the same input.

   Keep the published radiometric procedure and nominal flux values intact.

2. In the paragraph beginning “The second is an apparent steady energy closure”, retain its equation and the cooling-versus-irradiation loss caveat. Replace the passage beginning “Neither assumption is safe” through “unknown sign” with:

   > T2 changes by +0.23 to +0.83 K within the final 120 s of the runs, indicating local drift, but these readings do not determine the sign or magnitude of total assembly storage power.

   Replace “which should equal unity if the radiometric flux is correct” after the closure equation with “which would equal unity only if the input, gas enthalpy, loss and storage terms were consistent over the same system boundary”. Retain the three measured closure-to-radiometric ratio ranges.

3. Replace the paragraph beginning “We report both estimates” with:

   > We retain the radiometrically mapped input as the nominal basis and report closure-derived inputs as conditional sensitivities, not measured bounds on true irradiance. E72 alone has an apparent nominal ratio above unity (1.223; E73 is 0.985), revealing an unresolved boundary or measurement discrepancy. Positive storage during warming cannot by itself cause gas heat gain to exceed the nominal input. If illuminated surroundings also transfer heat to the gas, the relevant input boundary extends beyond the monolith face.

4. In the paragraph beginning “One contributor is geometric”, replace that opening with “A possible contributor is the different spatial averaging of the gauge and receiver face.” Keep the areas and Gaussian examples as **illustrative spatial-averaging sensitivities**, not a calibrated correction to the measured map; remove the categorical inference that aperture spillage dominates the 256 kW m^-2 case. In the final paragraph, replace the categorical “Outlet-probe bias alone cannot explain” and “A flow-dependent energy-budget term is required” with:

   > Under the adopted closure, the mean uniform T3 shifts needed to reconcile the three configurations are approximately -75, -125 and +76 K, respectively; no single uniform correction reconciles them. This comparison does not exclude flow-dependent probe bias, storage, boundary mismatch or flow paths, and does not identify a unique cause of the residual.

**Response-letter position:** The temperature/flow reductions do not use absolute irradiance as an input, while irradiance-dependent performance metrics do. We retain the radiometrically mapped values as nominal inputs, explain why the model-dependent closure disagrees, identify the single above-unity apparent ratio and its boundary/storage implications, and report a local steady-window check without claiming a measured uncertainty bound or unique flow mechanism.
