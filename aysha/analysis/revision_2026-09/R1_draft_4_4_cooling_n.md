# R1-4.4: three cooling runs and effective capacitance (R2-3)

**Baseline:** `R0 manuscript_v10.docx`. Keep Figure 6, Table 4 and the existing point estimates; distinguish measurement propagation, fit uncertainty and estimator choice.

1. **Section 4.4, paragraph beginning “Figure 6 presents the transient analysis”.** After “The three cooling transients”, add “(only three independent cooling runs)”. Keep the eigenvalue plot and matched identification.

2. **Next paragraph beginning “A pooled ε(q) correlation”.** Keep its matched, pooled, joint and heating point estimates. Replace the sentence “The spread, 269 to 298 J K⁻¹ (11%), indicates how well the dataset determines the capacitance” with:

   > The 269–298 J K⁻¹ range across these selected, partly overlapping estimators describes estimator sensitivity, not a confidence interval or independent replication; the cooling-only fit has just one residual degree of freedom.

   After the sentence distinguishing point estimate and Monte Carlo standard deviation, add:

   > For the matched cooling fit, the ordinary least-squares slope is 0.0036304 s⁻¹/(W K⁻¹) (SE 0.0004286). Its conventional two-sided 95% interval with one degree of freedom crosses zero (−0.00181 to 0.00908); reciprocating it does not yield a finite ordinary 95% interval for C_eff. The finite Monte Carlo interval propagates the declared measurement-error model and does not resolve this small-sample limitation.

3. **Paragraph beginning “Whichever estimate is taken”.** Replace only the categorical attribution “roughly five sixths ... is attributable to the holder and insulation” and “The attribution is by subtraction: the absorber's own capacitance is measured and the rest is the remainder” with:

   > The point estimate is consistent with substantial assembly thermal participation beyond the bare monolith, conditional on the cooling model. Subtracting the bare-monolith value does not independently identify which holder, insulation or plenum components participate.

   Later in that paragraph, replace the categorical phrase “most of the responding thermal mass belongs to the surrounding hardware” with “the fitted assembly response is larger than the bare-monolith estimate.” In the next paragraph beginning “Transient behaviour has typically”, replace “attributes the six- to sevenfold excess specifically to holder and insulation” with “suggests a larger effective assembly capacitance than the bare-monolith value under the identification assumptions”.

4. **After the paragraph beginning “Table 4 collects these constants”.** Add a short qualification:

   > Refitting the final 40%, 50% and 60% of the cooling records gives matched C_eff point estimates of 288.1, 275.5 and 261.9 J K⁻¹. These are window sensitivities, not separate experiments. The fit assumes heating-derived effectiveness during cooling, a mean-temperature gas heat capacity and a constant loss conductance over the selected interval.

5. **Abstract and conclusion paragraph beginning “Second, the receiver transient”.** Replace “275 ± 38 J K⁻¹” with “a point estimate of 275.5 J K⁻¹ (conditional Monte Carlo SD about 38 J K⁻¹)”. Remove statistical certainty and material partition claims; see `R1_draft_5_2.md` for conclusion wording. In SM S3, preserve the wider 200–295 J K⁻¹ heating-window and 122 J K⁻¹ all-probe sensitivity rather than presenting the selected 11% spread as total uncertainty.

**Response-letter position:** We retain the informative assembly-scale point estimate but explicitly disclose three-run fit limits, window and probe sensitivity, and the difference between Monte Carlo propagation and finite-sample confidence.
