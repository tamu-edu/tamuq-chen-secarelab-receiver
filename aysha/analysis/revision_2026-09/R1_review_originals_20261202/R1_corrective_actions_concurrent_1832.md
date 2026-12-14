# R1 corrective actions

Baseline for this round is `R0 manuscript_v10.docx` with `R0 SupplementaryMaterial_v3.docx`, the
files submitted to Solar Energy. The markdown masters in this folder stop at the v6 text and are
not the reference for any action below. Source comments are `R0_review_comments.txt`.

## Working rules for this round

1. Every file produced from now on carries the `R1_` prefix.
2. The manuscript and the supplementary material are edited by the author only. Where an action
   requires new wording, a drafted replacement block is supplied as a separate `R1_` file for the
   author to accept, reject or rewrite before pasting.
3. Numbers quoted in any drafted block come from `outputs/results.json` or from a regenerated
   archive, never from the manuscript text.
4. Julia is not installed in the analysis sandbox, so any action marked **rerun** has to be
   executed on the author's machine. Following `JULIA_SCRIPT_STYLE.md` section 10, a rerun writes
   to a temporary output directory first, and only approved products are copied over
   `outputs/` and `figures/`.
5. Comment identifiers used throughout: **E1**–**E7** for the editor, **R1-1**–**R1-5** for
   Reviewer 1, **R2-1**–**R2-15** for Reviewer 2. E3 is marked IGNORE in the source and is not
   actioned.

## Shape of the revision package

Both SEJ examples in this folder define the format, and the package has three parts.

*Response document*, following `SEJ Example Reviewer Responses.pdf`. It opens with the manuscript
reference number and title, then one block per reviewer headed `Responses to Reviewers' Comments -
Reviewer #n`. Each item is `Comment n (Page x):` carrying the reviewer's text verbatim, followed by
`Response:` stating what was changed and on which page of the revised manuscript the change
appears. The example states the page explicitly in every response and uses the phrase "as marked"
to point at the marked copy. Where the example declines a request, it gives the reason, concedes
the point that is correct, and still names a page where a clarification was added. That is the
pattern to follow for any item we do not implement as asked.

*Marked manuscript*, following `SEJ Example Marked Manuscript.pdf`. Only the pages carrying changes
are included, printed with their page numbers, with every changed passage highlighted and labelled
in the margin by reviewer and comment number in the form `Rev. 1 / Com. 2`. This means each action
below must end with a known page in the revised manuscript, and actions answering more than one
comment carry more than one margin label.

*Clean revised manuscript and supplementary*, with changes accepted.

The marked copy is produced after the author's edits are complete, so page numbers are assigned
last. Until then each action records the v10 section it belongs to.

---

## A. Mechanism: established finding against proposed explanation

This is the heaviest item of the round. Five comments ask the same thing from different angles:
**R1-1** (neither mechanism measured, pressure data insufficient, separate findings from
hypotheses, add a quantitative sensitivity analysis or a simplified flow-distribution model),
**R2-2** (maldistribution is an interpretation, not a demonstrated mechanism), **R2-4** (the
mechanism requires more quantitative analysis), **R2-5** (the uniform-flow assumption needs
examination) and **R2-12** (limitations of the installed differential-pressure measurement and
what they imply for the mechanism).

**A1. Report a participating-conductance bound.** *(R1-1, R2-2, R2-4, R2-5)* **Arithmetic on the
archive, no mechanism model, no rerun.** Scope decided by the author: quantify how large a change
in participation the measured exponent demands, without modelling the mechanism that would produce
it. The construction is one line. If only a fraction phi of the fixed-conductance total
participates, then `N = phi(Re) N_fixed(Re)`, and since `N_fixed ∝ Re^-1.000` while the measurement
gives `N_prof ∝ Re^+0.341`, participation must scale as `phi ∝ Re^+1.341`.

Evaluated on the measured envelope, `Re_nom` = 23.2 (E76) to 93.6 (E72), a span of 4.03:

| Basis | Measured exponent | Required `phi` exponent | `phi` rise across the envelope | `phi` at lowest flow |
| --- | --- | --- | --- | --- |
| pooled | +0.3408 +/- 0.0404 | +1.3408 | 6.47x [6.12, 6.85] | <= 0.155 [0.146, 0.163] |
| grouped | +0.3558 +/- 0.0099 | +1.3558 | 6.61x [6.52, 6.70] | <= 0.151 [0.149, 0.153] |

Brackets propagate the regression standard error only. The statement to make in the manuscript is
that reconciling the measurement with a fixed axial conductance requires participation to rise by a
factor of about 6.5 across a fourfold change in flow, so that at the lowest flow no more than about
15% of the fixed-conductance total can be participating. That is a quantitative constraint on any
proposed mechanism, it is bounded by the data rather than by a model, and it is strong enough that
the response can say what any candidate mechanism must deliver. It does not identify the mechanism
and the text must not imply that it does.
Products: `R1_participation_bound.md` (the derivation and the table above, drafted for pasting) and
`R1_participation_bound.csv`. Values verified against `outputs/results.json` key `ntu_profile` and
`outputs/groups.csv`.

**A2. Separate the evidence tiers explicitly in section 5.2.** *(R1-1, R2-2, R2-15)* **Text.**
Section 5.2 currently moves from the measured exponent to the two candidate mechanisms in
continuous prose. Restructure it into three labelled parts: what the measurements establish (the
exponent, its sign, and the four local repairs excluded); what the measurements exclude; and what
remains a proposed explanation with the evidence that would settle it. The existing confounder
paragraph, which already names outlet-probe bias and non-stationarity as alternatives this
campaign cannot bound, moves into the third part rather than sitting after the mechanism
discussion. No new content is required, only ordering and signposting.
Product: `R1_draft_5_2.md`.

**A3. State the uniform-flow assumption as a declared assumption where it is first used.** *(R2-5,
R1-1)* **Text.** The assumption is currently declared in section 3.1 as a parenthetical and argued
against in sections 5.2 and 5.3. Add one sentence at the definition of `Re_nom` naming it as the
assumption under test, and one sentence in section 2.3 noting that the four controllers meter the
total flow only, with no per-channel or per-group measurement available.
Product: `R1_draft_3_1_renom.md`.

**A4. Expand the pressure-drop limitation into its consequence for the mechanism.** *(R2-12,
R1-1)* **Text.** Section 4.7 and SM S8 establish that the installed transducer cannot resolve the
monolith drop and diagnose the zero offset. What is not stated in one place is the consequence
R2-12 asks for: because the taps span monolith plus plumbing and the accuracy floor matches the
whole expected drop, the measurement can neither confirm nor exclude either candidate mechanism,
and it cannot place the absorber on either side of the linear-against-quadratic stability
criterion. Add that as a closing sentence to section 4.7 and cross-reference it from 5.2.
Product: `R1_draft_4_7.md`.

---

## B. Scope of the falsified model class

**B1. Name the excluded model class precisely and bound it.** *(R1-2, R2-8)* **Text.** Reviewer 1
is correct that the `Re^-1` requirement holds for a single-stream formulation whose volumetric
conductance is a fixed function of axial position, and does not by itself exclude formulations with
a Reynolds-dependent coefficient or a coupled transport treatment. The manuscript already states
this in section 4.2, in section 5.2 and in the conclusions, but the statement is distributed. Place
one explicit scope paragraph immediately after the `Re^-1` derivation in section 4.2 giving: the
governing form assumed, the single property of `h(z)` that is falsified (independence of mass
flow), and the three model families that are **not** excluded (flow-dependent correlations,
multi-stream and distributed formulations, and continuum models under metered uniform inflow). The
same paragraph answers R2-8, since the applicability of the transfer-unit reduction is exactly the
question of which formulation it is a reduction of.
Product: `R1_draft_4_2_scope.md`.

**B2. Mirror the scope statement in the abstract and conclusions.** *(R1-2, R2-14)* **Text.** The
v10 abstract reads "any single-stream model with a flow-independent conductance h(z) requires it to
fall as Re-1", which is already correctly scoped. Conclusion paragraph three carries the same
qualifier. Confirm both survive the edits of B1 unchanged and that no looser statement is
reintroduced.

---

## C. Energy closure, efficiency above unity, and irradiance

**C1. Give the physical reading of the closure discrepancy in the main text.** *(R1-3, R2-6)*
**Text.** SM S6 contains the full treatment: the three per-configuration ratios, the sign-varying
T3 shift that would be needed to force closure, the Gardon gauge spatial-averaging factor, and the
statement that the spans are not bounding intervals. Section 4.6 compresses this to the point where
the reviewers read it as unexplained. Lift into section 4.6 the three elements that answer the
question directly: that no uniform outlet-probe offset reconciles the two determinations because
the required shift changes sign between configurations; that the insulation probe rising from 308
to 356 K shows the assembly is not stationary at run end, so a storage term of unknown sign is
omitted; and that the gauge averages over 499 mm² against the receiver's 361 mm² face.
Product: `R1_draft_4_6.md`.

**C2. Label the above-unity efficiency explicitly where it appears.** *(R1-3, R2-6)* **Text.**
Table 2 carries `eta_nom` = 1.223 for E72 and 0.985 for E73. Add a footnote to Table 2 stating that
`eta_nom` is referred to the nominal radiometric irradiance, that values above unity are the
expected consequence of the closure discrepancy quantified in section 4.6 rather than a
measurement of efficiency above unity, and that the efficiency spans of the conclusions are the
quantity to use.

**C3. State whether the closure uncertainty can affect the heat-transfer trends.** *(R1-3)*
**Text, possible rerun.** Reviewer 1 asks specifically whether the same uncertainties could affect
the inferred heat-transfer trends. The answer in the manuscript is that effectiveness, transfer
units, the Nusselt correlation, the inversion criterion, the disequilibrium indices, the eigenvalue
identification and the similarity collapse are ratios of measured temperatures and flows and do not
use the irradiance at all. That sentence exists in SM S6 and should be stated in section 4.6 and
once in the conclusions. The part that is **not** yet answered is whether a flow-dependent
non-stationarity, which the closure residual is consistent with, could also bias the exponent. Two
responses are possible: state it as an unbounded limitation, which section 5.4 already does, or
bound it by rerunning the steady reduction on a shortened and a lengthened steady window and
reporting how far the exponent moves. The second is cheap and would convert a limitation into a
number.
Product if the window test is run: `R1_window_sensitivity.csv`, and a row added to the limitations.

---

## D. Uncertainty and instrumentation

**D1. Justify the 95% coverage reading of the thermocouple tolerance.** *(R1-5, R2-7)* **Text.**
Section 3.4 and SM S2 assert that the IEC 60584 class 1 tolerance is a maximum permissible error
rather than a standard deviation and halve it to a 1-sigma term. The justification to add is the
metrological one: a tolerance class is a conformity limit, so the standard treatment under the GUM,
already cited in the manuscript through Possolo and co-workers, is to assign a distribution
consistent with the limit. State which distribution is assumed (dividing by two corresponds to a
normal assumption with the limit at approximately 2 sigma, whereas a rectangular assumption would
divide by the square root of three), say that the normal assumption was selected as the more
conservative of the two for a calibration offset, and note the effect on the reported intervals is
a factor of 1.15 at most.
Product: `R1_draft_3_4_tolerance.md`.

**D2. Assess the mixed thermocouple configuration as a systematic.** *(R2-7)* **Text, possible new
analysis.** Reviewer 2 is pointing at a real feature: six type N and three type K probes, three
sheathed wall probes in contact with the monolith, two flow-exposed interior probes, one plenum
probe and two ambient probes. The manuscript states that type N and type K carry the same class 1
tolerance, that installation error for the three sheathed wall probes is unquantified, and that
interior probes are radiatively perturbed. It does not collect these into one statement. Add a
short paragraph to section 3.4, or a table to SM S2, listing each probe group, its type, its role,
the error terms propagated for it, and the terms acknowledged but not quantified. This converts a
scattered set of caveats into the comprehensive assessment the comment asks for without new
measurement.
Product: `R1_table_probe_error_budget.md`.

**D3. Address the three cooling transients directly.** *(R2-3)* **Text.** The limitation is stated
in section 4.4 ("both rest on three eigenvalues and hence one degree of freedom") and in section
5.4. What answers the comment is the evidence already in hand that the determination is not fragile
despite n = 3: four independent determinations spanning 269 to 298 J/K, an 11% spread; the joint
fit to all eighteen eigenvalues with sixteen degrees of freedom giving 269 +/- 30 J/K; a per-sensor
eigenvalue spread of 3.7% within each cooling transient; and a T3 band moving the primary value by
1.6%. Assemble these into one paragraph in section 4.4 that states what three transients do and do
not support.
Product: `R1_draft_4_4_cooling_n.md`.

---

## E. Presentation, figures and references

**E1-fig. Remove panel titles and confirm no boxes.** *(E5, R2-11)* **Rerun.** Checked against the
current PNGs: axes are drawn with open spines and legends are unboxed, so the "no boxes" and "no
boxed legends" requirements are already met. Two items are not. Figure 3 carries `456 kW m-2`,
`304 kW m-2` and `256 kW m-2` as panel titles above panels a, b and c, at line 297 of
`make_figures.jl`. The editor asks that figures carry no titles and that the content be described
in the caption, so these three move into the caption keyed to the panel letters. An earlier
version of this item also listed the `epsilon*` string of Figure 5b; that is an in-axes annotation
labelling the shaded crossing band, not a panel title, and it stays. The commented-out
`set_title` calls at lines 391, 431, 502, 519, 527, 555, 606, 623, 666 and 710 confirm the other
panel titles were removed in an earlier round.

**E2-fig. Add uncertainty bars. ESCALATED TO A DECISION, see G6.** *(R2-11, R1-3)* An earlier
version of this item said the Monte Carlo standard deviations were already archived in
`uncertainty.csv` and that the change was a plotting change. That was wrong. `uncertainty.csv`
holds 34 rows covering 17 quantities, all of them aggregate fitted constants (`Nu_a`, `Nu_b`,
`Nu_b_grouped`, `NTU_corr_b`, the four capacitances, the four loss conductances, the three
`eps_star` values and the two `Lam107` coefficients), each in two controller-correlation cases.
There are no per-run standard deviations, and `groups.csv` carries point values only. Per-point
bars therefore require `receiver_reduction.jl` to archive the per-run Monte Carlo spread, which is
a change to the reduction and a full rerun. Options are set out in G6 and in
`R1_figure_changes.md`.

**E3-fig. Correct axis labels and quantity names.** *(E5, R2-11)* **Rerun.** Four specific items:
Figure 4b is labelled `Transfer units, NTU` while the filled symbols are the profile-corrected
`N_prof` and the open symbols the isothermal-wall identity `NTU_app`; the x axes of Figures 4, 5c
and 7a read `Reynolds number, Re` while every statement in the text is about `Re_nom`, and the
distinction is load-bearing for R1-1 and R2-5; Figure 3's y-axis reads `Steady temperature [° C]`
with a stray space inside the unit, and the panel is in degrees Celsius while Table 1 is in kelvin,
which should at least be stated in the caption; Figure 4a's annotation reads
`pooled all together(dashed)` with a missing space.

**E4-fig. Reconcile Figure 7 with Table 5.** *(E5, R2-11)* **Rerun and text.** The Figure 7a legend
carries five solid-reference curves while Table 5 lists six rows, the `wall + interior mean` row
being absent from the figure. Either add the sixth curve or state in the caption that five of the
six rows are plotted and why. Separately, Figure 7b labels its leftmost determination
`cooling 6 probes` at 298 J/K, which is the pooled-effectiveness estimate; the primary
matched-effectiveness value of 275 J/K is not shown. Add it or name the omission in the caption.

**E5-fig. Check font sizes at production scale.** *(E5)* **Rerun.** The figures are 300 dpi PNGs
approximately 2200 px wide. Print each at single-column width and confirm the smallest annotation,
which is the grey in-axes text of Figures 4 and 7, remains legible. Marker sizes and line styles
are already differentiated by both colour and symbol, so the greyscale requirement implied by E5 is
met.

**E6. Reference formatting and bibliographic completeness.** *(R2-10, carried item A3 of
`submission_check_v6.md`)* **EndNote library.** The Fend, Smirnova and Schollgen COMSOL
contribution has no year and no venue in the EndNote record, printing as a citation without a year.
Add 2011 and the venue in the library rather than in the text. Then run a full pass for consistent
journal abbreviation style and complete volume, page and DOI fields across all 53 entries, since
R2-10 asks for all three.

**E7. Proofreading pass.** *(E4, R2-1)* **Text.** Three inputs feed this.
First, the fifteen items in section B of `submission_check_v6.md` were verified present in the v6
markdown masters and need rechecking against v10, since the v7 to v10 editing may have closed some.
Second, defects found in v10 itself and listed in section F below.
Third, the duplications recorded as item A4 of `submission_check_v6.md`: the S2 paragraph beginning
"The recurring output of" appears twice in succession, and the sensor-selection result of 121.6
against 280.6 J/K is stated twice in S3. Both need rechecking against SupplementaryMaterial_v3.

---

## F. Defects found in v10 that no reviewer raised

These were found while reading the submitted files and should be corrected in the same pass, since
the first two would be noticed by a copy editor or by the reviewers at the next round.

**F1. The pooled Nusselt correlation in section 4.2 mixes the two fits.** **Text.** The display
equation reads `Nu_app = (3.14 +/- 0.11)x10^-4 Re_nom^1.472, r2 = 0.968, n = 15`. The archive gives
the pooled fit as prefactor 3.139e-4, exponent 1.4445, r2 = 0.9684, n = 15, and the grouped
common-slope fit as exponent 1.4724 with r2 = 0.9993. The equation therefore carries the pooled
prefactor, pooled r2 and pooled n with the grouped exponent. Table 4 and Table 5 of the same
document still give 1.444 against the 3.14e-4 prefactor, and Figure 4a's annotation is correct, so
the equation contradicts three other places in the same manuscript. Source: `outputs/results.json`,
key `nusselt`.

**F2. The Song comparison quotes the grouped exponent against a pooled-basis table.** **Text.**
Section 5.2 reads "our 1.472 over Re = 23-94" where the v6 master read 1.444. Either value is
defensible, but Table 5's adopted wall-quadrature row gives 1.444, so quoting 1.472 here while
Table 5 gives 1.444 for the same reduction is inconsistent. Choose one basis and apply it to the
equation of F1, to this sentence and to the conclusions together.

**F3. The abstract carries a garbled sentence and no terminal period.** **Text.** "Heat exchange is
limited at assembly rather with the apparent Nusselt number lying one to two orders below the
laminar duct value" has lost a phrase; the intended reading is limitation at the assembly scale
rather than in the channel. The abstract also ends without a full stop after "at several depths".
The sentence "Conventional validation data affect the efficiency estimates because the choice of
thermocouple taken to represent the solid alone shifts the identified Nusselt prefactor 29.7-fold"
should also be reread, since the identifiability result is not primarily about efficiency
estimates. Falls under E4.

**F4. The `<mark>give github</mark>` placeholder.** **Text.** Carried from the v6 masters. Confirm
whether v10 still has it, and replace with the repository URL. `SUBMISSION_STATE.md` section 4
records the URL and states the repository must be confirmed public.

**F5. The radiation-conduction number is referenced to the gas conductivity.** **Decision, possible
rerun.** `receiver_reduction.jl` line 343 computes `N_rc = 4 sigma Tw^3 Dh / k_air(Tw)`, giving
1.53 to 5.57, while sections 4.2 and 5.2 interpret the group as a statement about the solid.
Referenced to `K_SIC` = 40 the same group is 1.7e-3 to 9.8e-3, which reverses the attribution from
radiation to web conduction. `SUBMISSION_STATE.md` section 6 records this as raised, checked and
not acted on. It becomes more exposed this round because section 5.2 uses the group as the
stabilising lateral conductance in the argument R1-1 and R2-4 are probing. Both readings are
defensible physics and the section 5.2 conclusion survives either, since web conduction is also a
lateral conductance, but the attribution sentence must be made to match whichever is chosen.

---

## G. Items needing an author decision before work proceeds

**G1. Scope of the mechanism analysis (A1). DECIDED.** The author selected the sensitivity bound
without a mechanism model. A1 above is rewritten accordingly and needs no pipeline rerun. The
response document must therefore say plainly that no flow-distribution model was run in this work,
and pair the bound with the evidence-tier separation of A2, since together they are what answers
R1-1 and R2-4.

**G2. The citation suggested in R1-4.** The recommended paper concerns monthly PV tilt-angle
optimisation by a hybrid machine-learning and PVLib approach. It shares no physics, no geometry and
no method with this work, and the reviewer presents it as context for physics-based modelling and
performance evaluation generally. Citing it in the introduction is low-cost and removes an
objection; declining it is also reasonable and the response document can say that the work was
considered and judged outside the scope of absorber-scale heat transfer. This is the author's call.

**G3. The title (E1, R2-14).** The v10 title, "Outlet temperature validation cannot detect
structural errors in volumetric solar receiver models", is 12 words with no colon, em dash,
abbreviation or question mark, so E1 is satisfied on form. R2-14 calls the title categorical, and
"cannot detect" is indeed an unqualified negative claim, where the demonstrated result is that this
dataset did not detect a 29.7-fold swing in this receiver. A less categorical wording within 15
words is available, for example naming the limitation rather than asserting the impossibility. The
author applies title edits personally, so no draft is supplied unless requested.

**G4. Depth of the introduction rewrite (E2).** `literature_search_2026-09.md` lists four insertions
and one qualification, keyed to sections 5.1, 5.2 and 5.3 and drawn from a search of roughly 850
screened records. The editor asks for the novelty discussion in the **introduction**, which is a
different placement. The choice is between adding a short novelty paragraph to the introduction that
points forward to the existing section 5 material, or redistributing the September findings into the
introduction as well. The second is more work and risks lengthening a manuscript already at
approximately 13,300 words of body text.

**G5. Author contribution and affiliation statements (E6, E7).** The manuscript has two authors
across Texas A&M University at Qatar and Aristotle University of Thessaloniki. E6's three-author
threshold does not apply, but its multiple-affiliation clause does, so a CRediT contribution
statement is needed. E7 requires that the author information match Editorial Manager exactly and
prefers verifiable institutional addresses; the v10 header carries an address for the
corresponding author only. Both are author-side actions outside the analysis.

---

## Summary of products

| Product | Kind | Actions |
| --- | --- | --- |
| `R1_response_to_reviewers.md` | Response document, SEJ format | all |
| `R1_draft_5_2.md` | Draft text | A2 |
| `R1_draft_3_1_renom.md` | Draft text | A3 |
| `R1_draft_4_7.md` | Draft text | A4 |
| `R1_draft_4_2_scope.md` | Draft text | B1 |
| `R1_draft_4_6.md` | Draft text | C1, C3 |
| `R1_draft_3_4_tolerance.md` | Draft text | D1 |
| `R1_table_probe_error_budget.md` | Draft table | D2 |
| `R1_draft_4_4_cooling_n.md` | Draft text | D3 |
| `R1_participation_bound.md`, `R1_participation_bound.csv` | Derived bound, no rerun | A1 |
| `R1_window_sensitivity.csv` | New analysis, author's machine | C3, optional |
| Regenerated `figures/` | Rerun, author's machine | E1-fig to E5-fig |
| `R1_marked_manuscript.pdf` | Marked copy, assembled last | all |

Nothing in the manuscript or the supplementary material is edited as part of this list.


---

## H. Status, 2 December 2026

Implementations delivered this round, all prefixed `R1_`. The manuscript, the supplementary
material, `receiver_reduction.jl` and `make_figures.jl` are untouched.

| File | Actions | Status |
| --- | --- | --- |
| `R1_participation_bound.md`, `R1_participation_bound.csv` | A1 | done, values from the archive |
| `R1_draft_5_2.md` | A2 | done |
| `R1_draft_3_1_renom.md` | A3 | done |
| `R1_draft_4_7.md` | A4 | done |
| `R1_draft_4_2_scope.md` | B1, B2 | done |
| `R1_draft_4_6.md` | C1, C2, C3 | done |
| `R1_draft_3_4_tolerance.md` | D1 | done |
| `R1_table_probe_error_budget.md` | D2 | done |
| `R1_draft_4_4_cooling_n.md` | D3 | done |
| `R1_figure_changes.md` | E1-fig to E5-fig, G6 | done; band source corrected to the regression SE |
| `R1_make_figures.jl` | E1-fig, E3-fig, E4-fig, G6 | executed by the author, figures verified |
| `R1_figure_captions.md` | E5, R2-11 | done; three captions must change with the new figures |
| `R1_v10_corrections.md` | E7, F1 to F4, F6 | done |

Not started, and why:

- **E2-fig**, per-point uncertainty bars. Superseded by G6 option 2; per-point bars still need a
  reduction change.
- **E6**, reference formatting and the Fend 2011 record. EndNote library work, outside the
  analysis.
- **G2** to **G5**. Author decisions, unanswered.
- **F5**, the radiation-conduction reference conductivity. Author decision.
- The **response document** and the **marked manuscript**. Both need the author's edits and final
  page numbers first.

### G6. Uncertainty bars on the figures. DECIDED, option 2.

The author selected a band on the fitted correlation rather than per-point bars. Implemented in
`R1_make_figures.jl` on the two pooled fits of Figures 4a and 4b, drawn from the regression
standard error in `results.json` (0.0724 on the Nusselt exponent, 0.0404 on the transfer-unit
exponent) and not from the `sd` column of `uncertainty.csv`, which is the instrumental Monte Carlo
term and roughly twenty times smaller. Per-point bars remain unavailable without a reduction
change and a full rerun. Details and the required caption sentences are in `R1_figure_changes.md`.

### Note on running Julia here

Contrary to what earlier notes in this folder record, Julia 1.12.6 does run from the analysis
sandbox against the user's own depot: `CSV`, `DataFrames`, `JSON3`, `Printf` and `Statistics` all
load, so the reduction's import path is reachable, and a script can be parse-checked there with
`Meta.parseall`. Package installation from the sandbox remains out of reach, because every Pkg
operation takes a lock that hangs.

`PythonPlot` does not load in the sandbox either, but the reason is the absence of network rather
than anything wrong with the environment. `PythonPlot` builds its matplotlib backend through
CondaPkg on first use, that build needs network, and its failure surfaces as a manifest parse
error during `PythonCall` initialisation. An earlier version of this note, and of F6, read that
error as a defect in the pinned manifest and concluded that figure regeneration was blocked until
the manifest was resolved. That was wrong. The author ran `R1_make_figures.jl` on a networked
machine with no repair of any kind and it completed, writing every figure; the corrected F6 in
`R1_v10_corrections.md` records what survives of the finding. Figure regeneration therefore needs
a networked machine, which the sandbox is not, and not a manifest fix.
