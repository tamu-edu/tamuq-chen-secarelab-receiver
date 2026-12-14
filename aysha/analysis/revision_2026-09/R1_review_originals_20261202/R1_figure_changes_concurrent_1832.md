# R1 figure changes

Answers **E5** (editor) and **R2-11**. These are the edits to apply when creating
`R1_make_figures.jl` from `make_figures.jl`. The original script is not modified. Line numbers
refer to `make_figures.jl` as it stands, 800 lines.

**All edits below are now applied in `R1_make_figures.jl`.** Each was made as a located string
replacement against the current source and checked to match exactly once, and both the original and
the edited file parse cleanly under Julia 1.12.6 (`Meta.parseall`, no error or incomplete nodes).

**EXECUTED on 2 December 2026 by the author, and verified.** Every edit rendered as intended:
Figure 3 has lost its panel titles and the degree symbol is correct; Figures 4, 5c and 7a now read
`Re_nom`; Figure 4b's ordinate reads `N`; both panels of Figure 4 carry the regression-SE band;
Figure 7a shows six reference curves with `wall+interior mean` at `Re^1.42`, matching the 1.4206 of
`reference_sensitivity.csv`; and Figure 7b shows five determinations led by the primary 275 J K-1
with the fit-window overlay on the heating deep-probe bar. `reference_points.csv` grew from five
references to six, 90 rows. The manifest repair of F6 proved unnecessary; see the corrected F6 in
`R1_v10_corrections.md`. Captions must now be updated, see `R1_figure_captions.md`.

## Already compliant, no change needed

Checked against the current PNGs. Axes are drawn with open spines and no surrounding box, and
every legend is drawn with `frameon=false`, so the editor's requirements that graphs and legends
carry no boxes are already met. Series are distinguished by marker shape as well as by colour, so
they survive greyscale reproduction. The commented-out `set_title` calls at lines 391, 431, 502,
519, 527, 555, 606, 623, 666 and 710 confirm panel titles were already removed from Figures 4 to 7
in an earlier round.

## 1. Remove the panel titles from Figure 3 (E5)

Figure 3 is the one figure that still carries titles, one per panel.

Line 297, delete:

    axis.set_title(string(flux, raw" kW m$^{-2}$"); loc="left")

The three irradiance levels then have to be identified in the caption instead. Suggested caption
opening: "Steady wall and outlet gas temperatures against flow rate at (a) 456, (b) 304 and
(c) 256 kW m-2."

Note on Figure 5b: the `$\varepsilon^*$` string at line 514 is an in-axes annotation labelling the
shaded crossing band, not a panel title, and it should stay. An earlier draft of the action list
described it as a title; that was wrong.

## 2. Correct the degree symbol spacing in Figure 3 (E5)

Line 300 renders as `[° C]` with a visible space, because only the degree sign is in math mode.

    -  axes[1].set_ylabel(raw"Steady temperature [$^\circ$C]")
    +  axes[1].set_ylabel(raw"Steady temperature [$^{\circ}\mathrm{C}$]")

The panel is in degrees Celsius while Table 1 is in kelvin. That is a defensible choice for a
figure, but the caption should say so.

## 3. Mark the Reynolds number as nominal (E5, and supports R1-1 and R2-5)

Four axis labels read `Re` where every statement in the text concerns `Re_nom`, and the
distinction carries the uniform-flow assumption that two reviewers ask about.

Lines 389, 429, 525 and 664, each:

    -  ..._axis.set_xlabel(raw"Reynolds number, $Re$")
    +  ..._axis.set_xlabel(raw"Nominal Reynolds number, $Re_{\rm nom}$")

The in-axes annotations of Figure 4a at line 374 already use `Re_{\rm nom}`, so this brings the
axes into agreement with them.

## 4. Correct the Figure 4b ordinate label (E5, R2-11)

Line 430 labels the ordinate `NTU`, but the panel plots two different quantities: filled symbols
are the profile-corrected count `N_prof` and open symbols the isothermal-wall identity `NTU_app`.

    -  NTU_axis.set_ylabel(raw"Transfer units, $NTU$")
    +  NTU_axis.set_ylabel(raw"Transfer units, $N$")

The caption already distinguishes the two symbol styles; confirm it names `N_prof` and `NTU_app`
explicitly after this change.

## 5. Correct the missing space in the Figure 4a annotation (E4, E5)

Line 374, inside the `@sprintf` format string:

    -  \n\npooled all together(dashed):\n
    +  \n\npooled, all together (dashed):\n

## 6. Add the sixth solid reference to Figure 7a (E5, R2-11)

`outputs/reference_sensitivity.csv` carries six rows but `reference_order` at lines 63 to 69 lists
five, omitting `wall+interior mean`. Table 5 of the manuscript prints all six, so the figure and
the table disagree on how many reductions were performed.

Add to `reference_color`, lines 56 to 62, a sixth entry, for example

    "wall+interior mean" => "#6b7f9e",

and add `"wall+interior mean"` to `reference_order` between `"wall quadrature"` and
`"interior probes"`, which is its position in the ordering by effectiveness.

Then confirm that the string used as the dictionary key matches the `reference` column of
`reference_points.csv` exactly. If the six-curve panel becomes crowded, the alternative is to keep
five curves and state in the caption that five of the six reductions of Table 5 are plotted, with
the omitted row named.

## 7. Show the primary capacitance in Figure 7b (E5, R2-11)

Lines 669 and 670 select four of the five determinations archived under
`results.json -> identification`, and the one omitted is `cooling_matched_eps`, which is the
primary determination of Table 4 at 275.5 J K-1. The leftmost bar, labelled `cooling 6 probes` at
298 J K-1, is the pooled-effectiveness estimate.

    -  identification_keys = ("cooling", "heating_deep", "heating_all6", "joint")
    -  labels = ["cooling\n6 probes", "heating\ndeep 3", "heating\nall 6", "joint\n18 eigenvalues"]
    +  identification_keys = ("cooling_matched_eps", "cooling", "heating_deep", "heating_all6", "joint")
    +  labels = ["cooling\nmatched", "cooling\npooled", "heating\ndeep 3", "heating\nall 6", "joint\n18 eigenvalues"]

Adding a fifth entry also requires:

- `colors` at line 673 to gain a fifth colour;
- `positions = collect(0:3)` at line 674 to become `collect(0:4)`;
- `capacitance_axis.vlines(positions, zeros(4), values; ...)` at line 675 to use `zeros(5)`;
- the fit-window overlay at lines 687 to 697, which is drawn at `x = 1` and annotated at
  `xy=(1.07, ...)`, `xytext=(1.38, 200)`, to move to `x = 2`, since the window sweep belongs to the
  heating deep-probe determination, which shifts one position right;
- `capacitance_axis.set_xlim(-0.5, 3.5)` at line 707 to become `(-0.5, 4.5)`;
- the "bare monolith" label at line 704, placed at `x = 3.45`, to move to about `4.45`.

If a five-bar panel is too crowded at single-column width, the alternative is to keep four bars and
state in the caption that the leftmost is the pooled-effectiveness estimate and that the primary
matched-effectiveness value is 275 J K-1.

## 8. Font legibility at production scale (E5)

No code change proposed. The smallest annotations are the grey in-axes text of Figures 4 and 7 at
`fontsize=6.5` to `7.5` against a figure width of 7.4 inches. Print one page at the journal's
single-column width and confirm legibility before accepting. If anything fails, raise only the
failing call rather than the global style.

## 9. Uncertainty band on the fitted correlations (R2-11, G6 option 2)

Decided by the author: option 2, a band on the fitted correlation rather than per-point bars.

**Correction to the earlier description of this option.** It said the band would come from
`uncertainty.csv`. That file's `sd` column is the instrumental Monte Carlo term, 0.0032 on the
Nusselt exponent and 0.0031 on the transfer-unit exponent, which is not the quantity section 3.4
tells the reader to use for a fitted correlation. The band is therefore drawn from the regression
standard error in `results.json`:

| Fit | key | regression SE |
| --- | --- | --- |
| Nusselt, pooled | `nusselt.stderr_exponent` | 0.0724 |
| Nusselt, grouped | `nusselt.grouped.stderr` | 0.0114 |
| transfer units, pooled | `ntu_profile.stderr` | 0.0404 |
| transfer units, grouped | `ntu_profile.grouped.stderr` | 0.0099 |

Implemented on the two pooled fits, which are the lines drawn across the full Reynolds range:

- Figure 4a, around the dashed pooled correlation, as `prefactor * Re^(exponent +/- 0.0724)`;
- Figure 4b, around the solid profile-corrected fit, as
  `exp(intercept) * Re^(exponent +/- 0.0404)`.

Both use `fill_between` at `alpha=0.16` and `zorder=1`, so the band sits under the data and under
the fitted line. The three grouped per-irradiance lines of Figure 4a carry no band, because at a
standard error of 0.0114 it would be narrower than the line itself; the caption should give that
figure instead.

Two sentences are needed in the captions of Figures 4a and 4b. First, that the shaded band is the
regression standard error of the fitted exponent, which section 3.4 identifies as the uncertainty
of a correlation. Second, that the instrumental Monte Carlo term is smaller by roughly twentyfold
and would be narrower than the plotted markers, which is the direct answer to whether the trends
sit within measurement uncertainty.

## Not implemented: per-point error bars

Per-point bars remain unavailable from the current archive, for the reason recorded in
`R1_corrective_actions.md` under G6. `outputs/uncertainty.csv` holds 34 rows covering 17 aggregate
fitted quantities and no per-run standard deviations, and `outputs/groups.csv` carries point values
only. Adding them means archiving the per-run Monte Carlo spread from `receiver_reduction.jl` and
rerunning the full 4000-realization propagation.
