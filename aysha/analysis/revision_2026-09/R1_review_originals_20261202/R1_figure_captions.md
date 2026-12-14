# R1 figure captions

The edits of `R1_make_figures.jl` have been executed and the figures in `figures/` are the new
set. Three captions must change with them, and the first is not optional.

## Figure 3, required

The three panel titles that identified the irradiance levels have been removed, as editor comment
**E5** asks. Nothing in the figure now identifies which panel is which, so the caption must carry
it.

> **Figure 3.** Steady wall and outlet gas temperatures against flow rate at (a) 456, (b) 304 and
> (c) 256 kW m-2. Wall probes T8, T12 and T11 sit at 11, 58 and 107 mm; T3 is the outlet gas
> probe in the exit plenum. Temperatures are in degrees Celsius, whereas Table 1 reports the same
> steady values in kelvin.

## Figure 4, required

Both panels now carry a shaded band, and a reader has to be told what it is. The second sentence
is the direct answer to reviewer comment **R2-11** on whether the trends sit within uncertainty.

> ... Shaded bands are the regression standard error of the fitted exponent, +/-0.072 in (a) and
> +/-0.040 in (b), which section 3.4 identifies as the uncertainty to read for a fitted
> correlation. The instrumental Monte Carlo term is smaller by roughly twentyfold, +/-0.003 on
> both exponents, and would be narrower than the plotted markers. The three grouped
> per-irradiance fits in (a) carry no band because their common-slope standard error of +/-0.011
> would be narrower than the line.

## Figure 7, required

Panel a now shows six reference reductions rather than five, and panel b five determinations
rather than four.

> **Figure 7.** a) The apparent Nusselt correlation recomputed against all six candidate solid
> reference temperatures of Table 5 from the same fifteen runs: the prefactor spans a factor of
> 29.7 and the exponent 1.09 to 1.85. b) The effective capacitance from the same eighteen
> transients under five determinations, the primary matched-effectiveness cooling value at 275 J
> K-1 first, with the heating fit-window range and the bare monolith capacitance marked.

Note that the main text and the former caption both said "five different solid reference probes".
With the sixth curve now plotted, that phrase and any cross-reference to it need updating to six.

## Optional, not yet applied

Two in-axes annotations still use a bare `Re` where the axes now read `Re_nom`: the
`proportional to Re^+0.34` and `conductance fixed in z, proportional to Re^-1` labels inside
Figure 4b, and the per-curve exponents in the Figure 7a legend. These are cosmetic and were left
alone because changing them touches the `@sprintf` format strings that generate them. Decide
whether the inconsistency is worth the edit.
