# R1 figure captions

Revised on 2 December 2026 after the independent statistics audit. A concurrent author-side
update records successful rendering of R1_make_figures.jl. These captions distinguish the
existing exponent-only shade from the covariance-aware band calculated separately.
The submitted Word documents have not been edited.

## Figure 3

> Figure 3. Steady wall and outlet-probe temperatures against flow rate at (a) 456, (b) 304 and (c) 256 kW m^-2. Wall probes T8, T12 and T11 are located at 11, 58 and 107 mm, respectively; T3 is the outlet-plenum probe. Temperatures are shown in degrees Celsius, whereas Table 1 uses kelvin.

## Figure 4

This is the inversion and apparent wall/interior-deficit figure in the submitted manuscript,
saved by the script as fig5_inversion_ltne.png. Retain the existing scientific caption while
using Re_nom on the axes and identifying apparent deficits as probe-temperature differences,
not direct measurements of interfacial gas-solid disequilibrium.

The shaded crossing region in this figure is not the regression band of the Nu/NTU figure.
Its meaning must remain defined separately.

## Figure 5 with the currently implemented exponent-only shade

The submitted manuscript Figure 5 is saved by the script as fig4_assembly_limitation.png.
If the existing shading is retained, add:

> Shading shows sensitivity of the pooled fits to a change of +/-1 regression standard error in the exponent, with the fitted intercept held fixed (+/-0.072 in panel a and +/-0.040 in panel b). These envelopes are not 95% confidence intervals and do not show pointwise measurement uncertainty. Filled and open symbols in panel b denote profile-inferred N_prof and the isothermal-reference NTU_app, respectively.

Do not state that unplotted individual error bars are smaller than markers or that a grouped
band would be narrower than the line. Aggregate exponent errors do not establish either claim.

## Figure 5 after implementing the covariance-aware band

The preferred replacement shade is tabulated in R1_figure_statistics_outputs/. After actually
implementing and inspecting it, replace the preceding shading description with:

> Shading denotes pointwise 95% confidence intervals for the fitted log response, back-transformed to the plotted scale, including intercept-slope covariance. These regression intervals are conditional on the adopted wall reconstruction and do not include unmeasured installed-probe bias. They are not prediction intervals for individual runs.

Use only the caption matching the plotted construction. The alternative statistical bands have
been computed but were not inserted into R1_make_figures.jl by this draft revision.

## Figure 7

> Figure 7. (a) Apparent Nusselt correlations recomputed with all six reference-temperature definitions in Table 5 from the same fifteen runs. The fitted prefactors span a factor of 29.7 and the exponents span 1.09-1.85; these are sensitivities of the fitted power-law parameters, rather than a 29.7-fold change in Nu at a fixed Reynolds number. (b) Conditional effective-capacitance estimates from matched and pooled cooling, deep-probe heating, all-six-probe heating, and joint identification. The primary matched-effectiveness cooling estimate is 275 J K^-1. Stems indicate point estimates, while the heating-window sensitivity range and bare-monolith capacitance are marked separately.

The five plotted estimates reuse observations and assumptions and are not independent validation
experiments. The all-six-probe heating value (122 J K^-1) is a sensor-selection diagnostic,
not an additional accepted capacitance determination. The 269-298 J K^-1 selected-estimator
range excludes that diagnostic. Neither stems nor heating-window ranges are confidence
intervals. Explain the three-cooling-run limitation in the text.

## Notation and final inspection

Use Re_nom consistently in in-axes power-law annotations and reference-curve labels, as well
as on axes. Match these captions to the submitted manuscript ordering, which differs from
script filenames. Inspect legibility at the intended publication width after any band change.
