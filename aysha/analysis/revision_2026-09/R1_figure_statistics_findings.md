# R1 figure and statistical audit

Scope: read-only audit of `R1_figure_changes.md`, the latest `R1_make_figures.jl`, original
`make_figures.jl`, `outputs/results.json`, and the archived `outputs/groups.csv`,
`outputs/reference_sensitivity.csv`, `outputs/reference_points.csv`, and `outputs/uncertainty.csv`.
Only this report, its check script, and its statistics tables were created.

## Figure-number mapping and current code status

The submitted manuscript numbering and script output names must be described consistently:

| Manuscript figure | R1 script section and output | Subject |
| --- | --- | --- |
| Figure 4 | `R1_make_figures.jl:484-564`, `fig5_inversion_ltne.png` | Temperature inversion and local nonequilibrium |
| Figure 5 | `R1_make_figures.jl:338-480`, `fig4_assembly_limitation.png` | Apparent Nu and corrected transfer units |

The submitted `R0 manuscript_v10.docx` numbering is Figure 4 = inversion and Figure 5 = Nu/NTU.
The R1 script filenames follow the opposite numbering: inversion is `fig5_inversion_ltne.png`
(lines 484-564), while Nu/NTU is `fig4_assembly_limitation.png` (lines 338-480). The original
`make_figures.jl` shares that script filename mapping (Nu/NTU at lines 325-450; inversion at
454-534). Keep manuscript captions and filenames cross-referenced explicitly; do not infer the
submitted figure number from the script section names.

Current R1 edits visible in the script: all six reference reductions are listed in
`reference_order` (lines 63-71), including the exact archived key `wall+interior mean`; Figure 7b
uses five determinations, with matched-effectiveness primary cooling first, pooled cooling second,
and the fit-window overlay moved to the heating/deep-3 bar (lines 699-748). The archive gives
275.453 J K-1 for `cooling_matched_eps` and 298.301 J K-1 for pooled `cooling`; the two should be
identified distinctly in the caption. The 275.45 value is the Table 4 primary estimate, while
298.30 is not the primary value. Figure 7a now plots all six reference curves.

The R1 figure script was not rendered. Its attempted execution stopped during PythonCall startup
with `permission denied` writing `C:\Users\kkakosim\.julia\logs\manifest_usage.toml.pid`.
No install, resolve, environment edit, or elevated retry was attempted. The failure does not
validate the separate manifest diagnosis in `R1_v10_corrections.md`.

## Figure 4 band: statistical correction

The bands at `R1_make_figures.jl:378-383` and `432-437` currently use
`prefactor * Re^(slope +/- slope_SE)` with the intercept fixed. They are exponent-sensitivity
envelopes, not 95% confidence bands: they omit intercept variance and slope/intercept covariance,
and use one standard error rather than a 95% critical value. Use the label “slope sensitivity
envelope” if retaining the current construction. Prefer replacing it with the fitted-mean 95%
confidence bands tabulated in `R1_figure_statistics_outputs/R1_figure_statistics_bands.csv`.

The bands were recomputed by ordinary least squares in log space from the archived 15 runs. The
pooled fits reproduce the archive exponents: Nu 1.4444975 and profile-corrected transfer units
(`Nprof`, archived as `NTU_corr`) 0.3408124. Grouped fits use three irradiance intercepts and one
common slope; they reproduce 1.4723720 for Nu and 0.3558496 for Nprof. For each fitted mean,
the 95% interval uses `z' Cov(beta) z`, including the full coefficient covariance matrix, with
Student-t critical values at residual df 13 (pooled) or 11 (grouped). This is a fitted-mean
confidence interval in log space, not a prediction interval for individual observations.

At Re = 49.83, the pooled Nu fit is 0.08890 with 95% interval [0.08358, 0.09455]; the grouped
456 kW m-2 Nu fit is 0.08043 [0.07909, 0.08180]. The pooled Nprof fit is 1.2469
[1.2047, 1.2905]; grouped 456 kW m-2 is 1.1833 [1.1661, 1.2008]. The complete 60-point
curves for all four fits, plus every covariance matrix element, are in the output folder.

Paste-ready Figure 4 caption sentence, if the pooled fitted-mean bands are plotted:

> Shading denotes the two-sided 95% confidence interval for the pooled fitted mean from log-linear least-squares regression, with slope/intercept covariance included; it does not represent a prediction interval for individual runs.

Use the analogous sentence for panel b and replace “pooled” with “profile-corrected pooled” if
that matches the panel terminology. If no statistical band is drawn, caption the existing shade as
“the pooled-fit slope-sensitivity envelope (exponent ± one regression standard error), with the
intercept held fixed.” Do not call it a confidence band.

## Uncertainty wording and pointwise bars

`outputs/uncertainty.csv` reports Monte Carlo spread for aggregate fitted quantities, not
per-run/per-point measurement standard deviations. Its Nu exponent SD is about 0.0032 and Nprof
exponent SD about 0.0031, versus regression exponent SEs 0.0724 and 0.0404. These support the
statement that the archived Monte Carlo uncertainty of the aggregate exponent is about 23-fold
smaller for Nu and 13-fold smaller for Nprof. The “roughly twentyfold” wording is only a rough
summary, and neither ratio establishes that pointwise bars would be smaller than the plotted
markers. In particular, do not claim trends are within measurement uncertainty on the basis of
these exponent-level summaries. Per-point bars require per-run propagated uncertainty, which is
not archived in the cited files.

Recommended sentence for Figure 4 caption: “Monte Carlo uncertainty in the fitted exponents is
smaller than their regression standard errors (approximately 23-fold for Nu and 13-fold for
Nprof); pointwise uncertainty is not shown because per-run propagated standard deviations are not
archived.” This keeps the distinction between fit uncertainty and measurement uncertainty clear.

## Static review of R1 manifest claims

`R1_v10_corrections.md` F6 overstates what follows from the static manifest review. Julia manifests
can list weak dependencies without installing each weak-dependency package; their absence alone
does not establish an invalid manifest. `Pkg.resolve()` is a mutating dependency-resolution step,
not a read-only consistency check: it can rewrite the manifest and package selections within
compatibility bounds. It also does not execute the reduction and figure scripts, so it cannot by
itself provide a runtime figure. The current R1 figure run stopped on a depot permission error
before it could confirm or refute the prior reported `IntervalSets` ambiguity. Treat the prior
failure as a runtime observation that needs a clean reproduction, and describe `Pkg.resolve()` as
the proposed repair/re-resolution step rather than proof that the present pinned set is
self-consistent.


