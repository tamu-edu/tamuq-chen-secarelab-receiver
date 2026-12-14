# R1 uncertainty propagation check

## Execution and method

Four 4,000-realization cases completed under Julia 1.12.6, seed `20260902`, MFC correlation `rho=1.0`, using a metadata-only validation environment. It restored weak-dependency metadata without installing packages, resolving the environment, or changing version pins. The repository's original manifest still fails extension resolution (`IntervalSets`); the validation copy also needed `MathOptInterface` metadata for Optim. Run the harness from `R1_validation_environment`:

```powershell
& "C:\Users\kkakosim\.julia\juliaup\julia-1.12.6+0.x64.w64.mingw32\bin\julia.exe" --project=. "D:\kkakosim\github\tamuq-chen-secarelab-receiver\aysha\analysis\revision_2026-09\R1_uncertainty_check.jl"
```

No production source, `Project.toml`, `Manifest.toml`, or production outputs were edited. Each case keeps the source model's other instrument errors, fitting procedures, and MFC setting. The cases are legacy normal, legacy rectangular, ambient-corrected normal, and ambient-corrected rectangular. Normal calibration draws use `tolerance/2`; rectangular calibration draws use standardized uniforms `sqrt(3)(2U-1)` times `tolerance/sqrt(3)`. Run drift remains Gaussian. In the ambient-corrected cases, T15 and T16 receive separate fixed calibration offsets shared across runs, and independent 0.5 K run drifts; their mean is applied to steady and transient Tamb before recalculating derived quantities.

The sensitivity harness replaces the source's 400-step Heun integration of the piecewise-linear wall temperature with the exact linear-segment solution to keep the 4,000-draw rerun practical. Against the source integrator, maximum absolute transfer-unit-count differences were `4.20e-6` over all 15 nominal runs and `4.82e-6` over 20 randomized 15-run temperature sets. Maximum pooled-exponent differences were `1.22e-6` and `1.32e-6`, respectively. The exact-integration legacy-normal summary reproduces every archived legacy result exactly except `NTU_corr_b`; its mean differs by `-1.222e-6` and its standard deviation by `-1.79e-8`. See [solver validation](sandbox:/D:/kkakosim/github/tamuq-chen-secarelab-receiver/aysha/analysis/revision_2026-09/R1_uncertainty_outputs/solver_validation.csv) and [legacy parity](sandbox:/D:/kkakosim/github/tamuq-chen-secarelab-receiver/aysha/analysis/revision_2026-09/R1_uncertainty_outputs/legacy_archive_parity.csv).

## Results

Each value is the Monte Carlo mean ± sample standard deviation. The per-case summary CSV files contain empirical 95% quantiles for all 17 reported quantities, and the per-draw CSV files retain every propagated sample. The four streams are seeded identically but are not paired draw by draw; small differences in case means should not be read as precise paired effects. Their 95% intervals overlap substantially.

| Quantity | Legacy normal | Legacy rectangular | Ambient normal | Ambient rectangular |
| --- | ---: | ---: | ---: | ---: |
| Pooled Nu exponent, `Nu_b` | 1.444451 ± 0.003182 | 1.444417 ± 0.003339 | 1.444422 ± 0.003241 | 1.444488 ± 0.003343 |
| Grouped Nu exponent, `Nu_b_grouped` | 1.472340 ± 0.003352 | 1.472291 ± 0.003542 | 1.472306 ± 0.003403 | 1.472368 ± 0.003531 |
| Profile-corrected NTU exponent, `NTU_corr_b` | 0.340774 ± 0.003088 | 0.340740 ± 0.003232 | 0.340740 ± 0.003155 | 0.340816 ± 0.003264 |
| Primary matched capacitance, `C_match` [J K⁻¹] | 279.530 ± 37.619 | 279.831 ± 37.021 | 280.257 ± 37.604 | 279.812 ± 36.320 |
| Joint capacitance, `C_all` [J K⁻¹] | 271.513 ± 29.686 | 272.448 ± 31.220 | 272.537 ± 30.756 | 272.854 ± 31.022 |

The rectangular input standard uncertainty is 15.47% larger for the same tolerance limit. The resulting standard deviations of the fitted exponents increased by about 3–6% in these runs because the propagated totals also contain other error terms. The point estimates remain within overlapping Monte Carlo intervals. Adding explicit ambient-probe errors likewise leaves the exponent and capacitance estimates close to the legacy-normal values in this data set. These are sensitivity results conditional on the source's MFC uncertainty model; the MFC full-scale inconsistency below still prevents treating its complete uncertainty budget as reconciled.

## Source audit and interpretation

### Thermocouple tolerance distribution

The existing code assigns `tolerance / 2` as the standard uncertainty. For the same tolerance limit, the rectangular assumption gives `tolerance / sqrt(3)`, so its standard uncertainty is 15.47% larger. The simulation quantifies how the overall propagated intervals respond under the stated assumptions; it does not establish that the normal distribution is supported by calibration records. A fixed per-sensor draw establishes correlation structure, not the marginal distribution. Avoid claiming that the normal model is supported by batch calibration unless that evidence is available.

### Ambient probe propagation

The original Monte Carlo draws `sensor_draw["Tamb"]` but does not apply it to `perturbed.Tamb` before recalculating the steady dimensionless groups. As written, it contributes nothing to steady Tamb-dependent quantities such as effectiveness, NTU, Nu, or steady gas power. It only enters later in the transient identification temperature shift, modeled as one ambient calibration draw rather than explicit T15 and T16 errors.

The corrected cases draw distinct fixed T15 and T16 calibration offsets shared across runs, and independent 0.5 K drift terms per probe and run. Their average perturbs Tamb before all steady-derived quantities are recomputed, and the same sensor offsets and run drift enter the transient ambient reference. This still does not quantify spatial representativeness of the two ambient locations. The ambient correction changed the reported quantities little relative to their propagated standard deviations in the analyzed data.

### MFC full-scale inconsistency

The current Julia constant is `MFC_FS = 5.722` sL min⁻¹. The R0 main text explicitly defines this as the widest *air-equivalent* range after gas conversion, chosen for all units as a conservative value. The submitted R0 Supplementary Material v3 S2 equation instead specifies `F = 10` sL min⁻¹, `a_FS = 0.0025`, and `b_rel = 0.025` in `sigma_u = sqrt((a_FS F)^2 + (b_rel q_u)^2)`. S2 prose says MFC repeatability is ±0.5% of full scale and treats it as an approximately 95% bound, giving the 0.25% full-scale one-sigma additive term; it describes the 2.5% reading term as the residual after calibration on a different gas. Thus, the submitted main-text full-scale definition and S2 equation conflict, while the code follows the main-text value.

With `F=10`, the additive one-sigma term is 0.025 sL min⁻¹; with `F=5.722`, it is 0.014305 sL min⁻¹, 42.8% smaller than implied by S2. The 2.5% reading term is unchanged. The sensitivity table holds `F=5.722` fixed to isolate the thermocouple and ambient changes; it does not resolve or quantify the consequence of substituting `F=10`. Reconcile this against the instrument records/specification and rerun both MFC correlation limits before adopting the complete uncertainty budget.
