# R1 thermal-accounting checks

## Reproducible calculations

`R1_thermal_check.jl` includes `receiver_reduction.jl` in definition-only mode and writes only to `R1_thermal_outputs/`. It reuses the reduction's raw-data loader, tail averaging, dimensionless equations, wall weights, profile inversion and regressions. Run with Julia 1.12.6 from this directory:

```powershell
& "C:\Users\kkakosim\.julia\juliaup\julia-1.12.6+0.x64.w64.mingw32\bin\julia.exe" --project=R1_validation_environment --compiled-modules=existing R1_thermal_check.jl
```

The original environment fails during package loading with `KeyError: IntervalSets`. The isolated validation project was used without installing or resolving packages. The script does not invoke the full/default reduction. All windows end at the same logger timestamp.

## Steady-window and drift sensitivity

The primary profile-corrected transfer-unit correlation, Nprof, changes little with the tail-window choice. Pooled/grouped log-log exponents are:

| Tail window | Pooled Nprof exponent | Grouped Nprof exponent | Pooled Nu_app exponent | Grouped Nu_app exponent |
|---:|---:|---:|---:|---:|
| 60 s | 0.3425 | 0.3576 | 1.4464 | 1.4744 |
| 120 s | 0.3408 | 0.3558 | 1.4445 | 1.4724 |
| 240 s | 0.3374 | 0.3519 | 1.4406 | 1.4675 |

Grouped fits use one common Re exponent and separate intercepts at 256, 304, and 456 kW/m2. The grouped Nprof exponent shifts by 0.0058 between 60 and 240 s; the pooled exponent shifts by 0.0051. Per-flux apparent-Nu exponents and fit statistics are in `window_exponents.csv`.

For ordinary least-squares slopes fitted within each final window, the 120 s linear temperature change estimates across runs were +0.23 to +0.83 K for T2, +0.34 to +0.87 K for T3, and -2.53 to +0.83 K for length-weighted wall temperature Tw (medians +0.35, +0.57, and -0.04 K). The 240 s medians were +0.66 K, +1.23 K, and +0.16 K. Run-by-run values and slopes are in `end_window_drifts.csv`. These are local end-window trends; they do not establish that the receiver is stationary, quantify internal energy storage, or justify inferring a storage trend from the campaign-wide differences among run temperatures.

## Hypothetical flow-correlated T3 bias

A sensitivity scenario was imposed as an observed outlet-TC bias

    b(Re) = A * ln(Re/Re_mid) / ([ln(Re_max)-ln(Re_min)]/2)

with endpoint values -A and +A over the pooled Reynolds-number span. Corrected T3 was set to measured T3 minus b(Re). Profile-inverted Nprof was then refit with separate flux intercepts. The grouped exponent is 0.35585 at A=0, 0.11632 at A=25 K, and crosses zero at A=37.68 K (endpoint-to-endpoint differential 75.36 K). This root lies inside the model's physically admissible eps<1 range. At 40 K the grouped exponent is -0.02106. The pooled Nprof exponent is 0.34081, 0.10299, and -0.03374 at A=0, 25, and 40 K, respectively; interpolation places its zero near 36.3 K. See `T3_flow_bias_scenarios.csv` and `T3_flow_bias_critical.txt`.

These are hypothetical flow-correlated offsets, not measured T3 errors or bounds. The stated +/-25 K T3 uncertainty is a uniform offset scenario; it does not bound a bias that varies with flow. Conversely, these scenarios do not establish that such a flow-correlated bias exists. They show why uniform-offset sensitivity alone cannot exclude it.

## Energy-system boundary and interpretation audit

- The receiver-side gas gain is mdot * [h(T3)-h(Tamb)], using total flow from the sum of four controller channels. The flow meter is downstream of the receiver and cooler in the suction arrangement; describing it as upstream is incorrect. The total-flow signal does not resolve channel flows or show what fraction bypasses the monolith. Equal division among channels remains a nominal convention.
- This is a receiver balance and does not include cooler duty. Gas enthalpy rise begins at receiver-inlet reference Tamb and ends at T3. For a transient receiver, Qin = Qgas + Qloss + dU/dt: positive storage during heating consumes input that would otherwise appear as gas gain or loss; negative storage releases stored heat. The steady closure omits dU/dt, and the end-window sensor slopes cannot recover spatially integrated storage.
- Nominal input uses irradiance times the 361 mm2 monolith face. The radiometer's exposed area is 498.76 mm2. Flux outside the receiver face can contribute to the radiometer average without being intercepted by the monolith. The separate Gaussian-spot calculation in `flux_geometry.json` gives face-to-gauge ratios from 1.01 to 1.28 over 10-60 mm spot widths, illustrating that area ratio alone is not a universal correction. This geometry cannot explain every campaign configuration by one factor.
- The installed pressure channel's +/-0.2 mbar figure is the accuracy derived from 200 mbar full scale times 0.1%, not a documented digital resolution. The result JSON labels it `resolution_mbar`; wording in the response should call it accuracy unless the instrument specification separately confirms resolution. It is comparable to the calculated monolith pressure drop (0.24-1.29 mbar); measured dp1 spans -0.022 to 2.743 mbar. Tap placement and the accuracy floor together prevent the installed measurement from isolating the monolith characteristic.
- Nominal closure efficiencies reproduce the E72/E73 contrast: E72 is 1.223 at 304 kW/m2, while E73 is 0.985. Archived required uniform T3 shifts average about -75 K, -125 K, and +76 K at 456, 304, and 256 kW/m2. A uniform offset cannot reconcile all conditions; that does not rule out a flow-dependent bias. The scenarios above quantify how strongly it would need to vary to reverse the Nprof exponent.
