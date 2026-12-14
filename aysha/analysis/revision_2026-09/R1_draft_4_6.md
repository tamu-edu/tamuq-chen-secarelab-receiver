# R1 draft for irradiance and energy accounting

Addresses R1-3 and R2-6. Revised after the independent checks on 2 December 2026.
The submitted Word documents and production results have not been edited.

## Proposed replacement discussion in section 4.6

> The radiometric measurement and the apparent thermal closure do not provide interchangeable measurements of delivered irradiance. The latter uses an identified effective loss conductance and omits storage. A complete balance must use the same physical boundary for radiative input, net gas enthalpy, heat loss and dU/dt. Irradiation absorbed by exposed surroundings and subsequently transferred to the gas must also be included if those surfaces lie within the thermal boundary. Normalizing gas heat gain by irradiance over the monolith frontal area alone would not represent a complete assembly efficiency in that circumstance.
>
> On the nominal radiometric basis, E72 gives eta_nom = 1.223, whereas E73 gives 0.985 and does not exceed unity. The above-unity value identifies unresolved input/output accounting or measurement bias; it is not an efficiency measurement establishing conversion above unity. Positive heat storage during warming would increase the input power required to close the balance, so that term alone cannot reconcile an output already exceeding nominal input. Release of previously stored heat would have the opposite sign, but neither sign nor magnitude of the total assembly storage follows from a single insulation temperature.
>
> The closure calculation would require mean outlet-temperature shifts of approximately -75 K, -125 K and +76 K at nominal irradiances of 456, 304 and 256 kW m^-2, respectively, under its adopted loss assumption. Thus no single uniform T3 correction reconciles all configurations. This does not exclude probe bias varying with flow or temperature. The difference between the Gardon gauge area and monolith face also motivates a spatial-averaging assessment; the calculated Gaussian face-to-gauge ratios are illustrative sensitivities, not a validated correction for the actual delivered map. The alternative irradiance spans are consequently reported as closure sensitivities, not coverage intervals or established bounds on the true input.
>
> The insulation-temperature range across the campaign does not by itself establish the storage rate in the final window of every run. Direct end-window fits give positive T2 changes of approximately 0.23-0.83 K over 120 s, while the length-weighted wall changes range from -2.53 to +0.83 K. These residual drifts should be reported without assigning an unmeasured total assembly dU/dt. Repeating the steady reduction with 60, 120 and 240 s windows gives pooled N_prof exponents of +0.3425, +0.3408 and +0.3374, and grouped exponents of +0.3576, +0.3558 and +0.3519. Window choice therefore has little effect over this local range; it does not exclude longer thermal-history effects or demonstrate full stationarity.
>
> Effectiveness, inferred transfer units, apparent Nu and the other temperature/flow-derived indices do not algebraically require the absolute irradiance. This protects their definitions from rescaling of the radiometric denominator, but not from measurement errors common to the energy accounting. Flow-dependent T3 bias, inlet-reference error and non-stationarity can affect both sets of results. Section 5.2 therefore reports a separate flow-dependent outlet-bias sensitivity, rather than concluding that every temperature-based inference is unaffected by the closure discrepancy.

## Table 2 footnote

> eta_nom is the gas heat gain divided by nominal radiometric power over the monolith frontal face. E72 exceeds unity (1.223); E73 is 0.985. These apparent ratios are retained to expose the unresolved energy accounting and must not be interpreted as validated receiver efficiencies. Alternative input-power assumptions in section 4.6 give sensitivity spans rather than statistical bounds.

## Numerical basis and limitations

Archived values: outputs/results.json, delivered_power and reconciling_dT3; outputs/groups.csv.
The required shifts are approximate linearized temperature corrections under a specified loss
model, not independently measured thermocouple corrections.

New window and endpoint-bias sensitivities: R1_thermal_findings.md and R1_thermal_outputs/.
The drift values are fitted end-window changes, not storage powers. Do not equate accumulated
stored energy with its time derivative or assert that omitted storage power grows with run duration.

R1_scope_findings.md gives the revised wall-reconstruction interpretation. The existing
irradiance/efficiency spans should not be called recommended true values in the conclusions.
