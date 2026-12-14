# R1 participation bound

Answers **R1-1**, **R2-2**, **R2-4** and **R2-5**. Derived from the archived reduction only. No
mechanism model was run, no pipeline rerun was needed, and the text must not imply that the bound
identifies a mechanism.

## Construction

A single-stream formulation whose volumetric conductance is a fixed function of axial position
gives a transfer-unit count `N_fixed` proportional to `Re^-1.000`, with no adjustable constant.
Suppose only a fraction `phi` of that fixed conductance is in contact with the metered flow, so
that the measured count is `N = phi(Re) N_fixed(Re)`. The measured count rises as `Re^+0.341`,
therefore participation must satisfy

    phi(Re) proportional to Re^(b_meas - b_fixed) = Re^(+0.341 - (-1.000)) = Re^(+1.341).

The exponent difference is the quantity the data fix. Evaluating it over the measured envelope
converts it into a statement about how much of the receiver can be participating at the extremes
of the campaign.

## Result

Measured envelope: `Re_nom` from 23.2 (E76) to 93.6 (E72), a span of 4.027.

| Basis | Measured exponent | Required `phi` exponent | `phi` rise across envelope | `phi` at lowest flow |
| --- | --- | --- | --- | --- |
| pooled | +0.3408 +/- 0.0404 | +1.3408 | 6.47x [6.12, 6.85] | <= 0.154 [0.146, 0.163] |
| grouped | +0.3558 +/- 0.0099 | +1.3558 | 6.61x [6.52, 6.70] | <= 0.151 [0.149, 0.153] |

Brackets propagate the regression standard error of the measured exponent only. They do not carry
the instrumental Monte Carlo term, which is smaller by an order of magnitude
(0.0404 against 0.0031 for the pooled basis), nor the wall-extrapolation
spread, which SM S4 bounds at 0.012 in the exponent.

Sources: `outputs/results.json` keys `ntu_profile.exponent`, `ntu_profile.stderr`,
`ntu_profile.grouped.exponent`, `ntu_profile.grouped.stderr`,
`ntu_profile.single_stream_requirement`; `outputs/groups.csv` column `Re`.

## Drafted paragraph for section 5.2

> The measured flow response also bounds how large the missing effect has to be, without
> identifying it. Writing the measured count as a participating fraction of the fixed-conductance
> count, `N = phi(Re) N_fixed(Re)`, and using the `Re^-1.000` requirement derived above, the
> measurement requires `phi` to rise as `Re^+1.341`. Across the campaign envelope, `Re_nom` of
> 23.2 to 93.6, that is a factor of 6.5
> [6.1, 6.8] on the pooled exponent and
> 6.6 [6.5, 6.7] on the
> grouped one, so at the lowest metered flow no more than about 15% of the
> fixed-conductance total can be participating. Any mechanism proposed to explain the observed
> response must therefore deliver a change in participation of that order over a fourfold change in
> flow, which is a demanding requirement and a useful one, since it is set by the measurement
> rather than by a model. This work does not establish which mechanism delivers it, and no
> flow-distribution model was solved here.

## What this does not establish

The bound assumes the single-stream form, so it constrains mechanisms expressed as a participating
fraction within that form. It does not distinguish viscosity-driven redistribution from peripheral
bypass, since both act on the same quantity. It also inherits the two confounders section 5.2
already declares, an outlet-probe bias varying with flow and a departure from stationarity varying
with run duration, neither of which this campaign bounds.
