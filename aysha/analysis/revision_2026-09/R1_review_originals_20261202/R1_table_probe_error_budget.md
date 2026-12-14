# R1 probe and error-budget table

Answers **R2-7**, and supports **R1-5**. Intended for SM S2, with a two-sentence pointer from
section 3.4. It introduces no new analysis; it collects terms already declared in scattered places
into the single assessment the comment asks for.

## Drafted table

| Probe | Type, dimensions | Location and role | Terms propagated | Terms acknowledged, not quantified |
| --- | --- | --- | --- | --- |
| T8 | N, OD 1.5 mm, 150 mm | Side wall at 11 mm; front node of the wall profile | class 1 tolerance as a per-sensor calibration offset; 0.5 K per-run drift | contact resistance against the monolith; radiative exchange with the cavity |
| T12 | N, OD 1.5 mm, 150 mm | Side wall at 58 mm; mid node, and the inversion indicator with T8 | as above | as above |
| T11 | N, OD 1.5 mm, 150 mm | Side wall at 107 mm; rear node | as above | as above |
| T9 | N, OD 0.5 mm, 500 mm | Interior, flow-exposed at 58 mm; disequilibrium index | as above | radiative loading of the probe, which biases it toward the solid |
| T10 | N, OD 0.5 mm, 500 mm | Interior, flow-exposed at 107 mm; disequilibrium index | as above | as above |
| T3 | N, OD 1.5 mm, 300 mm | Exit plenum; outlet gas temperature | as above, plus a declared systematic band of +/-25 K carried separately | the magnitude of the convective-radiative equilibrium offset, which the band bounds but does not determine |
| T2 | K, OD 1.5 mm, 150 mm | Insulation; stationarity check only | as above | not used in any identified quantity |
| T15, T16 | K | Behind and beside the cavity; mean ambient reference | as above | spatial representativeness of two points for the inlet reference |

## Drafted paragraph to accompany it

> The campaign uses two thermocouple types in three installation configurations, and the three are
> not equivalent in what they can be held to measure. Type N and type K carry the same class 1
> tolerance under IEC 60584, so the choice of type contributes no differential term and the
> instrument model treats the nine probes identically on that account. What does differ is
> installation. The three sheathed wall probes are in mechanical contact with the monolith and
> exchange radiation with the cavity, and neither contribution is quantified here. The two
> interior probes are flow-exposed but radiatively loaded, which is why the disequilibrium indices
> of section 4.3 are reported as a lower bound on the true gas-solid difference rather than as a
> measurement of it. The plenum probe carries the largest acknowledged systematic, and it is the
> only one propagated as a declared band rather than as a distribution. The table above states, for
> each probe, which terms enter the Monte Carlo and which are acknowledged and left unquantified,
> so that the reach of the uncertainty model is visible rather than implied.

## What this does and does not claim

The table does not reduce the unquantified terms, and it should not be presented as doing so. Its
function is to make the boundary of the propagated model explicit, which is what a reader needs in
order to judge the reported gradients. The one term that would most change the assessment,
installation error on the three wall probes, remains unquantified and is already listed in the
limitations.
