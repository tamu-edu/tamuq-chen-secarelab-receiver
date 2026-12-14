# R1 draft for nominal flow and Reynolds number

Addresses R2-5 and supports R1-1. Revised after the independent checks on 2 December 2026.
The submitted Word documents have not been edited.

## Replacement at the definition of nominal Reynolds number in section 3.1

> The nominal channel Reynolds number, Re_nom, is calculated by dividing the metered total mass flow equally among the 100 channels. Neither the individual channel flows nor the fraction of total flow passing through the monolith was measured. Equal division is therefore a reporting convention, rather than an observed flow distribution. A bypass would make the flow assigned to the channels too large, while redistribution would produce different local Reynolds numbers even if all flow passed through the monolith. The apparent coefficients describe the installed assembly under this convention and should not be interpreted as independently measured interfacial coefficients.
>
> The effectiveness and NTU_app = -ln(1 - effectiveness) are calculated from the measured temperature reference and outlet temperature; they do not depend algebraically on the division of total flow among channels. Their interpretation as single-stream heat-exchanger quantities remains conditional on that temperature representation and on the absence of unresolved mixing and probe effects. The profile-based inversion and the fixed-conductance tests have the additional assumptions stated in sections 4.2 and 5.2.

## Insertion in section 2.3

> The receiver is operated in suction, with the total flow metered downstream of the receiver and cooler. The sum of the four controller readings constrains the metered throughput but does not measure individual channel flows or peripheral bypass. The installed differential-pressure measurement does not independently establish the channel-flow distribution, for the reasons given in section 4.7.

## Integration notes

- Remove the earlier wording that says the flow is metered upstream.
- Use Re_nom in the text, tables and axes. Do not describe NTU_app as calculated from Re_nom.
- Nominal reporting and physical flow maldistribution are different issues; failure of a fixed-conductance closure alone does not measure the flow split.
