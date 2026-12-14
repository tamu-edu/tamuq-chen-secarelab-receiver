# R1 draft for differential pressure limitations

Addresses R2-12 and supports R1-1. Revised on 2 December 2026.
The submitted Word documents have not been edited.

## Replacement qualification in section 4.7

> The installed differential-pressure measurement has two distinct limitations. Its specified accuracy of +/-0.2 mbar is approximately 83% of the smallest predicted monolith drop, 0.24 mbar, and 15% of the largest, 1.29 mbar. It is consequently poorly suited to the lowest-flow conditions, although the accuracy specification does not imply zero resolution throughout the campaign. The slightly negative lowest-flow reading is inconsistent with a passive pressure loss under steady forward flow and indicates an offset or other installation-related error; it does not by itself identify a unique cause.
>
> In addition, the pressure taps span the monolith and surrounding flow passages. Their signal cannot be assigned to the monolith alone without accounting for those additional contributions. The composite monolith calculation attributes 95-99% of its predicted drop to core friction; this does not establish the losses of the surrounding plumbing. The present pressure records therefore neither establish nor exclude channel redistribution or peripheral bypass, and they cannot determine the absorber's intrinsic linear or quadratic pressure-flow characteristic.
>
> A lower-range, zero-checked transducer connected immediately across the monolith faces would provide a more discriminating pressure-flow series. Repeating that series with the peripheral clearance sealed would further constrain bypass. Pressure data would then test candidate resistance models, but a unique flow-distribution mechanism should not be claimed from pressure alone without the accompanying controls.

## Cross-reference in section 5.2

> The installed pressure records do not distinguish these candidate mechanisms because of their accuracy and measurement-boundary limitations (section 4.7).

## Values and terminology

The prediction and accuracy values are from outputs/results.json, pressure_drop.
Accuracy is not synonymous with resolution, repeatability or zero offset. No new pressure
measurement or pressure-derived flow split is reported.
