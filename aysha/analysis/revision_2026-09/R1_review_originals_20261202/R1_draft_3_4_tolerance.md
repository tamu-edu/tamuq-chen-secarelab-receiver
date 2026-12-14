# R1 draft, section 3.4: the coverage reading of the thermocouple tolerance

Answers **R1-5**, and supports **R2-7**. Replaces the single clause now in section 3.4 under
"Instrument (random and calibration) error". The same justification is added to SM S2.

## Drafted replacement

> The IEC 60584 class 1 tolerance for type N and type K, the greater of 1.5 K and 0.004|t|, is a
> conformity limit on the sensor as supplied and not a standard deviation, so a distribution has
> to be assigned to it before it can enter a Monte Carlo propagation. Following the treatment of
> tolerance-limited quantities in the IUPAC guide to measurement uncertainty, the limit is read as
> a coverage interval and the standard uncertainty follows from the distribution assumed within
> it. A normal distribution with the tolerance at approximately 95% coverage gives a divisor of
> two, which is the convention adopted here; a rectangular distribution, appropriate where the
> manufacturer states only that the error lies within the limit and gives no evidence of central
> tendency, would give a divisor of the square root of three. The normal assumption is the more
> conservative of the two for this application, since it yields a standard uncertainty larger by a
> factor of 1.15, and it is the better match to a batch-calibrated sensor whose error is dominated
> by a fixed offset rather than drawn afresh for each reading. The term is therefore drawn once
> per sensor per realization and shared across runs, as a calibration offset rather than a random
> error, with an independent 0.5 K drift term per run carrying the within-run variability. At the
> hottest front-probe reading of 1204 K the tolerance is +/-3.7 K and the standard term is
> +/-1.85 K.

## Note on the choice

The two divisors differ by 1.15, so no conclusion in the manuscript turns on the choice. Saying
so explicitly is worth one sentence, because it converts the question the reviewer raises from an
open one into a bounded one.

## Check before inserting

Confirm the 1.15 factor as stated: 2 divided by the square root of three is 1.1547, so the normal
assumption gives the larger standard uncertainty by that factor. Confirm also that the Possolo and
co-workers reference, already in the reference list, is the one cited at this point.
