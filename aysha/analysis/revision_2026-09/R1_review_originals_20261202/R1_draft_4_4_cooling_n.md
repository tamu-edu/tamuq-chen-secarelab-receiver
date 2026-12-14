# R1 draft, section 4.4: what three cooling transients do and do not support

Answers **R2-3**. One paragraph placed after the primary identification and before the comparison
with the bare monolith capacitance.

## Drafted paragraph

> The primary identification rests on three cooling transients and therefore on a single degree of
> freedom, which raises the question of how far the campaign determines the capacitance at all.
> Three independent lines of evidence bear on it. First, the determination does not stand alone:
> the joint fit to all eighteen eigenvalues carries sixteen degrees of freedom and gives 268.8 J
> K-1, and the heating identification on the deep and outlet probes carries thirteen and gives
> 280.6 J K-1, so two determinations with many degrees of freedom sit 2.4% below and 1.9% above
> the primary value of 275.5 J K-1. Second, the within-transient scatter is small, the six
> receiver probes of each cooling run returning eigenvalues that agree to 3.7%, so the single slow
> mode is well defined in each record even though only three records exist. Third, the primary
> value is insensitive to the outlet-probe systematic, moving over 271.3 to 280.1 J K-1 across the
> +/-25 K band, a range of 1.6%. The spread that does matter is between estimators rather than
> within any one of them, 269 to 298 J K-1 or 11%, and that spread is reported as the uncertainty
> of the capacitance throughout. What three transients do not support is a flow dependence of the
> capacitance or a decomposition of it among holder, insulation and plenum hardware, and neither
> is claimed.

## Supporting values, for checking

| Determination | n | dof | `C_eff` [J K-1] | `K_loss` [W K-1] | r2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| cooling, matched effectiveness (primary) | 3 | 1 | 275.5 | 0.0796 | 0.9863 |
| cooling, pooled effectiveness | 3 | 1 | 298.3 | 0.0951 | 0.9644 |
| joint, all eighteen eigenvalues | 18 | 16 | 268.8 | 0.0984 | 0.8993 |
| heating, deep and outlet probes | 15 | 13 | 280.6 | 0.1136 | 0.9034 |
| heating, all six probes | 15 | 13 | 121.6 | 0.0667 | 0.6136 |

Source: `outputs/results.json`, key `identification`. The T3 band is from the same file, key
`T3_sensitivity`, and is tabulated in SM S2.

## Note on the heating all-six row

That row is the identifiability result of section 5.1 rather than a candidate determination, and
its r2 of 0.6136 is the lowest of the five. If the paragraph above is read as presenting five
equally weighted estimates, add a clause making clear that the all-six row is retained to
demonstrate sensor-selection sensitivity and is not offered as a determination.
