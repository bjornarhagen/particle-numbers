# Can a detector learn the number by counting descendants?

Experimental · [Positive reading](POSITIVE_VIEW.md) · [Two laws](TABLE_CHANGES.md) · [Population dynamics](mixing_reader.py) · [Interval check](mixing_bounds.py)

**A detector that counts every descendant equally can approach the correct weighted arithmetic reading without storing a weight for each species.** The price is a matched reference, a supply of interactions, waiting time and potentially very large populations. The results below are for exact populations.

## A fixed repeated motion

For any [associative mixing table](BLIND_TABLES.md), use a fresh bath containing one of every species on the left at each step. Its action on the packet is a positive matrix L in column notation. Prepare a second, separate packet with just one identity particle I. Use the same sequence of bath preparations for both. After k steps take

    count(Lᵏ x) / count(Lᵏ I).

Write w for the normalized [positive reading](POSITIVE_VIEW.md). Then wL=λw where λ is the weight of the bath. By the Perron–Frobenius theorem Lᵏ/λᵏ tends to a positive column times w, so the displayed ratio tends to w(x). The same proof works for any common nonnegative nonzero linear counter. The common amplification cancels. The ratio still has to be measured. The [mechanical receiver](LOCAL_DIVIDER.md) from a different model illustrates why that can be costly.

A finite certificate uses more information. Compare each component of Lᵏx to the corresponding component of LᵏI, for k≥1. Their smallest and largest ratios bracket w(x), since the latter is a weighted average with positive weights proportional to wᵢ(LᵏI)ᵢ. The next update replaces each ratio by a convex combination of the previous ratios. Thus the intervals are nested. This certificate needs separate counts by species.

## Two ways to reach two

Keep AA=I and AB=BA=B. Write U for the bath I+A+B.

* For BB=I+A+B, count ratios on B start at 1, 5/3 and 21/11. In general the reading is 2−3/(2·4ᵏ+1). The two counts are (4·4ᵏ−1)/3 and (2·4ᵏ+1)/3, respectively. These follow by tracking the combined I,A count and the B count with update rows (2,2) and (1,3). By step twelve the error is below a ten-millionth, but the two packets together have over 33 million descendants.
* For BB=2I+2A the three columns are U,U,2U. One step gives the exact value. If the bath is changed to B alone in this second law the reading instead alternates between one and four forever. All arithmetic weights remain unchanged. The failure is in the preparation and timing of the detector.

The check also covers the 13 binary survivors. At step eighteen the largest bracket width on any species is below 1.31 times 10⁻¹⁰. This is an exact rational check on these tables. The integer program aggregates counts and never allocates a particle per descendant. Its efficiency is not an estimate of the physical cost of a population experiment.
