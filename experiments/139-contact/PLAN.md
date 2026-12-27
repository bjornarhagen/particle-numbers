# 139 · Can we assemble the winding when many groups touch?

In [136](../136-approach/) we moved the second of two identical groups. One gap between group starts shrank from 14 to 13 slots. The gap around the other side grew from 16 to 17. We saw one fewer permanent turn. Did the narrow gap alone make the difference? Does each gap contribute independently even if **both** neighbors move?

Use the sampled pulse, reference density 2/9, grid, damping and update of 136. Each group marks the slots 0,2,6 relative to its start. List the positive spacings g **between starts**, including the last one back to the first. Their sum gives the ring size in slots. With just one group its spacing is the ring size. Reflecting an entire ring negates its winding. Mixing forward and reversed groups within a ring is outside this test.

## Predictions before launch

Let U be the isolated winding of 0,2,6 from [124](../124-triples/). Write [a,b) for the indicator of a ≤ tick < b and [a,∞) for the indicator of tick ≥ a. Predict that each spacing contributes the following winding at each integer tick through 2,100, and that adding the contributions gives the whole winding.

| Spacing | Prediction |
| --- | --- |
| 14–18 | U |
| 13 | U − [1593,∞) |
| 12 | U − [1373,1387) − [1428,∞) − [1858,1878) + [1987,2081) |

The last two intervals for 12 use the **retrospective** correction from 136. We test it here as a prediction on other rings. The formula was chosen to fit the observed two-group sums in 136. The separate contributions need checking. In particular, cancellation between the two spacings would make the two-group fit misleading.

Predict the same sum at **every** tick through 6,000, with no later changes, for these five new launches.

| Spacings | Marks | Predicted permanent winding |
| --- | --- | ---: |
| 12 | 0,2,6 | 0 |
| 13 | 0,2,6 | 0 |
| 14 | 0,2,6 | +1 |
| 12,14,13 | 0,2,6,12,14,18,26,28,32 | +1 |
| 12,13,14 | 0,2,6,12,14,18,25,27,31 | +1 |

The two longer rings have the same three spacings in different cyclic orders. Predict identical winding at every tick, even though the positions of zeros should differ. Specifically, predict that the negative zero at tick 1,593 on bond 1,409 in 136's spacing-13 launch moves to bond 1,409 + 26·128 in the first and 1,409 + 12·128 in the second. Test every cell across the ring in both comparisons. Use shifting predicted locations by a further whole slot as a negative control. Score misses and extras separately.

One more launch tests a possible rebound. At spacing **11**, with marks 0,2,6, the triple across the gap is a reversed 0,2,7. Earlier numerical results in [124's catalog](../124-triples/catalog.csv) gave zero for gaps 2,5,20 and 4,5,18. Thus the nearest two triples spanning the gap suggest a permanent winding of **+1**, despite even closer placement. A simple threshold at 14 would predict zero. Score these two endpoint forecasts against the exact trajectory. Keep the entire signed history as a new reference. We have no prior tick-by-tick forecast for 11.

## Why a local transfer proof might work

Split each group at spatial site 448 relative to its start, 3½ slots in. Its sector comprises the bonds whose **left** site j satisfies

    448 ≤ j < 448 + 128g.

It crosses that gap and ends at the next group's split. These sectors partition all bonds. For 12 ≤ g ≤ 18 take a reference sector from the 30-slot ring in 136 with spacings g and 30−g. Use the first start when g ≤ 15 and the second otherwise. For 11 use the new one-group ring. Read all the signed zeros in a sector, including cancelling pairs, with their ticks and sites. Their accumulated signed count starts at zero. A sector need not be a closed curve. Its count is a contribution to the total change in winding.

Compare that reference with **any** ring whose spacings range from 11 to 18. Align two starts at 0 and g on the periodic extensions. For each bond of this sector both fields get the same initial data from those two groups. The previous group's last possible marked slot is −5. Its rightmost site is −513. The next possible marked slot after the group at g starts at site 128(g+11). Every differing initial site is therefore at least **960** grid steps from every endpoint in this sector. This bound includes the shared terminal site of the last bond. The grid alone guarantees identity through tick 960. At later ticks we need only enough agreement to preserve each cell's classification.

Apply [123's weighted estimate](../123-reach/PLAN.md) on the two periodic extensions. Let the squared modulus ceiling be 16, giving J = 48. With h = 1/16, d = 1/40 and weight ratio 2 use

    χ = 5/4,    η = 12,    λ = 129,    p = λ(1−d²λ/4),
    w = η²·4λ/(4λ−J),    b = 133.

Check p > 0, 1−d²λ/2−d²χ/h² ≥ 0 and the three inequalities

    bp ≥ λ²,    bχ(1−d²λ/2) ≥ w,    wh² ≥ bd²χ².

Then d√b < 289/1000 so the energy growth factor is below 1289/711 per tick. The one-sided prefactor is less than one. Indeed the sampled pulse gain is below 8.1 as checked in 136, and (1+.06d/2)²·8.1²·(4/3) < p even with every pulse replaced by its maximum. Thus at any endpoint on either time layer through tick 2,100 the field difference is bounded by

    2 · 2^(−960) · (1289/711)^1050 < 2^(−56).

The amplitude hypothesis for an unseen ring can follow by induction. Check the relevant reference ceilings are at most **15** in squared modulus. The unseen launch starts at modulus one. If its ceiling holds through tick i−1, the comparison applies at tick i to every endpoint, using its own reference sector. The modulus stays below √15 + 2⁻⁵⁶ < 4. This closes the induction independently of the ring size.

Every recorded reference corner on the grid of units 2⁻⁴⁰ has error less than one unit from rounding down, plus at most 2⁻⁸⁰ in physical units from time evolution. Adding the transfer error still leaves a total below two units per component. That is the [119](../119-launch/) cell allowance. In particular the reference exclusion by a common component sign with margin greater than two units transfers as well. This step rules out **extra** zeros even in cells absent from the patch tables. The recorded signed counts on the candidate cells apply unchanged. This argument requires the full reference replays and strict classification in all cells. It does not assume that the two fields or the positions within a cell agree exactly.

Test the sector sums against the first table. If they pass, arbitrary numbers and orders of the listed spacings are covered through tick 2,100. The 11 sector adds its own newly measured history. Even if the formulas fail, test the assembly using the measured sectors. Failure of a required bound withdraws the corresponding guarantee. A single transferred event mismatch inside a proved interval would invalidate the calculation. Beyond the interval score differences with the original sector records through 6,000 separately, without treating them as proved transfers.

## Verification

Use [119's exact reference procedure](../119-launch/PLAN.md) on each new ring. Try 128 bits as a low-precision control and then 1,536, 2,048 or 2,560 fractional bits until the first successful budget. Keep failed controls. At time 150 require [115 protection](../115-protect/) to claim permanence and separately test [125](../125-limits/) for convergence. The unbounded family statement is restricted to the finite comparison horizon. A successful permanent answer for any tested ring extends to every repetition by uniqueness and adds under repetition.

Save the five launch tables of 119 plus the signed sector records, changes of actual and forecast winding, and scores. Independently reconstruct the sector indexing, the bounds, the net and individual event comparisons and the launch audits. Full trajectory verification requires independent integer replay here and in 136 and 124.
