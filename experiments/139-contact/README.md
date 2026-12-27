# 139 · Does each gap decide its own turns?

**Spacing 13 removes one turn. So does 12. Moving still closer to 11 brings the turn back.** On this grid the rule extends to **any number of groups** in **any order** through tick 2,100. At that tick count one turn per spacing except 12 and 13. We also proved permanence for six new rings and their repetitions.

The [two-group experiment](../136-approach/) moved one group one slot closer to the other. One turn disappeared. That move also widened the gap around the other side of the ring. We wanted to separate the effects of the two gaps and find out what happens when **both neighbors** of a group are close.

Put marks at offsets 0, 2 and 6 from each start. Take a walk around the ring and list the spacings between successive starts. The last spacing brings us back to the beginning. Thus 12, 14, 13 means a 39-slot ring with groups starting at 0, 12 and 26. Keep the same push and background at each site as in 136, even on rings with a different density of marks.

Use spacings **11 through 18** and one common orientation. Reversing the whole ring reverses the winding. The rule concerns the [specified discrete equation](PLAN.md). We have no guarantee for a mixture of forward and reversed groups, a different pulse or a change in grid.

## Why the turn returns

Compare each spacing to the isolated group, which [keeps one turn](../124-triples/). The table gives the **extra** winding changes relative to that common history.

| Spacing | Ticks of extra losses | Ticks of extra gains | Turns at tick 2,100 |
| --- | --- | --- | ---: |
| 11 | 1,218 · 1,225 · 1,254 · 1,426 | 1,231 · 1,235 · 1,252 · 1,416 | +1 |
| 12 | 1,373 · 1,428 · 1,858 · 2,081 | 1,387 · 1,878 · 1,987 | 0 |
| 13 | 1,593 | None | 0 |
| 14–18 | None | None | +1 |

Bringing groups closer changes which small patterns cross the gap. Take the last mark of the first group and the first two marks of the next. At spacing 13 we see 6,13,15. Read backwards and this gives offsets 0,2,9. Its isolated gain at 1,593 becomes a loss on reflection. At spacing 12 the corresponding offsets are 0,2,8. The three early changes of that reflected triple leave a loss too. The later two pairs of changes cancel. These later changes were found **after** the earlier study's forecast failed. Here the [new forecast](PLAN.md#predictions-before-launch) included them before any new launch.

At 11 the offsets are 0,2,7. Two earlier numerical triple measurements suggested no net effect here. We predicted a rebound at the endpoint only. The exact ring shows just how much activity can hide behind a zero correction. Four extra losses and four extra gains balance. This accounts for the rebound in the signed events. Whether two isolated triples can explain all eight timings remains open.

## How one gap can stand for many

Make a cut in each group, 3½ slots from its start. Between two cuts are the last part of one group, the gap and the first part of its neighbor. Call this a sector. Count the zeros between the cuts, adding one for each gain and subtracting one for each loss. Adding those counts over all sectors gives the change of winding on the whole ring. We never assign a winding to an open segment.

The trick is to **compare one sector at a time**. For a spacing of 13 use the portion between the first two cuts on 136's ring with spacings 13 and 17. For a spacing of 17 take the other portion. Repeat for 12 and 18, 14 and 16, and twice 15. Spacing 11 has a separate one-group reference. The sector boundaries control the distance from the nearest mark that can differ between the reference and a new arrangement.

The [proof](PLAN.md#why-a-local-transfer-proof-might-work) uses two facts.

* Every endpoint of every bond inside the sector is at least 960 grid steps from the nearest possible change in the initial push. The earlier and later groups can move in either direction within the spacing restrictions.
* Each step of the wave can carry information one grid point. Beyond tick 960 we can still bound how much a distant change affects a bond. Weighting the difference by a factor of two per spatial step gives a bound below 2⁻⁵⁶ through tick 2,100. An induction establishes the required amplitude ceiling for the new ring by comparison with the reference sectors.

The reference calculations already allowed a small error in every corner of each cell in space and time. The extra error fits inside this allowance. This transfers empty cells as well as cells containing zeros. Two waves may differ even though every zero in a sector keeps its sign, time step and spatial bond. The position within a cell can move.

## Where the order survives

For five new rings we predicted all 6,001 winding readings from the previous two-group results. Every reading matched. All 825 predicted zeros matched in sign, tick and spatial bond. There were no extras. Shifting each prediction by one slot missed every time. The 11 launch supplies its own reference, so we exclude those 99 zeros from the transfer score.

| Spacings | Gains | Losses | Permanent turns |
| --- | ---: | ---: | ---: |
| 11 | 50 | 49 | +1 |
| 12 | 50 | 50 | 0 |
| 13 | 44 | 44 | 0 |
| 14 | 44 | 43 | +1 |
| 12, 14, 13 | 138 | 137 | +1 |
| 12, 13, 14 | 138 | 137 | +1 |

The last two rings had the same winding at every tick. The negative zero at tick 1,593 moved from bond 4,737 to bond 2,945, following the spacing of 13. The two waves also retained different energies at time 150. After scoring we compared their half-step energies. They were .176462 and .183314 with errors below 3 × 10⁻⁹ before rounding.

The new calculations covered 98,304,000 site updates with all 7,008 candidate cells resolved. Both [115 protection tests](../115-protect/) and the [125 convergence test](../125-limits/) passed at time 150 in all six cases. This gives permanent winding and convergence to uniform twist on each tested grid. Repeating a ring repeats its entire trajectory and multiplies its winding. For an arbitrary new arrangement of the spacings the sector proof stops at tick 2,100, time 52.5. It does **not** exclude later changes on such a ring.

## How many slots must we read?

This question was added after the plan. The [eight and ten](../136-approach/#why-eight-or-ten) of the earlier two-group comparison are also sharp on the whole family for the history through tick 2,100, including that tick alone.

Write k for the number of groups, one third of the mark count. Let Pᵢ count forward pairs separated by i slots. Let c₀₂ⱼ count occurrences of 0,2,j minus occurrences of 0,j−2,j. Each triple can be counted in a window of j+1 slots. The only 0,2,6 triples in forward rings are the groups themselves. The signed count c₀₂₆ gives +k forward and −k on reflection, so seven slots tell us the orientation.

For the short spacings the following counts are exact.

| Spacing | How often it occurs | Additive signed count, forward |
| --- | --- | --- |
| 11 | P₅ | −c₀₂₇ |
| 12 | P₆ − k | −c₀₂₈ |
| 13 | P₇ − P₅ | −c₀₂₉ |

To check the table, start at any of 0, 2, 6. Looking at most nine slots forward reaches only this group and its successor. Test those three starts against the eight choices for the next spacing. For instance, spacing 11 contributes both a distance-five pair and a distance-seven pair, so P₇ alone overcounts the 13s.

At each tick all sectors with g ≥ 14 share one signed history. The three short-spacing counts and k therefore determine the winding, using eight slots to reach P₇. Reverse the sign for a backward ring. A sum of fixed local scores can instead use c₀₂₆ and the last column. These counts already change sign under reflection. At tick 2,100 the additive formula simplifies to

    W = c₀₂₆ + c₀₂₈ + c₀₂₉.

Seven-slot counts cannot distinguish spacings 13,17 from 14,16. At tick 2,100 these rings differ by one turn. Up to nine slots the histogram difference is unchanged when both rings are reflected, while the winding difference flips sign. A sum of common scores therefore needs ten slots. These lower bounds concern shuffled counts of words with repetitions.

## Reproduction

Use `python run.py 139` at the project root. Run `python -B experiments/139-contact/check.py --details` to audit the records and add `--replay` to reconstruct every reference trajectory in this study. Verification from launch also uses the separate full replays of [124](../124-triples/) and [136](../136-approach/).

The [launch records](trials.csv) use the [119 conventions](../119-launch/) with extra convergence columns from [125](../125-limits/). The [sector table](sectors.csv) lists each occupied cell with its site in the reference ring and its offset in bonds from the first cut of that sector. The [changes](changes.csv) give the forecast from the plan, the sum from the recorded sectors, and the winding from the new launch. Each value persists until the next listed tick. The [scores](checks.csv) compare the predictions at two cutoffs. The one-group 11 run supplies its own sector. Only its endpoint was a forecast.
