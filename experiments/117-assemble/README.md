# 117 · Test a local turn against distant groups

**One measured turn in a four-mark group predicted +3 and −3 on two much larger rings.** A local calculation sufficed because signals from neighboring groups could not yet have arrived by the time the assembled state had too little energy to change its winding. All twelve combinations of setting and grid supported the same prediction for every one of the 4,960 tested arrangements.

There are two distinct forms of evidence. The launch through time 320 is numerical. For the assembled two-layer boxes at that time, both bounds from [115](../115-protect/) proved that the **exact discrete continuation** can never change the winding. Recentring the speed to remove the mean changed both measured windings to **zero**. The response depends on the launch convention.

## Why these two rings look the same to short measurements

Each ring has twelve marks in three groups. Copy one of two patterns at the same three starts.

| Group | Mark positions | Internal gaps | First distinguishing triple |
| --- | --- | --- | --- |
| B | 0, 6, 13, 16 | 6, 7, 3 | 6, 13, 16 |
| C | 0, 3, 10, 16 | 3, 7, 6 | 0, 3, 10 |

C is B read backwards. Copy B everywhere for X and C everywhere for Y. The three long gaps separating the groups have distinct lengths in a fixed order. Reflecting the entire ring would reverse that order. Hence X and Y are different up to both shifts and reflections.

For any ordered pair of marks, the separation equals a difference of starts plus a difference inside the template. Reversing the template changes the signs of the latter differences but preserves their counts. Thus the full pair counts match at **every lag**, as do the Fourier powers. Ten-slot words contain at most two marks. Their counts therefore match by the same argument. At eleven slots the last three marks of B give offsets 0,7,10. The first three marks of C give 0,3,10 instead. Here the orientation first becomes visible in the counts. This is a geometric observation. It does not give the sign or size of the dynamical response.

## What the isolated calculation can tell us

The [plan](PLAN.md) uses the four-mark group found in [110](../110-motifs/), placed at the center of a 433-slot block. Only 17 slots contain the group and the gaps inside it. The 208 slots at either end carry the same uniform background. The speed has a nonzero mean because we retained the reference density of 110 while lengthening the blank regions. We compare both sides at the same speed histogram.

By time 320, the numerical stencil can extend the region influenced by the marks by **at most 200 slots** in each direction. Eight slots at each end must still be uniform. The calculation on three widely separated copies therefore consists exactly of three independent copies and uniform spacers, when the same deterministic operations are used throughout. Reversing a group reverses the sign of its winding. Joining uniform endpoints adds no turn. The signed prediction on X is three times the measured isolated response, and Y has the opposite prediction.

The [4,960 arrangements](PLAN.md#a-family-of-comparisons) have only 88 distinct lengths. All the predictions at one setting and grid share a single measured response. They should count as one test of that local response. Varying the gaps tests the construction and how much extra energy the added background can carry.

At time 320, we round each of two successive layers to a multiple of 2⁻⁴⁰ in each coordinate. Joining the rounded blocks keeps the same minimum chord and adds their half-step energies plus the uniform spacers' contribution. The bound on rounding error grows with the **whole circumference**. It allows each copy to vary independently in its box. We use [115](../115-protect/) to test whether any later turn is possible, including after the distant groups interact.

That last step is a statement about **every exact continuation from the assembled checkpoint boxes**. Establishing that the exact recurrence from time zero reaches those boxes would require a separate accumulated error estimate. The numerical launch and direct comparisons here test the earlier part of the argument. Neither the stencil identity nor the energy test establishes a continuum limit.

## What survived direct checks

Every isolated block gained one turn on all three grids. This included the new combined change of strength and damping. The smallest spacing tested by the assembly argument was 433 slots.

| Strength | Damping | Last event across grids | First five-unit reading with H below .27 | Range of block H at 320 |
| ---: | ---: | ---: | ---: | ---: |
| 1.20 | .060 | 22.6875 | 115 | .05605–.05659 |
| 1.22 | .060 | 34.3000 | 115 | .05605–.05626 |
| 1.20 | .064 | 22.9750 | 110 | .05874–.05994 |
| 1.22 | .064 | 22.9500 | 110 | .05825–.05915 |

The largest assembled upper energy was below .180. Every direct energy comparison passed by more than .742 and every midpoint comparison by more than .720, including its radius correction. For example, at the original setting on the coarse grid with spacings 433,447,464, the direct estimate was .210 or less against a barrier above .965.

We also launched both full 1,344-slot rings at those spacings. All 18 comparisons at time 320 exactly matched **both** predicted arrays before rounding. Their signed histories matched at every step. In twelve longer runs through 960, every endpoint held and no event followed the assembly checkpoint. At the earliest possible meeting of these distant groups the target rings had already acquired the predicted winding. Holding the observed value then works too. The advantage of the local calculation is that it needs only the isolated template.

## How much space was necessary?

At strength 1.20 and damping .060 we compressed the first two spacings to g and g+1. We added the removed slots to the third gap. This keeps the length, initial speed histogram, total charge and energy fixed. The X and Y powers match at each spacing. Each line below gives the winding pair at 320 in the order X,Y. A stable result needs agreement on every scheduled grid.

| g | Coarse | Middle | Finest, if run |
| --- | --- | --- | --- |
| 17 | 0,0 | +1,−1 | 0,0 |
| 18 | 0,0 | +1,−1 | — |
| 19–22 | +1,−1 | +1,−1 | — |
| 23 | +1,−1 | +1,−1 | +1,−1 |
| 24 | +2,−2 | +1,−1 | — |
| 25 | +3,−3 | +2,−2 | — |
| 26 | +3,−3 | +3,−3 | — |
| All 22 sampled values from 27 through 433 | +3,−3 | +3,−3 | +3,−3 at 27 and 31 |

The three-copy prediction matched **23 of 32** tested spacing pairs, including 23 of the 28 stable cases. Holding the actual target winding at the end of the guaranteed interval gave 13 of 32. That interval ended at time min(320, .8(g−17)). Every signed history agreed through the predicted interval. Holding a value observed before the local turn developed often missed the final answer.

* At g = 23 even the full seven-slot histogram of each input matches its own widely separated version. Nevertheless the turn counts fell from ±3 to ±1 on every mesh. The earliest signed disagreement was at 20.0375. The last stable miss was here.
* At g = 25 the answer still depended on the grid. At g = 26 all endpoint readings agreed with the prediction. The coarse histories briefly disagreed starting at 29.65. The middle histories agreed at every step.
* At g ≥ 27 the individual eleven-slot counts match the widely separated versions. Every tested signed history also matched through 320. This includes g = 417, the first spacing with a full 320-unit stencil guarantee. Observed agreement began far below that sufficient bound. The data do not establish that eleven slots always determine the result.

Of the 136 compressed trajectories, 94 matched the predicted signed history throughout. At the first mismatch 21 were higher and 21 lower. Every paired endpoint was opposite in sign or tied at zero. The five stable misses reduced the absolute turn count without reversing the sign. No stable compressed pair tied at zero.

## The background matters

For the last control keep the group spacing, pulse and gain unchanged. Replace the subtracted mean .0375 by the actual density times the slot mean, about .004464. On the coarse grid this reduced the absolute initial charge from about 1,276 to numerical zero and the initial energy from about 632 to 481. Both patterns ended at zero on all three grids. The first mismatch was at 20.0375. Recentring changed energy and the background together, so the experiment does not separate their effects.

All 184 numerical trajectories passed the checks. The largest energy accounting error was below 7.06 × 10⁻⁹. Peak charge discrepancies stayed below 5.06 × 10⁻⁹ and paired power discrepancies below 6.25 × 10⁻¹⁶. The two patch diagonals gave identical signed histories. Their unsigned event counts differed on thirteen runs.

## Reproduction

Run `python run.py 117` from the project root. Run `python -B experiments/117-assemble/check.py --details` to check the tables independently. [blocks.csv](blocks.csv) holds the twelve isolated readings. [states.csv](states.csv) stores integer coordinates in units of 2⁻⁴⁰. Each row of [families.csv](families.csv) covers one block and one total number of extra blank slots. Its `copies` column counts the arrangements with that total. The checker enumerates all triples, verifies the pair and word counts, reconstructs both orientations explicitly at three lengths, and recomputes the rational protection decisions from the saved layers.

[trials.csv](trials.csv) holds the direct tests. The `guarantee` and `first_tick` columns are in time steps. Multiply by the block's d for physical time. The first discrepancy is actual winding minus the three-copy prediction through time 320. A tick of −1 means no discrepancy. [changes.csv](changes.csv) packs the tick and counts of positive and negative events for both diagonals. Full array equality in the recovery tests is checked during the run, before rounding the reference. The charge error compares the maximum absolute charge with the expected initial value. It checks for peak excess.
