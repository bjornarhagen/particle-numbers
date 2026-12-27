# 127 · Is the turn in the same place?

**All 455 predictions that required a signal faster than one, but still within the grid's reach, hit the right time step, spatial cell and sign.** Yet on 31 of those hits the zero provably moved within the cell. A small displacement can be invisible to a measurement of winding.

We took the zeros of five isolated triples in [124](../124-triples/). For each way the same triple occurs in the larger rings of [119](../119-launch/) or [121](../121-decks/), we moved the predicted zero along with the marks. Reading a triple in reverse also reverses the sign. The question is whether adding three other marks changes what happens there.

## How far away were the other marks?

For each prediction let m be the number of grid steps from the nearer endpoint of the predicted bond to the nearest new pulse, and t the tick at the top of the cell. The required speed is (m/16)/(t/40). A change in the initial velocity can move at most one grid point per tick, starting on tick one. At m ≥ t the **entire patch** is therefore identical to the isolated patch after applying the known translation or reversal. Below that distance the grid alone gives no guarantee.

| Required speed | Predictions | Right cell and sign | Both displacements below 2⁻²⁰ | Proven nonzero displacement | Hits after shifting one slot |
| --- | ---: | ---: | ---: | ---: | ---: |
| At least 2.5 | 600 | 600 | 600 | 0 | 0 |
| Above 1 and below 2.5 | 455 | 455 | 440 | 31 | 0 |
| At most 1 | 264 | 17 | 0 | 17 | 19 |

Time displacement is measured in fractions of one tick and spatial displacement in fractions of one grid edge. A displacement can be nonzero and still be less than 2⁻²⁰. The 455 predictions in the middle row cover 372 different target cells. The [full list](matches.csv) reuses both isolated events and larger launches. The counts do not represent independent trials.

Here is an example where the displacement grows. Take the triple 038 starting at slot 19 of ring B in 121. All three zeros still occurred in their predicted cells.

| Tick | Required speed | Time displacement | Spatial displacement |
| ---: | ---: | ---: | ---: |
| 1,454 | 1.033 | 2.11–2.15 × 10⁻⁸ | 1.89–4.81 × 10⁻¹⁰ |
| 1,506 | .966 | .05044–.05045 | .02634–.02635 |
| 1,542 | .942 | .08708–.08709 | .05097–.05098 |

The bounds exclude exact coincidence even in the first row. Speed one is a useful empirical dividing line on these inputs. The exact update permits faster influence. The [weighted estimate in 123](../123-reach/) addresses equality of winding, a different question from equality of individual patches.

## Which predictions failed?

The [plan](PLAN.md) first used known six-mark events to infer three isolated events. The isolated simulations placed them at exactly the predicted tick, site and sign. All six occurrences in the larger rings agreed within 7.5 × 10⁻¹⁰ of a step on both axes. All six were outside the region of guaranteed identity.

| Triple | Tick | Isolated site | Sign | Matching occurrences |
| --- | ---: | ---: | ---: | ---: |
| 026 | 967 | 496 | − | 2 |
| 017 | 1,204 | 533 | + | 1 |
| 037 | 1,157 | 470 | − | 3 |

The forward test was tougher. The two isolated zeros at ticks 1,373 and 1,384 had the predicted signs. Only **four of eight** placements matched. The four later 038 events gave **eight of sixteen** hits, six within the finer tolerance. In all six tests, the two reflected placements starting at slot 3 in A and B failed together. Their predicted contributions occur with the same sign and cancel in A−B. Thus successful prediction of a difference can coexist with incorrect predictions at both locations.

We also predicted that a correct total increment would sometimes hide a wrong distribution across the 65 possible distances of a bond to the nearest slot boundary. This prediction failed. At each tick the signed distribution in [profiles.csv](profiles.csv) disagreed exactly when the total did. Folding by both translation and reflection deliberately loses information about the individual sites.

| Comparison | First disagreement | Ticks with different increments | Ticks with different cumulative winding |
| --- | ---: | ---: | ---: |
| 119 A−B | 1,451 | 10 | 134 |
| 119 C−D | 1,605 | 6 | 120 |
| 121 A−B | 1,591 | 9 | 4,410 |
| 121 C−D | None | 0 | 0 |

In this comparison we apply the nine-slot subset sums of 124 separately to each distance class. On a hypothetical subset with an undefined event count, assign the entire signed profile zero at that tick for the algebraic identity. This preserves reflection symmetry. All actual event cells here were resolved.

## Checking the positions

At the time of a zero the two complex values along its spatial edge must lie on a line through zero. Their determinant is a quadratic in the time fraction. Opposite signs at the ends give a unique root in the interval. We bracket that root with integer arithmetic and repeat with space and time exchanged. The [intervals](events.csv) are stored in units of 2⁻³⁶. The calculation allows the full error in all four corners. Overlapping intervals alone cannot show exact equality.

Run `python run.py 127` or check the saved records with `python -B experiments/127-sites/check.py --details`. The checker independently tested the intervals and all 1,319 transfer opportunities using 1,880 resolved event cells. The underlying trajectories depend on the independent full replays of 119, 121 and 124. The results apply to these launches and this bilinear interpolation on the specified grid.
