# 121 · What information does winding require?

**Every eight-slot word has the same count on two rings that end two turns apart.** Their ordered pair counts also agree at every lag. At nine slots the histograms distinguish all eight inputs in this test. Yet a weighted sum of the counts still misses at least one answer by a quarter turn. Rounding changes that conclusion.

The distinction matters for [119](../119-launch/). That result ruled out a common linear sum over seven slots. Here an identical input to **any** calculation of the eight-slot counts can give different permanent windings.

## Four launches and their reflections

Use the same centered pulse and the same discrete wave equation as 119. Keep the 27 slots, strength 2.2, damping .06, spatial step 1/16 and time step 1/40. The four masks were selected from [103](../103-neighborhoods/) for their numerical behavior. The [plan](PLAN.md) gives the prior observations and the tests.

| Ring | Marked slots | Pair in 103 | Positive zeros | Negative zeros | Last active tick | Winding |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| A | 0 1 3 9 12 22 | 25 X | 93 | 94 | 1,787 | −1 |
| B | 0 1 3 13 19 22 | 25 Y | 92 | 94 | 1,787 | −2 |
| C | 0 2 4 9 12 18 | 27 X | 95 | 94 | 1,766 | +1 |
| D | 0 2 4 9 18 21 | 27 Y | 93 | 94 | 1,766 | −1 |

All four shapes are distinct up to rotation and reflection. Reflecting the marks reverses the winding exactly because each initial pulse is symmetric around its slot center. This supplies four more labels by symmetry.

Within each pair, the counts of all words through width eight agree. The full pair counts also agree, so the launch power spectra coincide. A and B still differ in **absolute** winding. C and D differ in **direction**.

The two differences A−B and C−D first took the value +1 at tick 1,373, time 34.325. They first disagreed at tick 1,591, time 39.775. The windings then were −2, −3, +1 and −1. The four permanent labels, all sign counts and both timing tests agree with 103.

## Why width nine still leaves a constraint

Let H be the histogram of all nine-slot words, and R spatial reflection. Compare the exact integer counts. They obey

    H(A)  + H(RC) = H(B)  + H(RD),
    H(RA) + H(C)  = H(RB) + H(D).

For example, substituting the signed winding into the first identity gives −1−1 on the left and −2+1 on the right. The mismatch is one turn. Any real sum of a common local function over nine-slot words must satisfy the identity. The four individual errors must absorb that whole turn. At least one has magnitude ≥ 1/4. An additive correction depending only on the pair counts cancels on each side.

The [exact fits](matches.csv) show the smallest possible maximum error on these eight cases. A lookup can assign a separate answer to each distinct histogram. A linear sum assigns one real weight per word and totals the weights over all starts. The rank is the number of independent rows in the histogram table.

| Width | Distinct rows | Rank | Lookup, signed | Lookup, magnitude | Sum, signed | Sum, magnitude |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 | 3 | 3 | 1 | 1/2 | 1 | 1/2 |
| 8 | 4 | 4 | 1 | 1/2 | 1 | 1/2 |
| 9 | 8 | 6 | 0 | 0 | 1/4 | 1/4 |
| 10 | 8 | 8 | 0 | 0 | 0 | 0 |

At nine the two disjoint relations account for the full rank deficit. Adjusting each affected answer by a quarter turn in the required direction satisfies both. **Rounding the fitted nine-slot sums to the nearest integer recovers all eight labels.** At ten any assignment fits exactly. These are representation bounds on known inputs. They do not measure prediction on unseen launches.

## From the first push to all later steps

The [119 error argument](../119-launch/PLAN.md) encloses the exact discrete solution at every step through time 150. Each reference used 1,536 starting bits, with at least 322 safe bits throughout. The fixed 128-bit control lost its error guarantee at tick 220 on A and B and 252 on C and D. The [candidate patches](patches.csv) give 749 zeros of the bilinear interpolation, all resolved. Both [115 tests](../115-protect/) passed on every terminal box. Thus the exact winding cannot change afterward on this mesh. The argument concerns this particular time and space discretization.

Regenerate with `python run.py 121` from the project root. The trajectory records use the [119 format](../119-launch/README.md#reproduce-and-audit). The [checker](check.py) rebuilds the masks, relations, rational weights and rank witnesses, then checks the trajectory summaries and final boxes. The second command also recomputes the full reference trajectories independently. It is required for verification from launch. Both checks passed on all four launches.

```sh
python -B experiments/121-decks/check.py --details
python -B experiments/121-decks/check.py --replay --details
```
