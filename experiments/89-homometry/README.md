# 89 · Identical pairs of readings can hide a different winding

> [Correction in 95](../95-chords/) · A corrected distance calculation raises the robust count from 52 to 53 out of 384. The original report follows.

**In 52 of 384 comparisons, two launches with matching initial two-point statistics left different signed windings.** Each of those 52 differences survived three spatial grids, a shorter time step and spatial reflection. We found examples on 8, 12 and 13 slots. A forecast built from separate runs with three pulses improved on the two-pulse forecast but missed every [target for improvement](PLAN.md#tests-that-could-fail).

## One extra turn on 13 slots

Take a ring of length 104. Divide it into 13 slots of length 8 and number them from zero. Place four identical pulses in the marked slots. Use the seventh-degree pulse from the [plan](PLAN.md#inputs-and-controls), damping .06 and root mean square angular velocity 1. The initial field is 1 everywhere, so the initial winding is zero. Both launches have energy 52.

| Launch | Marked slots | Forecast from pairs | Forecast through triples | Measured turns | Reflected turns |
| --- | --- | ---: | ---: | ---: | ---: |
| A | 0, 1, 3, 9 | 0 | −1 | −1 | +1 |
| B | 0, 2, 5, 6 | 0 | 0 | 0 | 0 |

This is **group 274**, trials 19636–19645, the smallest tested strength giving a robust difference on 13 slots. On the finest grid, A and B have the same net changes through time 13.95. A then loses one turn at 13.975 and regains it at 14.95. Its last slip, at 22.85, takes it to −1. B has four later changes that cancel, the last at 24.275. The table gives windings at 320, unchanged through 640. The times mark the ends of solver steps.

The triple forecast has a simple account of this example. On the finest grid the only three-pulse subset of A with nonzero final winding is {0, 1, 9}, at −1. Two subsets of B contribute, {0, 2, 5} at +1 and {2, 5, 6} at −1. All smaller subsets end at zero here. The signed sum matters. Counting all slips or taking absolute values loses cancellations.

## What the launch measurements miss

Choose an origin uniformly around the ring. For any separation, the joint distribution of the two initial velocities is identical in A and B. The reason is that each nonzero ordered slot separation appears exactly once in either pattern. At a fixed position within a slot this fixes the counts of occupied–occupied, occupied–empty, empty–occupied and empty–empty pairs. Averaging over that position covers arbitrary separations. The argument also works for the matched but nonuniform counts on 8 and 12 slots.

It follows that the spatially averaged autocorrelation agrees at every lag. By Fourier transformation, all Fourier magnitudes agree. Equivalently, every **translation-averaged quadratic** measurement of the launch agrees. Fourier phase, an observation with a known origin, or a third sample can distinguish the inputs. For instance A contains a mark with marks one and three slots ahead. B has none. Matching power alone would give the quadratic result. Matching all velocity pairs is stronger.

The 13-slot choice makes the arithmetic particularly clear. Four marks give 12 ordered differences between distinct marks. Covering each nonzero lag exactly once needs 13 slots and gives every nonconstant Fourier mode of the binary mask power 3. The pulse modifies that spectrum. Doubling the labels modulo 13 maps A to B while changing which marks are neighbors. The equation still couples adjacent spatial sites. Arbitrary relabelings need not preserve its solutions.

| Slots | Four-mark masks with a partner beyond rotation or reflection | Ordered triple offsets with different counts in our pair | Stable comparisons | Robust differences |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 16 | 24 | 103/128 | 11/128 |
| 12 | 48 | 48 | 119/128 | 21/128 |
| 13 | 52 | 48 | 118/128 | 20/128 |

All 52 such masks on 13 slots cover every difference once. **A composite size also works.** On 21 slots we counted 42 five-mark masks with complete coverage. We ran no field evolutions at 21. Circumference, filling fraction and mark order change across the three tested ring sizes. These data give no isolated effect of primality.

On 8 slots the two masks are translated complements. The applied velocity is proportional to the product of mask and pulse minus a constant. Complementing the mask adds a position-dependent term to the sign reversal because the pulse varies inside the slot. Reversing all velocities exactly would instead conjugate the solution and reverse the winding. The actual mirror control reflects the whole continuous input, including the pulse shape. This reverses the orientation of the spatial phase sum. We require the reflected winding with the opposite sign before calling a difference robust.

## Which results held up?

The [test](PLAN.md) required all ten full runs in a comparison to agree after correcting the reflected signs, no unresolved changes, no slips after 120 and minimum late chord magnitude at least .7. A chord joins adjacent complex field values. All 3,840 full runs had their last recorded change by time 67. The 384 comparisons split into 52 stable differences, 288 stable ties and 44 failures.

* **25 failed grid agreement.** In group 342, for example, the finest grid gave (0, −1) and the coarsest gave (−1, −1). At the middle spacing, halving the time step changed (0, −1) to (−1, −1). Comparing the middle grid and its reflected input gave the required sign reversal in all 384 comparisons.
* **19 more failed only the late chord test.** All 109 offending runs had zero final winding and damping .16. There is a numerical caveat below. We kept the failures.
* With the symmetric pulse, 11 of 96 pairs differed robustly, seven on 12 slots and four on 13. On 8 slots the symmetric pulse and reflection-symmetric masks gave zero in all 320 full runs, including the runs that failed the chord check. The three directional pulse families gave 12, 13 and 16 differences out of 96 each for cubic, seventh-degree and sharp quintic pulses. At slot width 8 their RMS second derivatives before normalization were .441, .642 and 1.466. The symmetric quintic gave .259. These changes also affect the shape of the launch.
* Damping .06 gave 48 differences out of 192. Damping .16 gave four out of 192. Slots of length 8 gave 34 out of 192 and slots of length 16 gave 18 out of 192. These are counts on the chosen grid of settings. Adjacent strengths, mesh repeats and different tests of the same masks are related.

### A late chord can be numerically misleading

The [inherited distance calculation](../72-slips/ring.cpp) first checks whether the closest point is an endpoint. Otherwise it divides the absolute determinant by the chord length. For almost identical complex numbers the floating-point test can pick the wrong branch. A synthetic example is

    u = (.9878865354729939, .15517793989857323)
    v = (.9878865354729938, .15517793989857326)

The double-precision calculation returns .24253562503633297. The triangle inequality gives a lower bound of .9999999999999998 from |u| − |v − u|. The same low reading recurs in the saved minima. The individual edges giving those minima were not saved, so we cannot assign this explanation to particular runs. The late magnitude test is separate from the oriented slip and final winding checks.

## How far do smaller launches predict larger ones?

We evolved every smaller subset with the same velocity background and normalization as the full pattern, reusing translated copies. Their total energy and charge can change. All forecasts were saved before running the full patterns. For Bⱼ equal to the sum of the windings over all subsets of size j, including multiplicities, the two estimates were

    F₂ = B₂ − 2B₁ + 3B₀
    F₃ = B₃ − B₂ + B₁ − B₀.

F₂ must agree for the two patterns. F₃ can distinguish them. Both have short guarantees because an update reaches only one neighboring grid site. Until a single bond can see more than j marked slots in its initial dependence interval, higher contributions cancel in the subset sum. See the [cutoff derivation](PLAN.md#a-prediction-that-expires). We checked every protected time step, including time zero. The 559,104 F₂ checks and 1,247,232 F₃ checks all passed. This part follows from stencil locality.

Beyond those cutoffs 858 of 2,304 full histories on the three main grids departed from F₂ at least once through 320, and 456 departed from F₃. The earliest A/B winding difference was at time 5.475 in group 35 on the finest grid. Its common two-pulse guarantee ended at 3.175. In 166 of 384 settings at least one main grid showed a difference at some time. Many differences vanished again.

| Test at time 320 | Result | Required |
| --- | ---: | ---: |
| Exact F₂ on both patterns and all main grids | 261/384 (68.0%) | Baseline |
| Exact F₃ under the same rule | 288/384 (75.0%) | ≥80% |
| Gain | 7.0 percentage points | ≥10 |
| Correct signed difference from F₃ in the robust examples | 21/52 (40.4%) | ≥75% |

The 44 failed comparisons are in the denominator. Each signed residual F − F₃ measures the contribution requiring all four slots in this subset expansion. Of 2,304 individual main-grid outcomes, 297 residuals were nonzero, 127 positive and 170 negative, spanning 72 settings. In group 279 both residuals were −2 on all grids. The predicted difference was correct while both windings were wrong. In group 276 F₃ predicted (0, 0) and the result was (0, −1). Thus the successful example in group 274 does not justify a general three-pulse rule.

## Reproduce and inspect

Run `python run.py 89` with NumPy and a C++17 compiler. The [driver](homometry.py) uses the [72 solver](../72-slips/ring.cpp). Run `python -B experiments/89-homometry/check.py --details` to list every comparison, its signed residuals and first winding differences.

* [trials.csv](trials.csv) contains 16,896 subset runs and 3,840 full runs. [changes.csv](changes.csv) stores groups of five integers for each recorded step with a patch, in order of tick, positive and negative triangle counts for the first diagonal, then the two counts for the other diagonal. Multiply tick by the time step. Both accumulated signed counts agreed with all direct winding samples, taken every step through 120 and every four time units thereafter. No ambiguous patch was recorded.
* [forecasts.csv](forecasts.csv) contains both predictions and the last protected ticks k2 and k3. [snapshot.csv](snapshot.csv) gives final angles at eight vertices per slot, rounded to 10⁻⁸ radians. Positive projections throughout each arc keep its phase in one open half-plane. The oriented angle sum and the signed phase jumps across the branch cut then recover the winding. All 3,840 compact readings agreed with the full-grid result.
* The [checker](check.py) reconstructs the mask and launch statistics, reads the signed changes and recomputes the cutoffs and forecasts. The largest power discrepancy divided by maximum power was below 9.06 × 10⁻¹⁶. Maximum energy ledger error was below 3.21 × 10⁻¹⁰. Peak absolute charge differed from its initial magnitude by less than 7.34 × 10⁻¹¹. Recomputing omitted field values, event corners or within-arc minima requires rerunning the solver.

This tests a deterministic ring equation over finite times. It shows that complete information about pairs of launch readings can miss a lasting difference in signed winding on the tested grids. It gives neither a continuum guarantee nor a mechanism for physical elementary particles.
