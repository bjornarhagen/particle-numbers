# 137 · Two retentions with opposite effects

**At retention 0.8566748838545… two different rings give exactly the same cubic readings forever. At 0.8975792943929… the same pair helps set the best possible separation.** Both results concern six marks on 27 slots. For the optimum we keep the first eighteen readings, with the same retention at every step.

The first number is the unique positive solution of r⁴+r⁵=1. The exact equation matters. Rounding that retention can break the tie. For a practical setting, **use 0.9**. It achieves over 99.66% of the best worst-case separation. [135](../135-margins/) verified that at 0.9 six decimal places in each normalized reading distinguish every rotation class on the specified rounding grid.

## See the cancellation at step thirteen

Put marks on two rings as follows. The last three positions are the same.

| Ring | Marked slots | Start of the only thirteen-slot word with both ends marked | Marks inside that word, including endpoints |
|---|---|---:|---|
| X | 0, 5, 8, 14, 17, 21 | 5 | 0, 3, 9, 12 |
| Y | 0, 3, 9, 14, 17, 21 | 9 | 0, 5, 8, 12 |

Read the current bit plus r times the previous bit, plus r² times the bit before that, and continue for t slots. Cube the result and sum over all 27 starts. Call the raw sum Pₜ. For comparisons divide by 27 Wₜ³, where Wₜ is the sum of the t weights.

The two raw sums agree for the first twelve steps for every r. At step thirteen, the [endpoint cancellation](../134-six/PLAN.md#a-single-exact-retention) leaves only triples using both ends. From the **last** position of each word, the two interior marks are three and nine steps back on X, four and seven on Y. The far endpoint is twelve steps back. Each triple enters the cube in six orders. Thus the difference is

    P₁₃(X) − P₁₃(Y) = 6 r¹² (r³ + r⁹ − r⁴ − r⁷)
                      = 6 r¹⁵ (1−r)(1−r⁴−r⁵).

When r⁴+r⁵=1 the two ways of placing the interior marks give the same weighted contribution. This is an irrational retention. The [full-lap result for positive rational retentions other than one](../134-six/README.md#every-positive-rational-retention-other-than-one-works-in-a-full-lap) still holds.

## Why a longer wait cannot help

The same factor 1−r⁴−r⁵ occurs in **every** comparison of triples with fixed endpoints during the first lap. The [coefficient table](terms.csv) records all 60 nonzero differences between the two rings' triple counts. Encoding the three gaps of each triple as exponents gives the [polynomial identity](PLAN.md#one-permanent-ambiguity) responsible for the common factor. Both programs verified that identity exactly.

After a full lap, any further window still has two endpoints. Intermediate marks now include repeated copies of the same slots. Group those copies by position on the ring. They give weighted repetitions of the two first-lap arcs between the endpoints. When positions coincide, the counts reduce to pair counts, which already agree. The [recurrence](PLAN.md#one-permanent-ambiguity) therefore gives equal readings for all lengths by induction. This last step is a written proof. It does not require simulating indefinitely.

## Why another setting is best

We measure the separation of two rings by their largest absolute difference among the first eighteen normalized readings. The smallest separation among all pairs is the worst-case margin δ. A setting is better when this margin is larger.

In 135 we predicted that maximizing the gap for the [pair that hides through seventeen slots](../126-gaps/) would work best. That prediction failed because X and Y above were even closer at the proposed setting. We used that failure to derive this follow-up. The two pairs impose different limits.

| Pair | Where its largest difference occurs near the optimum | Separation for 0.88 ≤ r ≤ 0.90 |
|---|---:|---|
| Reflected pair from 126 | 18 | 6r²⁵(1−r) / (27 W₁₈³) |
| X and Y above | 13 | 6r¹⁵(1−r)(r⁴+r⁵−1) / (27 W₁₃³) |

The first gap peaks near 0.891222 and then decreases. The second increases over the displayed interval. They cross at

    0.89757929439298 < r < 0.89757929439299.

Below the crossing within this interval, X and Y give a smaller separation than they do at the crossing. Above it the reflected pair gives a smaller separation than at the crossing. The reflected pair also excludes every setting outside the interval. The [proof](PLAN.md#a-sharp-upper-bound-from-two-pairs) checks the other readings of X and Y, so their thirteenth reading controls the comparison throughout this range.

Could another pair spoil this proposal too? We checked **all 10,966 rotation classes**. Only these two pairs attained the minimum at the crossing. This proves the unique optimum over 0 ≤ r ≤ 1. The exact maximum obeys

    0.000002607378691142 < δ < 0.000002607378691145.

With arbitrary additive errors, the [error threshold](../135-margins/README.md#what-six-decimal-places-buy) is half this separation. Strictly smaller errors guarantee unique recovery. These limits assume known retention and normalization. A different number of marks, observation time, noise model or measurement can give a different answer.

## Checks

The investigation began after scoring 135. In-memory pilots identified the two pairs and the crossing before the [plan](PLAN.md). The [driver](optimum.py) uses interval bounds for the competing polynomials and the [135 routines](../135-margins/margins.py) for direct readings. The [independent checker](check.py) proves polynomial signs by transforming the variable, then reconstructs the readings from endpoint counts at a nearby rational retention. Its bin test left three possible pairs. Direct comparison excluded the third, masks 1130657 and 1131013. The [derivative bound](PLAN.md#independently-exclude-all-other-pairs) covers the distance to the exact crossing.

In [intervals.csv](intervals.csv), each retention lies between p/q and (p+1)/q. The last two columns bound the minimum separation at that root in units of 10⁻¹⁸. In [terms.csv](terms.csv), u,v,s are successive positive clockwise gaps and `delta` is the count on X minus the count on Y.

Run `python run.py 137` and `python -B experiments/137-optimum/check.py --details` from the project root.
