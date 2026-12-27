# 236 · Count rises to read a crossing time

**The fraction of increases between consecutive high-frequency costs recovers T/(4π).** Here T is the time of the single crossing of the original [156 wave](../156-persist/). The method tolerates errors of size 1/n in each cost at frequency n, once n is sufficiently large. This result applies to the exact launch, including if T/(4π) is rational.

Start with the single-frequency test in [226](../226-restricted/). Its cost is the limiting least peak change times the RMS allowance outside the chosen frequency needed to reach winding below −2. The allowance outside that frequency tends to zero faster than the total allowance. First take these small-budget limits at each index. Counting rises in the resulting sequence is an inverse problem. It does not give a procedure for measuring these limiting costs in a finite experiment.

## How the time enters

Set λ=T/(4π), about .3876. Each new frequency advances the phase by λ of a cycle. Away from integer phases, the leading change from the ordinary cost in [230](../230-resonance/) is proportional to cot(πnλ)/n. It decreases until the phase wraps around to the start of the next cycle. Then it increases.

A near-integer phase can put the increase one step early. Looking at the two comparisons around such an index explains why the **count** still works. The adjacent costs are both close to the ordinary value. A central value above both or below both still gives one rise and one drop. Trouble requires a special alignment at which the middle value is close to its neighbors, or the measurement is undefined. The [proof](PLAN.md#pair-the-comparisons-near-a-phase-node) converts these cases to two precise conditions on rational approximations to λ. Only a bounded number can occur between N and 2N, independently of how large N is.

Thus in N comparisons the rise count is Nλ plus a bounded error. Missing or arbitrary entries at undefined costs are included. Each extra erasure can affect two comparisons. The unknown bound on the count error prevents us from giving a guaranteed accuracy at any specific N.

## Two forecasts failed

Here are the [actual comparisons](actual.csv) for blocks from frequency N to 2N. The added error widens the existing certified interval at index n by 1/n in each direction.

| N | Phase wraps | Rises | Individual disagreements | Possible rises with added error |
|---:|---:|---:|---:|---:|
| 4 | 2 | 1 | 3 | 1 to 3 |
| 8 | 3 | 3 | 4 | 2 to 4 |
| 16 | 6 | 6 | 4 | 6 to 7 |
| 32 | 12 | 12 | 6 | 12 to 13 |

For N=32 we forecast at most four individual disagreements. **There were six.** They occur in three pairs centered at n=36, 49 and 54. The following check after scoring uses the [phase bound](../232-subsequences/constants.csv) and [226 intervals](../226-restricted/bands.csv).

| Index | Fractional phase, approximately | Central cost | Both neighbor costs below |
|---:|---:|---:|---:|
| 36 | .9536 | .808 to .893 | .361 |
| 49 | .9923 | .587 to .680 | .352 |
| 54 | .9303 | .377 to .606 | .363 |

In each case the rise comes before the wrap and the drop at the wrap. This gives exactly three rises over those six comparisons. The count gives 12/32=.375 even though the phase is about .3876. Converting back to T gives about 4.71 instead of the much more accurate [183 estimate](../183-slips/) near 4.8707084491.

We also forecast that at least sixteen comparisons would become inconclusive with the added error. **Only one did**, between 54 and 55. The certified gap there is about .0151 against a combined extra allowance about .0367. Every other certified gap in the block exceeds its own extra allowance by more than .0089. We had overestimated the vulnerability of these particular comparisons.

## How much noise is too much?

Let each error at frequency n be at most η/n. We can bound the critical coefficient by **1.55404 < η★ < 4.69436**. Below η★ the count estimate holds. Above η★ some allowed errors force extra rises on a positive fraction of steps, so the estimate can fail. Equality is open. Any fixed positive absolute error allowance will eventually permit this failure.

The coefficient depends on the wave's response and the smallest ordinary downward step. A rational λ could shift that smallest step slightly. The denominator bound in 230 limits the relative effect to less than 4 × 10⁻¹¹. The much wider remaining uncertainty comes from estimating the response of the wave.

## A second test needs twelve costs

For each of three consecutive groups of four, form a [cross ratio](PLAN.md#a-second-estimator-with-only-twelve-observations) of the costs. This combination of differences cancels the leading common offset and scale. At sufficiently high indices the median of the three approaches 1/(4 cos²(πλ)), about 2.09037. Only one group can contain an entry too close to a phase node. Here the rate O(1/N) for the median needs errors O(1/n²) in the inputs.

All six [finite blocks](robust.csv) gave bounded median intervals. The earliest excluded the target. The others contained it, but none pinned it down within .05. Synthetic tests with exact rational cotangents and one missing or corrupted value passed. When the phase repeated every four steps, each group could lose an entry and the method failed as predicted. These synthetic tests check the algebra only.

Run `python run.py 236` then `python -B experiments/236-ordinal/check.py --details` after verifying 221, 226, 230 and 232. The [checker](check.py) reconstructs the synthetic cotangents as ratios of complex components. In [actual.csv](actual.csv), −1 means an unresolved comparison. In [robust.csv](robust.csv), “close” requires agreement within .05 on actual data or 100/N on synthetic data. See [constants](constants.csv) and [controls](controls.csv) for all forecasts, including both misses.
