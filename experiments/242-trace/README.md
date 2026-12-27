# 242 · Why direct rounding kept working

**Twelve consecutive high-frequency costs suffice.** [Study 239](../239-unwrap/) used 24 in two groups and predicted a failure when it dropped the second group. The simpler control never failed in the regular tests. An explanation emerged after that plan was frozen, before seeing its scores. In this study we proved the extra group can be removed for sufficiently high frequencies.

Use the [232](../232-subsequences/) family near the original launch. Let T be its crossing time and λ=T/(4π). For each frequency n, Lₙ is the limiting peak cost defined in [226](../226-restricted/). With errors at most 5/N² on the defined costs from N through N+11, the direct estimate has error O(1/N²) in λ. Arbitrary values or missing data at an undefined cost are allowed. With the full family known, compatibility gives exact identification for exact observations and error proportional to any smaller positive error budget.

These are inverse statements about **ideal access to the limiting costs**. Each cost requires a limit of optimizations with a vanishing velocity allowance. This study supplies neither a finite experiment to measure those numbers nor a minimum usable N.

## What cancels?

As the frequency rises, the costs mostly follow a cotangent profile. Near a pole that description can fail. Spacing of the phases ensures only one of twelve entries can lie too close to a pole. Divide the entries into three groups of four and use the middle of the three cross ratios. The cross ratios are unaffected by a common scale and offset. Taking the median tolerates one unreliable group.

The new step concerns the two good groups. Write t=cot(πnλ). The [trace proof](PLAN.md#the-exact-traces-give-one-more-order) gives

    Lₙ = ordinary cost + a t/n + (b+c₂ t²)/n² + O(1/n³).

The second correction matters because the error in λ will later be multiplied by N before rounding. We cannot even determine the sign of c₂ from the earlier bounds. Its interval runs from −73.469 to +13.350. Yet the first change of a cross ratio under **any quadratic correction** of the four cotangents is exactly zero. Expanding the four differences shows every individual cotangent entering twice with opposite signs. The remaining bias comes from using four slightly different values of n, together with observation errors.


## When rounding is safe

Call the first estimate E. For errors bounded by η/N², the [calculation](PLAN.md#which-part-of-the-bias-survives) gives N|E−λ| ≤ W(η)+O(1/N). Here are outward enclosures of that coefficient at the reference launch, rounded again for display.

| η | Lower | Upper |
|---:|---:|---:|
| 0 | .11007 | .11008 |
| 1 | .13089 | .17530 |
| 5 | .22160 | .48680 |
| 6 | .24593 | .57131 |

At η=5 the upper bound stays strictly below one half, with room for the vanishing errors and sufficiently small changes in the launch. Ratios of successive differences recover the fractional part of Nλ within O(1/N), allowing for wraparound. Rounding the difference between NE and that fractional estimate therefore recovers the right integer. Dividing by N gives the extra factor of 1/N in precision. At η=6 the enclosure is inconclusive. These are sufficient bounds for this method. They do not locate the first possible ambiguity.

## Trying to break the cancellation

All 252 [synthetic groups](trials.csv) had a defined inverse and all [forecasts](controls.csv) passed independent arithmetic replay. We used seven starting phases. At each one we tried zero error and all sixteen choices of the error signs at the allowed extremes. Then we inserted an extra cubic term 32t³/n² with no observation error. This deliberately changes the mathematical form of the cost. It leaves a nonzero contribution in the first variation.

| N | Largest ordinary angular error × N, upper bound | Largest ordinary first-order discrepancy, upper bound | Largest cubic angular error × N, lower bound |
|---:|---:|---:|---:|
| 4,096 | .48209 | .02012 | 9.35 |
| 16,777,216 | .48167 | .00000493 | 10.37 |

The discrepancy compares N times the relative change of the cross ratio to its predicted first-order term. The synthetic arithmetic tests the estimates and demonstrates sensitivity to a different correction. The [trace argument](PLAN.md) is what rules out that correction for this wave.

## Replay

With the earlier data available, use `python run.py 242` and `python -B experiments/242-trace/check.py --details`. The [constants](constants.csv) include the unabridged outward enclosures.
