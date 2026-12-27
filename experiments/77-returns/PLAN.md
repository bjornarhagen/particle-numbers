# 77 · Does a chain of scales predict near returns?

Use the published [61](../61-golden/) data. We saw these trajectories and 61's earlier return results before designing this test. Freeze the scoring before computing the new predictions. The holdout is temporal. There are no new physical runs.

## What repeats?

At each peak of a cloud's central amplitude the field points in a direction. Let φ be its unwrapped phase in turns. From peak zero, the angular return distance at lag j is

```text
D(j) = distance of φ(j) − φ(0) to the nearest integer.
```

Keep each lag whose distance is strictly smaller than all earlier positive lags. Lag one always qualifies, so omit it from scoring. A hit requires the **exact lag**. Also compare the level D and elapsed physical time at each predicted lag. These are recurrence scales, with no assumption that a cloud stores a digit.

Use the last 161 detected peaks for each of 61's 18 pushed launches and three detectors. Train only on the first 32 intervals, with their endpoint as peak zero. Hold out the following 128 intervals. This split uses the end of the record for alignment. Require a start after 20,000 and report intervals outside 250–700 or with dip below 2 × 10⁻⁷ as unresolved. Preserve all rows, including challenges that fail. Distinguish the two extra-push launches and locate the extra push relative to the split.

## Four forecasts

Take x as the fractional part of the mean unwrapped turns over the 32 training intervals. Generate a chain by repeating

```text
a = floor(1/x)
x ← 1/x − a
q_next = a q + q_previous
```

Start with denominators 0 and 1. Stop at zero remainder or the first denominator above 128. Omit duplicate 1. Use the denominators as predicted record lags and the training mean period to forecast elapsed times. For the distance at j, reduce j times the **original** angle to its distance from an integer.

For a rigid rotation the link is [best approximation of the second kind](https://arxiv.org/abs/0912.1997). Check the chain against an exhaustive modular scan using the same step, including synthetic rational rotations through denominator 128. Treat stored decimal inputs as exact for this comparison. This identity cannot establish that the physical steps stay fixed.

Compare to the same algorithm with (i) the last eight training intervals for both means, (ii) 61's independent linear carrier / breathing ratio and period 2π/σ, and (iii) a constant 0.38196601125010515 turns with the 32-interval timing estimate. No model sees test peaks to tune its angle, period or tolerances.

## Tests

* Primary cases are the ten main launches with 61's two-unit sampling and 80-unit smoothing half-window. Require all resolved, pooled precision and recall both at least 80%, mean absolute return-distance error at predicted lags below 0.01 turns, and mean absolute time error there below 0.10 simulation time units. Repeat separately for the alternate detectors. Report successes, misses and extra records per launch, record spacings, and the challenges separately. Compare all four forecasts on the same observations.
* For the 32-interval forecast set ε to the absolute difference between the two 16-interval training means in **unwrapped** turns. If cumulative drift at j is bounded by jε, then the predicted distance errs by at most jε. Report how often the premise and the distance bound hold. Against the previous predicted minimum, a gap larger than 2jε preserves the record decision if the premise holds at every lag through j. Test the decision both with and without that premise, and retain every small-gap case. Earlier drift is an estimate and supplies no physical bound on later drift.
* Compare performance at lags 2–32 and 33–128, and compare the actual record sets on both grids at matching parameters. Periodicity or a good short prediction alone cannot establish a preferred base, an exact irrational step or a scale hierarchy inside the cloud.
