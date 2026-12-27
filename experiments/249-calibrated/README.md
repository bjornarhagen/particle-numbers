# 249 · A test for three calibrated readings

**Two calibrated readings can agree on different crossing times.** The agreement can be exact even for arbitrarily high consecutive frequencies, with genuine finite values at both positions. If either a common positive scale or a common offset is unknown, three readings can also agree. These are unconditional conclusions within the [232 wave family](../232-subsequences/).

Three calibrated readings would identify the time if **σ<−2.6** at the original launch. Here σ is the derivative of the ordinary cost L_g with respect to λ=T/(4π), divided by the positive coefficient a of its leading frequency variation. A pilot gave about −3.035. **This study does not verify that derivative.** The conditional result requires a rigorous bound for the continuous wave, including the change in its crossing time and its response to the allowed velocity variations.

| What the observer knows | Consecutive readings proven insufficient | Sufficient under the stated conditions |
|---|---:|---|
| Scale and offset | 2 | 3 if σ<−2.6 |
| Just one of them | 3 | 5 by [245](../245-five/). Four remain open here. |
| Neither | 4 by 245 | 5 by 245 |

All costs are [limiting optima](../226-restricted/), with the limits taken separately for each fixed frequency. The observer knows the launch family, frequency labels and allowed interval. These are existence results for sufficiently high frequencies. They give neither a starting index nor a direct experimental procedure for measuring the costs.

## Why the lower bound survives calibration

A frequency near a phase node can pass through the ordinary cost as the parameter varies. Put the first launch near this return for the first frequency, and the other launch near the return for the second. Each return has a nonzero slope. A [continuous adjustment](PLAN.md#fewer-readings-really-can-coincide) matches both readings. The two crossing times can approach distinct targets. With three readings one can instead put the returns at opposite ends and use a single unknown offset or scale to match the middle values.

## What calibration lets us test

Each launch has at least two ordinary readings in a group of three. Their common value L_g would be strictly decreasing under the derivative condition. The median would then give the time to within order 1/N plus the measurement error, where N is the first frequency.

For small enough errors, a second launch explaining the same data would also have to match at the positions ordinary on both lists. Those equations constrain the possible phases. We found just three candidate bounds on −σ for distinct limiting phases. The [calculation](PLAN.md#why-three-calibrated-costs-should-work) includes the case where just one list approaches an exceptional phase.

| Limiting exceptional positions | Largest compatible −σ, approximately |
|---|---:|
| Adjacent | 2.51614043 |
| Opposite ends of the triple | .95089949 |
| Only one list approaches a node | .96004440 |

Both exact arithmetic implementations checked all seven signed equations, with no missed [forecasts](controls.csv). Thus 2.6 excludes every case. As a stress test, 2.5 falls short at the adjacent positions. The leading equations there are consistent with the value near 2.51614. That consistency alone would not imply that two real launches match.

Once distinct phases are ruled out, a shared ordinary reading decreases at a rate bounded away from zero between the surviving candidates. The [last argument](PLAN.md#uniform-error-bounds) then gives exact identification at zero error under the derivative condition. With positive errors up to ε in original cost units, the worst possible uncertainty is proportional to ε for all sufficiently small ε. This includes fixed error budgets and errors shrinking with N.

## Replay

With the earlier data available, use `python run.py 249` and `python -B experiments/249-calibrated/check.py --details`. The [constants](constants.csv) include the signed shifts and [the plan](PLAN.md#prior-calibration) describes the exploratory derivative estimate separately.
