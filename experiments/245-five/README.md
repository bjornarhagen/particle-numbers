# 245 · Five consecutive costs suffice. Four can agree exactly.

For consecutive high frequencies with **one unknown positive scale and one unknown offset**, the minimum number of ideal measurements is **five**. Four admit two launches whose true crossing times stay a fixed distance apart, even when all four costs exist and the measurements are perfect. This holds on an arbitrarily small fixed neighborhood of the original [156 launch](../156-persist/), for all sufficiently large starting frequencies N.

Each cost is an optimum from [226](../226-restricted/) in the limit of vanishing RMS allowances. A launch has its own crossing time T before the further changes used to define the costs. The family varies one sine amplitude near 2. The observer knows the model, the frequency labels and the allowed parameter interval. The calibration is common to the whole list. Two competing explanations can use different calibrations.

If each original cost has an error at most ε≤1/N² before scaling, the worst possible uncertainty from five readings is proportional to ε, down to exact identification at ε=0. The proof establishes existence. There is no effective starting N or finite measurement procedure here. How many readings suffice when both calibration constants are supplied remains open in this study.

## How two different launches can match

At most one reading in the group can come from a phase very near an integer. There the cost can change rapidly. At an ordinary frequency it stays near a common value L_g. A near-integer phase can also give **the ordinary value**. In [the near-node formula](PLAN.md#four-genuine-costs-can-be-indistinguishable) this return occurs at a finite point where the cost is strictly increasing and the ratio defining it stays finite. At the reference launch the return lies between −3.401 and −1.516 in the scaled coordinate. The pole lies farther left, below −4.297.

| Frequency | First launch | Second launch |
|---|---|---|
| N | Tunable near the return | Ordinary |
| N+1 | Ordinary | Ordinary |
| N+2 | Ordinary | Ordinary |
| N+3 | Ordinary | Tunable near the return |

The middle two readings have the same order in both lists. A positive scale and an offset can match them exactly. Vary the first launch slightly to match the first reading as well. That adjustment depends continuously on the second launch. Then varying the second launch brings the last reading through equality. The [proof](PLAN.md#four-genuine-costs-can-be-indistinguishable) uses the smooth limits of the actual cost functions to control both adjustments.

We can aim the two launches at any two distinct interior times in the allowed interval. Their calibrations can be kept arbitrarily close to the identity by choosing two sufficiently close targets. In a separate example aimed at the same target, the calibration difference vanishes and the times differ by about 4π·.162796/N. In units where the middle readings are set to 1 and 0, the extra fifth readings in this example differ by a quantity tending to **.17881252** to the displayed precision.

## Why five work

Two candidate explanations initially share at least three ordinary positions. Ratios of their differences remove both calibration constants. These ratios force their phases close enough that any two exceptional positions must coincide. This leaves at least four common ordinary positions, possibly with a gap.

For λ=T/(4π) the phases depend on the fractional part of Nλ. To fix its integer part we use the [242 cancellation](../242-trace/) of quadratic errors in the cross ratio. A correction for the four different frequencies can be made in the same units for both candidates. The offset difference remaining after matching the ordinary positions is small enough to disappear at first order.

Here are upper bounds on the leading coefficient of N times the possible difference in λ at the reference launch, after that correction. The threshold needed to distinguish neighboring integers is 1.

| Gaps between shared positions | Upper bound |
|---|---:|
| 1,1,1 | .550 |
| 1,1,2 or 2,1,1 | .711 |
| 1,2,1 | .358 |

All leave room for nearby parameters and vanishing higher-order errors. Doubling the allowed noise pushes some upper bounds above one. This calculation then loses its guarantee. It gives no counterexample at twice the noise. Once the integer is fixed, a final ratio has a derivative of order N with constant sign on the remaining short interval. That gives the stated error proportional to ε.

## Checks and limits

The [constants](constants.csv) and [controls](controls.csv) check the coefficient bounds above. In eight [synthetic comparisons](aliases.csv), all four entries matched after calibration, at least one raw entry differed each time, and the fifth normalized discrepancy always exceeded .131. These comparisons use simple linear functions near the return to test the endpoint algebra. The proof for the nonlinear wave comes from the [plan](PLAN.md) and its cited continuum estimates.

Use `python run.py 245` with the earlier data available, then `python -B experiments/245-five/check.py --details` for independent arithmetic replay.
