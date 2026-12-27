# 165 · Two events meet at the boundary between time steps

**The predicted smooth collision inside one cell failed.** In the test that reduced one pulse, a gain and a loss approached opposite sides of time 1,848. Near the transition, halving the remaining change in pulse strength would give roughly half the event separation under the better model. Both local Jacobians stayed well away from zero.

These are numerical results for a bilinear interpolation of the discrete wave. At the original launch [142](../142-hidden/) separately certified the integer signs, ticks and bonds. The altered pulse strengths, fractional coordinates and threshold estimates below use binary64 calculations.

## Moving one pulse

Start from 127Y, with marks at 0,1,9,16,17,19. Multiply the pulse at slot 1 by q while keeping the original mean subtraction and gain fixed. In the [selected window](PLAN.md#intervention) the three events at q=1 are as follows. Time is measured from launch, in ticks. Position is measured in grid spacings.

| Sign | Time | Position | Change of time per unit q | Change of position per unit q |
| ---: | ---: | ---: | ---: | ---: |
| +1 | 1839.62647 | 2937.94777 | −143.396 | −28.058 |
| −1 | 1854.70980 | 2937.56793 | +136.556 | −37.958 |
| +1 | 1867.67452 | 2939.40082 | −385.621 | −42.066 |

The derivatives come from differentiating the wave update and solving the linearized equation at each zero. Reducing q pushes the first gain later, the loss earlier and the last gain later. Thus the timing prediction separates the two gains by their motions. At q=1 the loss is actually closer to the **later** gain. At q=63/64 it is closer to the **earlier** one.

For a decrease of 2⁻¹⁸ the [linear forecasts](tangent.csv) reduced the error of predicting no motion by factors of about 93,705, 39,544 and 14,254, respectively. Changing the step from 2⁻¹⁶ to 2⁻¹⁸ divided all three errors by about 16. Even with a 2⁻¹⁰ change, the three factors over a no-motion forecast exceeded 150. Each match to a same-sign event was unique. Altering slot 9 instead produced no measurable movement in this arithmetic at any of the three steps. Both this contrast and the first-two-event forecasts pass the stated tests. We do not infer exact independence from slot 9.

## The first downward transition

The sampled [sweep](sweep.csv) had three events for q=63/64, 1 and 65/64. It had only one gain at both 62/64 and 66/64. The lower transition was the first qualifying departure when searching downward from one. Over the full sweep, counts of gains and losses in the fixed window varied as follows.

| j with q=j/64 | Gains | Losses |
| --- | ---: | ---: |
| 0–52 | 0 | 0 |
| 53 | 1 | 1 |
| 54–62 | 1 | 0 |
| 63–65 | 2 | 1 |
| 66–72 | 1 | 0 |
| 73–77 | 1 | 1 |
| 78–80 | 2 | 2 |

Bisection placed the lower transition near **q=.972814**. In all seven offsets on the three-event side, the loss was closest to the earlier gain. They were on the same bond 2,938, in the two cells meeting at time 1,848. The last gain was near time 1,878.4 on bond 2,939 and remained in the control on the other side. These comparisons use samples only. They do not identify branches at every intervening parameter. Events elsewhere can enter or leave the fixed window.

## Why the boundary matters

The interpolation agrees on the shared time edge. Its derivatives from the two sides can differ. Each local equation may have its own simple root, moving steadily toward the edge as q approaches a critical value. Two roots can then disappear together without the Jacobian on either side tending to zero. The alternative in the [plan](PLAN.md#which-pair-disappears) was a double root in a single cell. That would suggest a square-root separation and a vanishing Jacobian.

Fix both predictions using only the distance at 2⁻²⁰ from the bisection midpoint. The [distances](fits.csv) use the Euclidean norm of the two coordinates in tick and site units.

| Offset | Distance | Relative error, square root | Relative error, linear | Difference in integer ticks |
| ---: | ---: | ---: | ---: | ---: |
| 2⁻²⁰ | .00420562 | fitted | fitted | 1 |
| 2⁻²² | .00105141 | .999994 | .000003 | 1 |
| 2⁻²⁴ | .00026280 | 3.000811 | .000203 | 1 |
| 2⁻²⁶ | .00006564 | 7.008760 | .001095 | 1 |

The error sums were **11.00956 versus .001301**. At 2⁻²⁶, the smaller and larger absolute Jacobians had ratios .999972 and .999997 to their respective values at 2⁻²². The competing edge interpretation passes all three requirements for distance, geometry and Jacobians. The two integer readings remain one tick apart even as the continuous separation falls below .000066 tick. This explains why the duration measured by the grid can stay fixed near the transition.

## Numerical checks and limits

The two implementations both recovered the known synthetic controls for a collision in one cell and across a time edge, including empty cases on the opposite side. They agreed on event counts, signs and coordinates within .001 grid units at every coarse, tangent, fitted and opposite-side probe. During bisection the driver flagged two [events](events.csv) near the time boundary on row 111. The real-coordinate replay disagreed with the driver on row 114 at q=16712823527/17179869184. This sensitivity prevents an interpretation of the last bisection digits. The [plan](PLAN.md) distinguishes these points from the probes used in the comparison.

Generate with `python run.py 165`. Run `python -B experiments/165-fold/check.py --details` for the archived checks and add `--replay` for independent time stepping and root elimination in the other order. The replay also needs the 142 tables. The numerical evidence suggests a boundary mechanism on this mesh. It does not prove a unique crossing or a continuum singularity.
