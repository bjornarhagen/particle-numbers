# 176 · A gain and a loss vanish together at one time edge

**The pair in [165](../165-fold/) meets at tick 1,848 on bond 2,938.** Exactly one gain setting in the interval tested does this. Each event has a nonzero one-sided derivative right up to the shared edge. The time between events goes to zero linearly with distance in gain from the transition.

This result concerns the exact discrete recurrence and its bilinear interpolation. The control parameter q multiplies just the pulse at slot 1 of the 27-slot ring 127Y of [142](../142-hidden/). The stored [search center](search.csv) q₀ is the rational number in the last row. Put I = [q₀−2⁻²⁵⁶, q₀+2⁻²⁵⁶]. The unique critical gain q★ lies within 2⁻²⁵⁷ of that center. To 16 places it is **0.9728143648187181**.

## The events on each side

Cover the rectangle in tick units [1,780, 1,940] on bonds 2,890 through 3,009. All times below are in ticks and each statement holds throughout the indicated part of I.

| Gain | Bond 2,938 | Bond 2,939 |
| --- | --- | --- |
| q < q★ | No zeros | One gain |
| q = q★ | One shared zero at 1,848 | One gain |
| q > q★ | One gain just before 1,848, one loss just after | One gain |

Both events on bond 2,938 are within 1/256 tick of 1,848. The other gain is between 1,878+103/256 and 1,878+104/256. No other zero occurs in this rectangle. The [cell test](cells.csv) excluded all 19,197 other cells and the remaining portions of these three.

The extra gain and loss on the high side cancel. The net local change is +1 on either side. The two roots can be arbitrarily close in time while still occupying consecutive integer steps. This mechanism explains a change in the length of a temporary excursion. It leaves the difference in permanent winding between the endpoints q=0 and q=1 to be explained separately.

## Why the time separation is linear

Call the two endpoint values of a bond A and B. A zero on that bond requires their determinant D to vanish and their dot product to be nonpositive. A strictly negative dot product at the root ensures the spatial zero is unique and internal. In our two short time strips the dot product stays strictly negative. The determinant increases toward the shared edge on the earlier strip and decreases afterward. Its values at the outer ends are strictly negative.

At the shared instant D increases strictly with q. The [central residual test](margins.csv) places its zero in the central half of I. A rising and a falling root therefore exist exactly on the higher-gain side. Their time derivatives of D determine their signs. At q★ the left and right derivatives differ, so we assign no ordinary signed Jacobian to the shared zero.

Each separate linear interpolation in time extends smoothly past the edge. The root of each extended determinant has slope −D_q/D_t. The [one-sided calculation](PLAN.md#one-crossing-and-the-count-on-each-side) gives

    4410.3137514 < lim (time of loss − time of gain)/(q−q★) < 4410.3137515

as q decreases to q★. This comparison uses continuous times in grid units.

## What was checked

The four Newton corrections picked q₀. They have no role in the certificate once that exact rational value is specified. A single 512-bit fixed-point calculation gives the [reference field and gain derivatives at the test vertices](nodes.csv). On the [full time record](trace.csv) the accumulated error growth factor has binary logarithm below 122, within the budget of 160. The reference tangent magnitude stayed below 38. Controlling the derivative on the whole interval gives a uniform field error below 2⁻²³⁸. The weaker error control in the plan fails the derivative test.

Run `python run.py 176` from the project root. The command `python -B experiments/176-edge/check.py --details` audits the edge from saved bounds. Add `--replay` to recompute every layer from the exact launch and exclude all other cells independently. The replay bounds the determinant and dot product as quadratic polynomials in time using their Bernstein coefficients.

The interval I is very narrow. Even the disputed binary64 row 114 in [165](../165-fold/sweep.csv) is about 5.25 × 10⁻¹¹ below q★ and outside it. The result does not settle that particular trajectory or establish uniqueness on a wider sweep. A change of grid or interpolation could alter the mechanism.
