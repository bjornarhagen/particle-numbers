# 144 · Why two zeros can leave no change in winding

**A local reflection explains the opposite signs.** The squared distance from its axis predicted all 13 new onset decisions. Direct distance predicted seven. At spacing 1/56, doubling only the time step changed zero events to two. The net change in winding from the pair was always zero.

This numerical study follows the unexpected pair in [138](../138-refine/). We kept the window |x−116| ≤ 1, 42 ≤ t ≤ 43 fixed. The [plan](PLAN.md) specifies the launch, two forecasts and all 26 trials. The [event table](events.csv) has 34 roots, none on the boundary. No cell remained unresolved.

## What a reflection forces

On the full ring A, the initial velocity has marks in slots 0,7,10,12,16,18. The last four give a symmetric profile about 116. On the short ring B we retained these four and the same background. Assuming the smooth solution in [138](../138-refine/README.md#smoothness-and-the-reach-of-the-pulses), the continuum dependence cones of this window lie entirely in [72,160]. The initial fields agree there, so A and B give identical continuum solutions throughout the window.

On B reflection fixes u and u_t and reverses u_x at reflected locations. The determinant of (u_t,u_x) has opposite signs at regular mirror zeros. They occur together and cancel in the signed count. On the axis u_x vanishes, ruling out a regular zero there. This imposes a pairing **if there is a regular zero**. It gives no proof that the continuum solution has one.

The discrete stencil can propagate beyond the physical cone. Still, in all comparisons at q = 56,57,64 the observed events on A and B agreed to better than 10⁻⁸ in location and time. Deleting mark 10 from B removed both events at 57 and 64. That test changes both symmetry and pulse content, so it cannot identify a necessary mark.

## Why use the square

For an even smooth field the leading spatial change at the axis is u_xx (x−116)²/2. With y = (x−116)² the zero equation locally has two independent real variables t and y if u_t and u_xx/2 are independent. Passing from negative to positive fitted y then gives two possible spatial locations instead of none.

We used two old measurements in 138 to forecast y and t as affine functions of 1/q². The predicted boundary was near q = 56.23. This uses a surrogate for the fine limit and treats q as a resolution label. It gives no exact critical parameter. Here h = 1/q, the time step is h/5, and the grid shift is half a cell.

| q | Forecast y | Fitted y near axis | Observed distance | Event time |
|---:|---:|---:|---:|---:|
| 55 | −.004505 | −.005597 | none | — |
| 56 | −.000828 | −.001732 | none | — |
| 57 | +.002656 | +.001921 | .043816 | 42.814697 |
| 58 | +.005962 | +.005376 | .072918 | 42.811130 |

In the axis fit we used just the nearest two nonnegative distances. The eight fits, including the grid through the axis, all gave one solution with the forecast sign, error under .002 and absolute sine of the derivative angle above .76. **Negative y belongs only to the fitted equation.** Even for positive y it uses different interpolation from the event detector. At q = 58 the squared distance of the bilinear root differs from the fitted y by about .0000584.

On the 13 fresh symmetric tests the direct distance forecast predicted a pair every time. It missed six absences. On all seven pairs the absolute distance errors were below .0086 using the square, versus .0127 to .0647 using the direct fit. Both models recover the calibration run at q = 64. The squared model also passed the .004 squared distance and .02 timing bounds on all three tests with time step 2h/5. At q = 54,56,58 this produced a pair in every case. The forecast uses a separate time step correction from 138.

## What a shifted grid changes

At a quarter cell shift, reflection sends the grid to a different one at three quarters. The left event was negative and the right one positive. Changing shifts reversed the temporal order. Both events still fell in a single time step. A count on time layers alone would miss this brief separation.

| q | Time step | Absolute split | Independent replay |
|---:|---:|---:|---:|
| 57 | .003509 | 2.7142 × 10⁻⁹ | 2.7133 × 10⁻⁹ |
| 64 | .003125 | 9.5620 × 10⁻⁸ | 9.5621 × 10⁻⁸ |

Both splits were smaller than the general replay tolerance of .000002. We therefore added a direct replay report of these differences. Both shifts cleared the predeclared 10⁻⁹ lower bound in both calculations. This comparison measures sensitivity to the calculation order. It gives no rigorous rounding bound.

## Reproduction

Run `python run.py 144` from the repository root to generate the tables. Run `python experiments/144-mirror/check.py --details` for the scores and independent local root equations on the saved data. Add `--replay` for the independent velocity update, rectangle search and timing diagnostic. The full replay passed all 26 windows. The tables retain [trial counts](trials.csv), [event cells](events.csv) and [axis probes](probes.csv).
