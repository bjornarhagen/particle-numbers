# 47 · Do the narrow collision windows survive a change of solver?

**All 36 predictions on the main grid held at the original cutoff. Seven of the 16 outside probes then reached the separation detector between times 240 and 420.** Six of those seven had exactly the meeting count of the neighboring window. The boundary of a window depends on how long we watch.

We tried to break the forecasts of [33](../33-zoom/) in three ways. We changed the numerical method, moved closer to each predicted edge and kept observing after the original detector fired. This tests the same four selected features of the real φ⁴ model in [29](../29-windows/). The initial choice of features still comes from earlier scans.

## Frozen predictions

Use the two interior edge speeds from [the brackets in 33](../33-zoom/bands.csv) at spacings 1/8, 1/16 and 1/32. For each edge take the zero-spacing intercept of a + b h⁴ + c h⁶. Equivalently, weight those three speeds by (1, −80, 1024)/945. This is an estimate of the continuum edge under the original detector rule. We did no new search or recentering.

For a predicted interval of width W and center v₀, launch at v₀ + f W. Test f = 0, ±0.40, ±0.48, ±0.52 and ±0.65. The five interior probes should reach X = 6 after the target meeting count by time 240. All four exterior probes should fail to reach it in that time. For seven meetings, each ±0.48 and ±0.52 probe lies only 5.75 × 10⁻¹⁰ from the nearest predicted edge.

| Target | Predicted center | Width × 10⁹ | Correct by 240 | Time at X = 6 for f = −0.52 | Time for f = +0.52 | Interior probes at X = 12 by 420 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 0.188048203815 | 30,184 | 9/9 | 365.31 after **five** meetings | — | 5/5 |
| 5 | 0.187992822382 | 2,273 | 9/9 | 264.83 | 270.59 | 3/5 |
| 6 | 0.187982975416 | 343.2 | 9/9 | 250.58 | 252.39 | 3/5 |
| 7 | 0.187981908712 | 28.75 | 9/9 | 248.24 | 249.00 | 3/5 |

The table uses spacing 1/32 and walls launched from ±8. A dash means no ordered passage by 420. None of the eight ±0.65 probes reached X = 6 by 420. The decimal places in the centers specify the test speeds. The three-point fit alone cannot establish their continuum accuracy.

## What remains unresolved?

Count a meeting at each downward zero crossing of the central field, requiring recovery above 0.5 before counting again. After recovery, require upward zero crossings at X = 4, 5 and 6 in order. Continue to X = 12. A new meeting resets the sequence. Interpolate each crossing within the time step.

Of the 20 interior probes, 14 reached X = 12. The six exceptions were the probes at ±0.48 in each of the last three windows. **None had a new meeting by 420.** If they kept their last measured average speed from 5 to 6, their arrival times at 12 would be 431–448. This estimate is only a check on the observation length. Slow separation and eventual return both remain possible. No later meeting was recorded after any X = 6 passage, including the seven delayed passages. Even passage at X = 12 cannot establish permanent escape.

Two controls used the same absolute speeds.

* At spacing 1/48, all nine probes for seven meetings repeated both detector classifications. Passage times at 6 and 12 changed by less than 0.021. At f = +0.65 the total meeting count by 420 changed from 11 to 12. Neither run reached 6.
* Launching from ±10 preserved all four center predictions. The delay at 6 agreed with the extra travel time 2/v₀ within 0.00001. This tests a change in initial distance only at the centers.

## Independent integration

Use the equation and boosted pair of 29 with a reflection plane at zero and fixed vacuum −1 at 256 and beyond. The time step is h/5. The widest initial separation leaves a path of 490 units from a wall center to the outer boundary and back to X = 12 at continuum speed 1. The earlier solver used a sixth-order spatial difference and fourth-order time step.

For the new eighth-order second derivative, sum uᵢ₊ⱼ + uᵢ₋ⱼ − 2uᵢ at j = 1 through 4 with weights (8064, −1008, 128, −9)/(5040 h²). These weights give the correct second moment and cancel the fourth, sixth and eighth moments.

For sixth-order time stepping let A drift the field at fixed momentum and B kick the momentum at fixed field. Compose seven symmetric drift–kick–drift steps, each with half drifts, using relative lengths

```text
a, b, c, 1 − 2(a + b + c), c, b, a
a =  0.78451361047755674
b =  0.23557321335935821
c = −1.1776799841788703
```

We obtained the coefficients by matching the series to exp(t(A+B)). Each ordered product of m drift and kick operators must have coefficient 1/m! through degree six. Starting at (0.78, 0.24, −1.18), three least-squares Newton steps with a centered difference of 10⁻⁶ for the Jacobian gave the values above. The largest sampled relative energy drift in the 49 runs was below 10⁻¹². Small energy errors alone cannot guarantee the meeting count.

Run `python run.py 47` to regenerate [results.csv](results.csv). `outcome240` records the count at the first passage by 240. `count6` and `t6` use the first passage by 420. `t12` requires the same excursion. `late_t6` records the first qualifying passage after 240 and `return_time` the first new meeting after the original passage. Zero marks an absent event. `python verify.py` checks the expansion through degree six, the spatial moments, sampled vacuum stability, frozen speeds and detector results.
