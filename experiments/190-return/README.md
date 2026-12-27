# 190 · The early change is across the seam

**The winding comparisons in [182](../182-saddle/) separated near x=39. The original window was centered at x=185.** The timing of the late signal across the ring agrees much better with travel near speed one than with a uniform delay or immediate propagation at the outer stencil speed of 2.5.

This study uses the same twelve numerical launches at q₀±10⁻ᵖ and a separate wave at q₀, with q₀=423503255033/549755813888. Time is in equation units, 40 ticks to a unit. The ring has length 216. Site j has coordinate j/16 relative to site zero.

## Find the location before reading the signed events

At q₀ compute Z, the derivative of the field with respect to the pulse gain. At time 50 the largest |Z| was at site 614, **x=38.375**. Over 99.83% of the squared norm lay within distance six of that point. The fraction was above 99.88% at each of the six final separations. We had guessed x=32 or x=122 from the earlier observed lag alone. The peak falls within the proposed radius of 12 around the first guess.

The two winding sequences in each pair agree again after their first disagreement. We call the first tick after their **last** agreement through tick 6,000 the final separation. At each of these steps exactly one event occurred across both waves. Each is within .8 spatial unit of the derivative peak. For p=7, 8 and 10 the last separation is a loss in the lower launch. For the other three it is a gain in the upper launch.

| p | Bond at first difference | Bond at final separation | .005 at x=38.375 | Final separation | .005 at x=185 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 620 | 616 | 45.999 | 51.625 | 113.509 |
| 6 | 620 | 616 | 50.077 | 54.275 | 117.209 |
| 7 | 616 | 620 | 53.758 | 59.000 | 120.672 |
| 8 | 616 | 622 | 57.330 | 60.275 | 124.643 |
| 9 | 622 | 624 | 61.167 | 64.100 | 128.391 |
| 10 | 625 | 626 | 64.689 | 68.100 | 131.973 |

Each [local clock](clocks.csv) is the first rise of half the RMS field difference over 193 sites to the specified threshold, interpolating samples spaced .25 apart. At the new center it always precedes the separation. The old center is 69.375 units away by the shorter path across the seam. Its clock consistently lags the new center by about 67 units. See the [signed cells](slips.csv) and [pair summaries](offsets.csv).

## What one trajectory predicted

At each center replace half the RMS difference of the two perturbed launches by 10⁻ᵖ times the RMS of Z. Use that prediction directly, with no fitted time offset. At .005 it predicted the crossings at the source within .00004 and at x=185 within .0051 on p=6 through 9.

At 27 slot centers there were 108 opportunities across the same four pairs. Every observed arrival was predicted and every missing arrival was also absent in the prediction through time 150.

| Threshold | Observed and predicted | Both absent | Mean time error | Worst time error |
| ---: | ---: | ---: | ---: | ---: |
| .002 | 98 | 10 | .00055 | .00446 |
| .005 | 95 | 13 | .00306 | .02009 |
| .010 | 94 | 14 | .01201 | .09052 |

The earlier and later perturbations p=5 and 10 are controls outside these scores. The prediction requires the reference field and its derivative through the measurement time. It gives an efficient estimate of the paired response, without predicting the future from the early peak alone.

## How well does a travel time explain the lag?

Use the observed arrival T at x=38.375 and add the shortest distance to the target window, subtracting six units for its half-width. All 56 preselected .005 arrivals were present. These are fourteen slot centers per pair, seven in each direction. The [plan](PLAN.md#travel-test) fixes the same targets for all comparisons below. Each entry is a mean absolute error.

| Timing rule | All 56 | Decreasing x | Increasing x | Old center alone |
| --- | ---: | ---: | ---: | ---: |
| T plus distance to window | 2.049 | 2.270 | 1.828 | 3.771 |
| T alone | 40.049 | 38.645 | 41.453 | 67.146 |
| Use last separation in place of T | 1.870 | 1.738 | 2.003 | 1.013 |
| Speed 2.5 | 24.849 | 24.095 | 25.603 | 41.796 |
| Full distance to center | 3.951 | 3.730 | 4.172 | 2.229 |
| Same T with origin at x=32 | 6.596 | 8.645 | 4.547 | 10.146 |
| Same T with origin at x=122 | 37.140 | 44.780 | 29.499 | 10.146 |

The speed-one rule passes the stated tests. Its mean error stayed below 2.1 even at the two other thresholds. Using the last separation as the starting clock did slightly better overall at .005. Study 182 already supplied the separation clock and old-center observations, so the wider spatial test is more informative. Timing alone cannot establish that the local zero causes the later departure.

## A weak fit to the proposed shape

Moving the test to the derivative peak yielded valid [dip fits](shapes.csv) on all 64 samples. The negative sign predicted from [92](../92-saddle/) gave mean relative field error 1.171 and mean absolute cosine .898 between Z and the growing mode. The positive sign gave 1.122 and .9004. Both signs beat their phase-direction controls, whose cosines averaged below .055. The mean absolute discrepancy in the phase gradient magnitude was .0922, above the .05 target.

Even selecting whichever sign fit the field better at each sample gave mean field error .393, almost twice the .20 limit. The selected sign was positive 33 times and negative 31 times. The strong concentration and accurate local sensitivity therefore coexist with poor agreement to the proposed stationary field.

## Verification

Run `python run.py 190` and `python -B experiments/190-return/check.py --details`. Add `--replay` for real-coordinate wave and tangent evolution, signed ray crossings and quadratic root tests. The independent replay passed, including the stress probe. The offset histories matched [182](../182-saddle/). We use only the derivative, field and peak location at the middle gain. That study's one-tick discrepancy on the middle winding is separate. All timing, fit and location results here are numerical and give no continuum velocity or permanence certificate.
