# 182 · The late signal arrives after the integer changes

**The two waves already have different windings about 63 time units before the monitored window separates by .005.** That window contained seven extra events in the original [slot intervention](../155-stencil/). At these pulse strengths, a local measurement there tracks a much later signal. This rejects our proposed ordering. We have yet to locate the earlier change.

## Nine switches across the sample

On the same 27-slot launch, scale only slot 1 by q=j/64. Keep the original calibration. Read winding at tick 6,000, time 150. The [65 numerical answers](sweep.csv) include both expected endpoints and two unexpected winding values.

| Final winding | Values of j | Count |
| ---: | --- | ---: |
| −2 | 0–33, 39–41, 49 | 38 |
| −3 | 34–38, 42–48 | 12 |
| −1 | 50–53, 55–57, 60–64 | 12 |
| 0 | 54, 58–59 | 3 |

All terminal chords stayed at least .977 from zero. The 12 runs with winding −3 exceeded the .75 energy target. The maximum was .923351 rounded up. The other 53 passed. We cannot infer a permanent winding from these binary64 estimates. The exact [endpoint proof](../181-basin/) allows intermediate outcomes.

Take winding at 1,688 and add just the signed count in the [local window of 165](../165-fold/). This misses 15 of 65 windings at 1,940 and 18 at 6,000. Taking the **whole** winding at 1,940 misses five terminal values, j=49 through 53. Around 165's lower transition, j=62,63,64 all end at −1. The appearance of two opposite changes there gives no net change between those samples.

## Two clocks

The last sampled −2 to −1 step was j=49 to 50. All 32 [bisections](search.csv) returned −2 or −1 with terminal H below .75. The final midpoint was q₀=423503255033/549755813888, about .77034793327. This procedure finds adjacent **finite-time** answers. It need not find the first boundary from either endpoint in 181.

For each pair q₀±10⁻ᵖ, the lower launch ended at −2 and the upper at −1. The first disagreement always reversed at least once. We use the first tick **after the last agreement** through tick 6,000 as the winding clock. Only p=6 and 9 followed the [predicted sequence](PLAN.md#find-a-candidate-transition) of both at −2 immediately before the separation and then −2 and −1 throughout. The second clock measures half the RMS field difference on 193 sites centered at 2,960, spanning x=179 to 191. It uses the first rise to .005, interpolated on a .25 time grid. One time unit is 40 ticks.

| p | Returns to agreement | Last separation | Window reaches .005 | Lag |
| ---: | ---: | ---: | ---: | ---: |
| 5 | 2 | 51.625 | 113.509 | 61.884 |
| 6 | 1 | 54.275 | 117.209 | 62.934 |
| 7 | 1 | 59.000 | 120.672 | 61.672 |
| 8 | 1 | 60.275 | 124.643 | 64.368 |
| 9 | 1 | 64.100 | 128.391 | 64.291 |
| 10 | 1 | 68.100 | 131.973 | 63.873 |

Changing the threshold to .002 or .01 preserves the delay in every [comparison](controls.csv). The center and curvature test gave **no valid dip fit** in any of 64 [samples](profiles.csv) near the p=6 window crossing. The shape and growing-mode comparisons therefore have no support there.

## What the forecasts measured

Wrapping the [92 dip](../92-saddle/) around length 216 gave a predicted background phase gradient −.04421313 and growth rate .67428599. The phase equation has one root on the selected interval. The derivative of the residual in the [plan](PLAN.md#three-rates-fixed-before-looking) is 216−2√2/[(1−p²)√(1−3p²)] there, strictly positive. This is a model for one possible shape on the ring.

Use p=6 as the anchor and score p=7,8,9. The [absolute timing errors](forecasts.csv) below show the mean and maximum in equation time units.

| Forecast | Last separation | Window reaches .005 |
| --- | ---: | ---: |
| Wrapped dip | .853 / 1.310 | .530 / .938 |
| Zero phase gradient | .830 / 1.328 | .565 / .990 |
| Extrapolate p=5 to 6 | 1.550 / 2.075 | .119 / .236 |
| Fixed local rate | 3.328 / 5.441 | unavailable |
| Integrated local rate | unavailable | unavailable |
| Local derivative in q | 55.390 / 56.318 | .0021 / .0036 |

The wrapped dip met the 1.5 tolerance for both clocks. It failed the stronger comparison for both. Zero gradient did slightly better for winding, and straight extrapolation did better for the window. The derivative in q predicted the local timing closely even at .002 and .01, with worst errors below .0024 and .0014 respectively. At the earlier winding clock the same local derivative gave forecasts over 53 time units late. A good prediction of local field growth can coexist with poor information on when the integer changes. The p=10 stress test is listed separately in the table file and excluded from the scores.

## Reproduction and numerical sensitivity

Run `python run.py 182`, then `python -B experiments/182-saddle/check.py --details`. Add `--replay` for the independent real-coordinate recurrence, ray crossing counter, rate and timing tests.

The replay agreed on all terminal windings, bisection decisions, offset histories and timing comparisons within the planned tolerances. At the midpoint alone, **tick 2,921** gave −2 in the archived history and −1 in the independent run. Both had −1 at tick 2,922 and thereafter. The offset histories determine the two clocks. The midpoint field and its derivative supply some forecasts, and the independent checks of those forecasts passed. The one-tick discrepancy leaves the precise midpoint history unresolved in this study.
