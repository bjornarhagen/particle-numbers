# 70 · How closely can we time a cancellation?

**One time step changed the outcome.** In the fine-grid repeat of [67](../67-drive/), adjusting the delay to the cloud's own measured period reduced the late variation by a factor of 81. We then tried to improve that timing by rounding each kick separately. This changed just one interval out of 31. The remaining variation **increased by 50%**.

That was a failure of our [prediction](PLAN.md). Rounding the absolute times gave a smaller residual than rounding the delay in four of five weak comparisons. Compared with keeping the original spacing, it improved the result at least fivefold in only two of five.

## What we measured

Each push rotated the complex field by a small angle that varies with radius. At each grid setting, we first gave the cloud just one push of size 0.00001. We measured the resulting oscillation of charge inside radius 12, Q12. We used this record alone to estimate the period P and the size and phase of the response. The trains received N positive pushes. For a pure sinusoid, a spacing of D = P(1 + 1/N) distributes their contributions evenly around one turn and makes the sum zero.

We tested three clocks. **Fixed** keeps the same physical spacing across grids. **Delay** rounds D to the nearest solver time step on each grid, then repeats this interval. **Clock** rounds each scheduled time jD independently. The last method keeps every kick within half a time step of its target.

The table gives **absolute standard deviations of Q12, multiplied by 10⁶**, in the interval from time 10,000 up to 16,000 after the last push. Each push has size 0.00001. The first three rows repeat the profile of 67. The last two use the reserved combination of a different profile and 24 pushes.

| Profile w | Grid | N | Measured P | Target D | Fixed | Delay | Clock | Fixed / clock |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.988 | Main | 32 | 786.4152 | 810.9907 | 2.190 | 2.190 | 0.956 | 2.29 |
| 0.988 | Fine | 32 | 785.9896 | 810.5518 | 60.266 | 0.743 | 1.113 | 54.15 |
| 0.988 | Wide | 32 | 786.4152 | 810.9907 | 2.144 | 2.144 | 0.866 | 2.48 |
| 0.986 | Main | 24 | 540.3995 | 562.9161 | 0.880 | 0.880 | 0.438 | 2.01 |
| 0.986 | Fine | 24 | 540.6143 | 563.1399 | 15.226 | 0.953 | 0.443 | 34.34 |

The fixed delays were 811 and 562.9. On the main and wide grids they already matched the rounded delays. We kept the duplicated decisions in the table and reused the identical trajectories. With two push strengths, 30 scheduled tests used 24 distinct trains.

For pushes of size 0.0001 as in 67, switching from fixed to clock reduced the fine-grid residual at w = 0.988 from 672.16 to 82.52 in the table's units. The main grid gave 93.90 and 81.15. Adjusting the timing removed most of the large grid difference. At w = 0.986 on the main grid, however, clock gave 14.90 against 5.24 with the fixed spacing.

## Can a single push predict the leftover motion?

We made two predictions before evolving each train. One summed copies of the fitted sinusoid. The other summed copies of the **whole measured single-push record**, including any transient motion. Each copy starts at its scheduled kick. We multiplied the sum by the ratio of the push sizes.

We compared waveforms after removing each window mean. For response coefficient C measured from one calibration push, the reference scale B is N |C| / √2 times the push-size ratio. It is the root mean square of a sinusoid if every contribution adds in phase. The planned tests used two different denominators.

* **Error compared to full response.** For the weaker trains the largest root mean square error of the whole-record prediction was 0.0267% of B, below the planned 0.1% limit. The corresponding sinusoid error reached 0.0432%. For the five clock schedules, dividing push size by ten reduced the late whole-record error **as a fraction of B** by factors of 9.26 to 9.83. That trend is consistent with a contribution roughly quadratic in push size. Two strengths cannot determine the power.
* **Error compared to the small remaining signal.** We required less than half the error of predicting no variation. The whole-record prediction passed 11 of 15 weak schedules, or 8 of 12 distinct trains. Only 2 of 5 clock schedules passed. At the larger strength, just 2 of 15 passed, both on the fine grid with fixed spacing. Those counts were the same in the earlier window from 4,000 up to 10,000 and the later window.

A small error compared to what the cloud *could* have done can exceed the entire signal that it actually produced.

## Why did a better clock sometimes do worse?

We examined this **after seeing the reversal**. In the second row of the table, delay used 810.55 every time. Clock changed only the interval between the 14th and 15th pushes to 810.60. This moved all 18 later pushes by one solver step. The phase of even a small remaining oscillation matters near cancellation.

Write the observed centered waveform as the single-push sum plus a residual. On switching to clock, the predicted standard deviation fell from 0.452 to 0.428 in the table's units. The residual waveform changed by only 0.064% of its previous root mean square. But its correlation with the forecast changed from −0.523 to +0.397. The two contributions partly canceled in one case and reinforced each other in the other.

As a diagnostic we reused the measured delay residual with the clock forecast. That gave 1.1130 against 1.1129 observed. In all ten profile, grid and strength comparisons, this reuse gave the late standard deviation within 0.12%. It uses an extra measured train. It neither identifies the physical origin of the residual nor predicts it from one isolated push.

The timing is also sensitive to the calibration window. Fitting the first half of the single-push window alone gave D = 810.55013 instead of 810.55179 on that fine grid. With the shorter calibration the two rounding rules schedule exactly the same kicks. No extra evolution was needed to check that case.

## Reproduce

Run `python run.py 70` to regenerate [trial summaries](trials.csv), [individual pulse times](pulses.csv) and [Q12 traces](series.csv). The [driver](cancel.py) uses the grids and damping of [67](../67-drive/). The main and wide time steps are 0.1, the fine step is 0.05. For each single push we use a Hann-windowed Fourier peak to start a sinusoid fit on [10000, 46000), refining the rate by least squares. We compare the fitted rate with the linear prediction of [37](../37-spectrum/) only afterward. For shifted records we interpolate four consecutive samples with a cubic. The largest sampled relative error in charge plus absorption was below 1.8 × 10⁻¹³.

The trial columns `early` and `late` are unscaled standard deviations. Columns ending in `_sine` or `_trace` report waveform error divided by `full`, the scale B. The [checker](check.py) independently finds a stationary point of the fit error, rebuilds every pulse schedule, uses forward differences to reconstruct the cubic interpolation and verifies the post hoc comparisons. These finite-window measurements cannot establish complete silence or a universal lower bound.
