# 67 · When more pushes make a cloud quieter

**Sixteen weak pushes made the cloud ring. Another sixteen at the same spacing nearly silenced it.** Each push arrived about 1/32 of a cycle late. The first sixteen contributions to the breathing motion covered half a turn in phase. Over thirty-two pushes they covered a full turn and nearly canceled.

We changed the direction of a rotating field by the same small angle pattern each time. The cloud was free between pushes and after the last. We measured how much charge flowed in and out of radius 12 during the late oscillations. The charge in the whole cloud stayed nearly constant.

## How much quieter?

The breathing period predicted for the main profile was 786.42 time units. We used a delay of **811** for both trains on both grids. The table gives the standard deviation of the enclosed charge Q12 over the late record. The last column divides this by the predicted variation for that many perfectly timed pushes.

| Grid spacing | Pushes | Predicted period | Q12 variation | Fraction of full response |
| ---: | ---: | ---: | ---: | ---: |
| 0.25 | 16 | 786.42 | 0.010364 | 63.06% |
| 0.25 | 32 | 786.42 | 0.0000939 | 0.29% |
| 0.125 | 16 | 785.99 | 0.010181 | 61.94% |
| 0.125 | 32 | 785.99 | 0.0006722 | 2.04% |

The absolute variation fell by a factor of **110 on the main grid and 15 on the fine grid**. The reference scale in the last column doubles with the number of pushes. A small period change shifts the point of cancellation. The large reduction held up. Its precise size was sensitive to resolution.

For comparison, with a delay of 786.4 on the main grid, doubling the number of pushes from 16 to 32 **doubled** the variation from 0.01655 to 0.03310. Reducing the extra delay by half, from 811 to 798.7, restored about 63% of the full 32-push response.

## A prediction with no fit to the train

We took the vibration frequency σ from the linear equations of [37](../37-spectrum/). A single weak push sets the scale and phase of the response, as in [38](../38-ringing/). We fitted a constant and a sinusoid at that fixed frequency on the single-push record from time 4,000 up to 10,000. Let C be its complex coefficient, so the oscillation is Re[C exp(iσt)].

If the disturbances add linearly, the first of N pushes has been ringing for (N − 1)D time units when the final push arrives. The last push has just started. With sⱼ the sign of push j, sum the contributions at that instant.

```text
S = (1/N) Σ sⱼ exp[iσ(N − 1 − j)D]      j = 0, …, N − 1
predicted oscillation at time t after the last push = Re[N C S exp(iσt)]
```

This predicts a phase as well as an amplitude. At delay 811 on the main grid the 16-push prediction was S = 0.0621 + 0.6344i. A separate fit to the observed late oscillation, divided by N C, gave 0.0604 + 0.6335i. At a half-period delay, changing just the signs reversed whether the pushes canceled.

| Nominal spacing in periods | Signs | Pushes | Predicted amplitude fraction | Observed amplitude fraction |
| ---: | --- | ---: | ---: | ---: |
| 1/2 | Same | 16 | 0.00003 | 0.00031 |
| 1/2 | Alternating | 16 | 1.00000 | 1.00018 |
| 137/144 | Same | 16 | 0.26445 | 0.26616 |
| 1 | Same | 16 | 1.00000 | 1.00004 |
| 1 | Alternating | 16 | 0.00006 | 0.00009 |
| 33/32 | Same | 16 | 0.63740 | 0.63638 |
| 33/32 | Same | 32 | 0.00038 | 0.00283 |
| 3/2 | Same | 16 | 0.00009 | 0.00025 |
| 2 | Same | 16 | 1.00000 | 1.00005 |

These are magnitudes of the complex coefficients at σ for w = 0.988 on the main grid. The first table uses the full recorded variation, which can include other frequencies and partial cycles. The rational spacing 137/144 followed the same phase rule as the others. We supplied the timing. The experiment tests a forced response in one cloud. It cannot show spontaneous frequency selection or phase locking between clouds.

## Where the prediction failed

We compared entire waveforms from time 10,000 up to 16,000 after the final push. We removed the mean of each record. For weak pushes we divided the root mean square error by N |C| / √2. This scale stays finite even when S is zero. The [planned limit](PLAN.md) was 5% of that scale.

* All 43 weak Q12 comparisons passed, including five single-push checks and the reserved profile w = 0.984. The largest error was 2.38% for a single push. For the 38 repeated weak trains it was below 0.39%. All planned high and low response tests passed.
* At the center, the magnitude of the rotating field missed the 5% limit on both single-push records at w = 0.984. Errors there were about 5.15%. Every repeated weak train passed this separate test.
* **All four stronger trains failed.** We increased the individual push by a factor of 100 and scaled the linear forecast accordingly. The Q12 waveform errors were 108% and 113% at the nominal period, and 42% and 37% at 17/16 of a period, on the main and fine grids respectively. At the latter timing the main-grid variation reached 42% of the full scale where the weak train gave only 0.20%. The weak response cannot be extrapolated to this drive strength.

## Reproduce

Run `python run.py 67` to regenerate the [measurements](series.csv) and [trials](trials.csv). The [driver](drive.py) uses the equations and time update of [17](../17-radial/). Each kick rotates both time layers of v by ±ε r²/(100 + r²), with ε = 0.0001 or 0.01. This preserves local adjacent-layer charge. The sum of absolute local changes at any kick stayed below 10⁻¹³. The largest sampled relative imbalance in total charge plus absorption was below 1.2 × 10⁻¹³. A phase gradient can supply energy even when charge is unchanged.

We used steps of 0.1 and 0.05, outer radius 320, and a fourth-power damping ramp from radius 240 to 0.6 at the edge. Extending the radius to 512 changed the weak 16-push Q12 variation at a one-period delay by less than 0.01% on the main grid. The [plan](PLAN.md) lists all 47 runs and time rounding. Series times start immediately after the final kick. The `sum` columns give S, the `re` and `im` response columns give the fitted gain relative to full coherence, and `rms` and `error` give the normalized variation and waveform error. The [checker](check.py) independently uses a geometric series, direct trigonometric projections and the earlier frequency table to verify the forecasts and the saved data. It does not rerun the spatial evolution.
