# 38 · Which clouds keep ringing after a weak push?

**Two clear cases ring at the predicted frequency for the entire late record.** At w = 0.988 and 0.982, a constant-amplitude sinusoid at the frequency from [37](../37-spectrum/) predicts the last 8,000 time units with less than 0.4% relative error in both large boxes. A third case at 0.978 looks promising. Closer to the edge the frequency alone is misleading. Even a rapidly fading signal can give a sharp peak.

We started with the compact rotating profiles of [16](../16-profiles/). The parameter w labels a stationary solution. The actual rotation rate on the time grid is 2 asin(w dt/2)/dt. The gap Δ is the extra angular frequency needed for the upper sideband to propagate in vacuum. Experiment 37 predicts a trapped radial vibration at frequency σ below Δ down to w ≈ 0.97647 on the main grid.

## What the time records show

We imposed opposite phases ±ε r²/(100 + r²) using [17](../17-radial/). Each saved signal is the difference between the two runs divided by 2ε. This estimates the linear response and cancels changes even in ε. The table uses ε = 0.0002, h = 0.25, dt = 0.1 and box radius 1536.

We measured charge inside radius 12 (Q12) and the magnitude of the rotating field at the center. For each signal we subtracted its own window mean and measured root mean square (RMS) amplitude. The early, middle and late windows cover [1000, 5000), [10000, 14000) and [20000, 24000). These ratios measure oscillation amplitude in Q12. They do not measure the fraction of the cloud or energy left.

| w | Gap Δ | Predicted σ | Q12 peak | Late / early RMS | Late / middle RMS |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.988 | 0.012015 | 0.007990 | 0.007986 | 0.986 | 0.985 |
| 0.982 | 0.018022 | 0.017337 | 0.017334 | 1.029 | 1.004 |
| 0.978 | 0.022027 | 0.021980 | 0.021965 | 0.731 | 0.988 |
| 0.9765 | 0.023529 | 0.023529 | 0.023527 | 0.344 | 0.740 |
| 0.974 | 0.026032 | — | 0.026049 | 0.104 | 0.480 |
| 0.970 | 0.030036 | — | 0.030047 | 0.044 | 0.402 |
| 0.940 | 0.060071 | — | 0.060075 | 0.028 | 0.393 |

A dash means 37 found no trapped breathing mode. At w = 0.940 the Q12 peak still lies within 0.000004 of the gap while the RMS falls by a factor of 36.

### Where the peak loses its meaning

The peak is the largest Fourier amplitude from t = 8000 through 24000, after mean subtraction and a Hann window. Zero padding to 65,536 samples gives a frequency spacing of 0.00000959. The measured full widths at half power are much larger, about 0.00056 in both large boxes. We count the contiguous bins at or above half the peak power. The digits in the table locate a maximum on this grid. They give no comparable ability to separate two nearby lines.

At 0.978 the predicted separation Δ − σ is only 0.0000472. At 0.9765 it falls to 0.0000000176, less than one radian of relative phase in 50 million time units. The predicted spatial decay length there is about 5,330, over three times the largest box radius. These runs cannot decide whether a very weak trapped component eventually survives at 0.9765.

We save one point every 10 time units. Angular frequencies above π/10 can alias into the sampled band. The center is particularly sensitive to fast oscillations. At 0.9765 its strongest sampled peak is 0.26970 while Q12 peaks at 0.02353. Q12 averages over the inner region and follows the expected low frequencies more closely in these cases. Both signals have the same sampling limit.

## Can the first half predict the second?

We fitted two coefficients A and B over 8000 ≤ t < 16000, then held them fixed through t = 24000. The error is the RMS prediction error divided by the standard deviation of Q12 response over the second interval. The frequency ν and exponent p were fixed for each candidate,

```text
response(t) = (t/8000)^(−p) [A cos(νt) + B sin(νt)].
```

| w | Constant at σ | Constant at Δ | t^(−1/2) at Δ | t^(−3/2) at Δ |
| ---: | ---: | ---: | ---: | ---: |
| 0.988 | 0.016% | 100% | 100% | 100% |
| 0.982 | 0.285% | 99.7% | 99.4% | 99.1% |
| 0.978 | 9.65% | 48.6% | 49.1% | 67.5% |
| 0.9765 | 30.2% | 30.2% | 0.80% | 46.1% |
| 0.974 | — | 89.8% | 49.2% | 24.4% |
| 0.970 | — | 121% | 72.8% | 10.8% |
| 0.940 | — | 124% | 76.4% | 14.4% |

At 0.978 the late amplitude levels out and the trapped-frequency forecast wins, even though the spectrum cannot separate it from the gap. At 0.9765 a slowly fading oscillation at the gap wins in both large boxes. Its forecast error is 1.76% at radius 1024.

The powers are exploratory choices made after seeing the RMS ratios. One motivation comes from waves near the vacuum threshold, where the frequency shift from Δ starts at order k² in radial wave number k. Waves with k up to order 1/√t then accumulate only order-one relative phase. A weight roughly constant in k over that range gives a contribution of order t^(−1/2). A weight proportional to k² gives t^(−3/2). We have not derived the actual weights for the coupled fields.

Averaging the squared envelopes alone over the sampled windows gives late / early RMS ratios of 0.336 and 0.0281 respectively, close to the 0.9765 and 0.940 runs. These finite-window matches cannot establish a long-time decay law. A mixture of a trapped signal and waves leaving the cloud is also possible.

## Controls

The treatment of the outer region matters. The two smaller boxes damp the fields quadratically over the last quarter of the radius. The larger boxes use a fourth power starting at radius 240. Both ramps reach 0.6 at the boundary. The comparison changes both the size and the damping profile.

| Late / early RMS in Q12 | Radius 320 | 512 | 1024 | 1536 |
| --- | ---: | ---: | ---: | ---: |
| w = 0.988 | 0.986 | 0.987 | 0.986 | 0.986 |
| 0.978 | 0.930 | 0.589 | 0.733 | 0.731 |
| 0.9765 | 0.591 | 0.436 | 0.339 | 0.344 |
| 0.970 | 0.892 | 0.748 | 0.037 | 0.044 |
| 0.940 | 0.342 | 0.905 | 0.025 | 0.028 |

The smaller boxes can make a fading response look persistent. Even at 1024 and 1536 the smallest late amplitudes still differ appreciably in relative terms.

At radius 320 we repeated the seven shared cases with both h and dt halved. Q12 window amplitudes changed by less than 1.8%. Separately, halving ε changed each complete normalized history by less than 0.004% in relative Euclidean norm. These checks do not test grid refinement or kick strength in the larger boxes.

Run `python run.py 38` for [48 paired trials](trials.csv) and [both response histories](history.csv). `RING_BOX=short` selects radii 320 and 512. `RING_BOX=long` selects 1024 and 1536. The default covers all four. `python verify.py` checks all 115,248 samples, recomputes the RMS values and peaks, checks the predictions against 37 and repeats the forecasts. The small nonzero initial Q12 response comes from measuring charge across two adjacent time layers. The recorded charge balance error includes charge absorbed at the boundary.
