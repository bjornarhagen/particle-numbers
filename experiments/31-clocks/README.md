# 31 · One period and one exponential growth time

**A compact cloud breathes. Its diffuse partner amplifies small changes. Close to the point where the two shapes meet, the first takes about 2π growth times to complete one cycle.** We measured the clocks separately on three-dimensional grids. A [direct linear calculation](../43-linear/) checks the result where timing tiny differences becomes unreliable.

## Why π and e appear together

At a charge δ above the minimum Q★ there are two nearby steady shapes. Write z for the displacement of their frequency parameter w from its value at the minimum. The approximation from [20](../20-fold/) is

```text
μ z_tt ≈ D (A z² − δ),        A = Q″(w★)/2.
```

The two equilibria lie near ±√(δ/A). The slope of the force has opposite signs there and the same leading magnitude. Write B⁴ = 4 A D²/μ². Small displacements from rest should follow

```text
compact     cos(σ t)       σ ≈ B δ^(1/4)      period T = 2π/σ
diffuse     cosh(λ t)      λ ≈ B δ^(1/4)      growth time = 1/λ.
```

A growing exponential multiplies by e in one growth time. The prediction Tλ → 2π follows from the leading equality of the two rates. The equations supply a reason to compare these two clocks. The constants enter through a full oscillation and our choice of the natural exponential. A doubling time would instead give a ratio tending to 2π/log(2).

## Measurements

On each branch start two copies, one displaced a little toward higher w and the other toward lower w. Match both charges to Q★ + δ. Measure the difference of their central magnitudes |v|, divided by its initial value. Repeat with the charge inside radius 12. The main grid has spacing 1, half-width 40 and time step 0.4. Below, j stands for δ = 4⁻ʲ.

| j | Period T | T divided by the time from 10 to 10e | Tλ from the center | Tλ from radius 12 |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 842.8 | 5.21448 | 5.22580 | 5.19693 |
| 3 | 1,803.7 | 5.96739 | 5.98035 | 5.98533 |
| 6 | 5,200.8 | 6.23323 | 6.24676 | 6.24650 |
| 8 | 10,425.8 | 6.26019 | 6.27378 | 6.27414 |
| 9 | 14,750.5 | 6.26525 | 6.27885 | 6.27870 |
| 10 | 20,862.9 | 6.26712 | 6.28073 | 6.28076 |
| 11 | 29,508.0 | 6.27088 | 6.28449 | 6.28454 |
| 12 | 41,716.8 | 6.26781 | 6.28142 | 6.28143 |

* **Time the compact branch.** Count a downward passage only after the normalized response goes from at least +0.3 to below −0.3. Average the linearly interpolated downward zero crossings within that passage. Use the time between the first two passages. Counting every downward crossing had mistaken small rapid ripples for whole periods in two of the original runs. We recomputed the table from the saved samples. The guards 0.1 and 0.5 give the same first two passages here.
* **Time the diffuse branch.** Interpolate in log amplitude to find the times of 10 and 10e. Call this interval L. A displacement from rest includes a decaying exponential as well as a growing one. For a pure cosh response, λ = [acosh(10e) − acosh(10)]/L. Consequently the raw T/L should approach about 6.26957. We also estimate λ with three different lags s from the identity x(t+s) + x(t−s) = 2 cosh(λs) x(t), which works for any mixture of the two exponentials.
* **Check the resolution.** The last two center readings straddle 2π. At j = 12 the initial difference in central magnitude is only 5.8 × 10⁻⁹. Twice the measured half-period is 41,745, about 28 above the measured full period. Agreement of the two observables does not remove this shared timing uncertainty. Use [43](../43-linear/) for the trend at these offsets.

## Reproduction

Run `python run.py 31` for all 28 comparisons. [Starts](starts.csv) give each pair's w, target charge, initial readings and maximum sampled charge error. [Series](series.csv) gives the two original readings and their normalized difference. [Times](times.csv) contains both clocks. `python verify.py` reconstructs the passages and tests the lag calculation separately.

Each grid uses its own [minimum and curvature](../23-cube/). We solve for the two neighboring steady profiles at w ± ε√(2δ/Q″), restore the target charge by changing the launch rotation, and evolve the full cube with the fixed boundaries of [24](../24-release/). The main shift factor ε is 0.0004. Halving it at j = 2, 5 and 8 changed Tλ by less than 0.00002. Other controls halve the time step, increase the half-width to 56 or use spacing 0.75 with time step 0.3. At j = 8 the center results across grids span 6.27378–6.27528. The finest offsets j = 10–12 were added after the first 25 comparisons and use only the main grid.
