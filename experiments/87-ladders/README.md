# 87 · A larger copy can hold a new disturbance

**Turning a small disturbance changed its amplification from 0.90× to 16.66×.** The two disturbances had the same wavelength, initial energy and box. The background wave was identical. Neither direction would have fit the two smaller squares from which we copied that background.

The large gain was selective. At the main strength the larger box won our [planned comparison](PLAN.md) in **one of three** tests. When we spread the disturbance across many directions, the smallest square had the largest gain.

## A single stripe

In [84](../84-shells/), we repeated and rotated groups of waves on larger squares. Here we take one standing wave from such a group. Let k set its direction and q the direction of a small disturbance. On a periodic square of side 2π√N we start with

```
h_tt = Δh − 2h − 3h² − h³
h = 0,   h_t = A √2 cos(k·x/√N) + ε √2 cos(q·x/√N).
```

We chose |k|²=N. The physical carrier wavelength is always 2π. The first term alone evolves as a stripe, with no change across it. The second term adds motion that varies along the stripe. To measure this transverse motion, keep all wavevectors off the carrier axis. Call that part of the field w. Use the spatial mean

```
P = mean(w_t² + |∇w|² + 2w²).
```

We report the square root of average P over a window divided by ε. The initial gain is 1. This positive measure can grow as the background drives the disturbance. The full nonlinear energy has a different potential and stays nearly constant. A 16× gain from a one-millionth seed still leaves only a tiny fraction of the original motion.

## Which directions can grow?

Write the undisturbed stripe as b. At first order in ε, the disturbance z solves

```
z_tt = Δz − (2 + 6b + 3b²) z.
```

The background contains only integer multiples of k. Multiplication by it couples q to a **ladder** of directions q+jk. The components parallel and perpendicular to the carrier are α+j and β, where α=k·q/N and β=(k₁q₂−k₂q₁)/N. This lets us test every allowed q of physical length at most 1.5 with β positive. The other half-plane gives sign duplicates. Some probes excite different starting points on the same ladder.

At A=0.20, the following gains came from full nonlinear simulations with ε/A=10⁻⁶. Each window covers the last 48 time units through the indicated time, sampled at integers. The 65 box has carrier (−4,7). It inherits directions from both 5 and 13 by the rotations of 84. The two new probes have equal |q|²=68.

| Probe in the 65 box | Source | 96 | 192 | 384 |
| --- | --- | ---: | ---: | ---: |
| (−1,−8) | Best at 5 | 1.32 | 2.25 | 5.23 |
| (1,−8) | Best at 13 | 1.46 | 2.73 | 6.92 |
| (2,−8) | Best new choice | 1.42 | 2.96 | 16.66 |
| (−2,−8) | Same-frequency comparison | 0.91 | 0.61 | 0.90 |

We chose the two new probes by the strongest and a matched weak response in the **linearized** calculation. The full evolution tests that prediction. This comparison represents deliberately selected extremes. At time 96 the eventual leader was still behind the copy from 13.

## Accounting for the extra choices

We required the strongest new choice to exceed 4× and twice the best inherited gain, on both grids in both calculations. The 45 and 117 boxes failed the second condition.

| N | Available probes | Linearized gains over 4× | Best inherited | Best new or independent | Many directions together |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 17 | 2 | — | 5.23 | 2.93 |
| 13 | 47 | 1 | — | 6.92 | 2.17 |
| 45 | 158 | 8 | 5.23 | 6.33 | 1.85 |
| 65 | 231 | 13 | 6.92 | 16.66 | 2.62 |
| 117 | 410 | 14 | 6.92 | 7.66 | 1.77 |
| 137 | 485 | 22 | — | 14.14 | 1.96 |

The last column uses an independent choice. On each distinct ladder, take the available wavelength closest in squared wavenumber to the carrier. Give the probes equal weight and random phases, with total initial mean square fixed. These are full nonlinear readings for the same tiny seed. The larger boxes do not have a consistent advantage. The prime 137 and composite 65 both offer strongly amplified directions.

At 65, exactly **one** candidate beat the best inherited gain. The inherited list contains 61 directions. A uniform subset of 61 among 231 includes the winner 26.4% of the time. For 45 and 117 the corresponding chances of beating the inherited winner were 20.4% and 11.5%. We count subsets exactly, including any overlap between inherited lists only once. This measures how much choice the larger box permits. The inherited lists themselves are determined by geometry.

## When the disturbance becomes visible

At A=0.05 no single linearized gain reached 1.13. At A=0.30, the number of probes above 4× on 5, 13, 45, 65, 117 and 137 rose to 5, 11, 27, 52, 92 and 95 respectively. Here are full nonlinear gains at that stronger setting for the final window.

| N and q | Linearized | ε/A = 10⁻⁶ | 0.01 | 0.05 |
| --- | ---: | ---: | ---: | ---: |
| 45, (−5,−5) | 13,734 | 13,733 | 2.91 | 4.27 |
| 117, (−9,−7) | 13,734 | 13,733 | 2.91 | 4.27 |
| 65, (2,−8) | 13,841 | 13,840 | 38.65 | 16.48 |
| 65, (−8,−2) | 6.28 | 6.28 | 6.25 | 5.49 |
| 137, (1,12) | 18,282 | 18,281 | 19.19 | 17.73 |
| 65, many directions | 1,413 | 1,413 | 56.42 | 18.74 |

A finite seed cannot retain such extreme gains. Let E be the mean nonlinear energy. Its potential term gives mean((1+h)²) ≤ 1+2√E by the mean square inequality. The triangle inequality then gives P ≤ 2E + 2(1+√(1+2√E))². Even that loose bound forces the gain below 210 at A=0.30 and ε/A=0.05. The interesting questions are how motion spreads and how much later subsides.

* For 45 and 117 the two apparently different probes have **exactly the same** α=−1 and β=1/3. Their transverse motion matches throughout. For the 1% seed, √P/A rose to 0.864 at t=212 and fell to about 0.021 by t=373. For the 5% seed, it rose to 0.873 at 142, fell to 0.053 at 290 and reached 0.341 at 384. These are selected snapshots on both grids. A fall in transverse motion alone does not establish a return of the carrier phase or of the full field.
* For 65 with q=(2,−8) and the 5% seed, **14.6%** of final-window transverse P was outside the original ladder and its conjugate. At 137 with q=(1,12) it was **16.9%**. Across all strengths, seven of the 26 different 5% seed cases differed from the linearized gain by over 20% on both grids.
* In a separate check of the recorded minima, only the many-direction launches on 65 at A=0.30 gave negative samples of u=1+h. Both grids found one such snapshot for the 1% seed and 32 for the 5% seed. At 5%, the minima were −0.221 and −0.217. This says little about duration between samples or what happens for other phase draws. The real field here has no vortex winding.

The strongest responses at A=0.30 have |α| close to 1 and β between 0.27 and 0.34. The stripe and probe are nearly aligned. This suggests testing how a small modulation along the stripe grows when its wavelength and phase can be chosen independently.

## Reliability and files

We tested 1,348 probes at three strengths and three resolutions. The main projection keeps physical wavenumbers through 4 with time step 1/16. We halved the time step and then expanded the cutoff to 6. The 189 full simulations use the two endpoint resolutions plus selected time-only refinements. The [plan](PLAN.md) specifies all probes, thresholds and controls.

* All 156 tiny-seed snapshots meeting the planned smallness requirement passed the mode-by-mode test. The largest normalized error was 0.00110 or less. Nine later snapshots lay outside that requirement. Their largest error was 0.0153 or less.
* No window gain triggered a resolution flag. Scaled changes stayed below 0.223% in the linearized calculation and 0.386% in the full runs. The scale is the larger gain or 1, whichever is greater. At A=0.20 the inherited probes agreed with their originals to better than 10⁻⁸ at all seed sizes.
* Maximum relative energy drift at saved times was below 2.33 × 10⁻⁶. In single-probe and unseeded runs the norm outside the allowed integer combinations of launch directions stayed below 10⁻¹¹ A. Numerical noise alone did not reproduce the observed motion in this interval.

Run `python run.py 87`. [perturbations.csv](perturbations.csv) records every linearized probe and [trials.csv](trials.csv) summarizes the nonlinear runs. [traces.csv](traces.csv) records P, the prediction ε²G², contributions outside driven ladders and allowed directions, energy and sampled minimum u. Unseeded trial readings use A in place of ε for normalization. [check.py](check.py) reconstructs the geometry, replays selected predictions with direct spatial products, and checks the full records and controls.
