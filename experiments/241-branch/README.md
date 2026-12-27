# 241 · One crossing splits into three

**The numerical transition is near b=1.1722992.** Starting from the constant field 1 on a ring of length 8π, give each point the vertical velocity

    i [2 sin θ + b sin(2θ) + c cos θ],      θ=x/4.

With c=0 the central crossing changes direction. Two positions on either side begin to cross earlier, both in the original direction. The winding goes **0 → −2 → −1**. The computed positions approach the center as b decreases toward the transition. This explains how the single event in [183](../183-slips/) could become the triple in [213](../213-symmetry/). Those endpoint studies give continuum results. Here the evidence between them comes from two numerical methods.

## Why look at a moving time?

Each position near zero reaches the imaginary axis at its own time. Measure the height q of the arrow on that axis when it arrives. A crossing of the origin requires q=0. Reflection makes q odd in position at c=0. It always vanishes at the center. The slope there changes from positive to negative as b increases. The [local calculation](PLAN.md#a-conditional-calculation) predicts that the next term in position is cubic.

The finer Fourier calculation locates zero slope at b★≈1.172299199 and time 4.39213549. Put μ=b−b★. Using derivatives at this one event gives

    q ≈ −.55643 μ x + .015162 x³ − .053898 c.

At c=0 and small positive μ this predicts two extra positions **±6.058√μ**. At a single fixed time the cubic coefficient would be only .0087115. The time shift contributes .0064502, about 43% of the total. Dropping it would predict **±7.992√μ**. At μ=2⁻¹² the measured positive position is .09314, about 98.4% of the moving-time prediction and 74.6% of the fixed-time prediction.

The central crossing moves left in the complex plane. Near it, the time of reaching the imaginary axis changes by about −.61108 x². Thus the outer events happen first. The [events](events.csv) on the finer grid give the following examples at c=0. The negative position has the same time as the positive one.

| b | Positive outer position | Pair time | Central time |
|---:|---:|---:|---:|
| 1 | — | — | 4.870708 |
| 1.15625 | — | — | 4.430656 |
| b★ + 2⁻¹² | .093140 | 4.386268 | 4.391558 |
| b★ + 2⁻¹⁰ | .178609 | 4.370485 | 4.389827 |
| b★ + 2⁻⁸ | .317879 | 4.322748 | 4.382926 |
| 1.1875 | .501148 | 4.213517 | 4.356653 |
| 1.25 | .744478 | 3.940159 | 4.220321 |

## When does the cosine remove the pair?

The cubic predicts three nearby roots for |c| below about **24.072 μ³ᐟ²** and one above. The ratio of c to this scale is ρ. At each of the three positive μ tested, |ρ|=1/8 and 1/2 gave three events, while 5/4 gave one. At μ=2⁻¹² the change was still visible between |ρ|=.9 and 1.1. These samples bracket a change in detected count. They give no precise fold location.

For positive c in the three-event cases, the right event occurred first, then the left, then the middle one. Changing the sign of c reversed the positions. The signs in time order were −,−,+. The intermediate windings were −1 and −2. The b=5/4 controls agreed with the time windows in 213 and [203](../203-packet/).

At |ρ|=1/8 and μ=2⁻¹², the separation of the first two times multiplied by √μ and divided by |c| was .68691 for both signs. The small-ρ prediction was .71717. This passed the 5% test.

## Four forecasts missed

The cubic predicted the counts and order in all tested cases. It overestimated how quickly the scaled measurements approach their limits. For μ>0 use the dimensionless variables in the [plan](PLAN.md#break-the-symmetry). The maximum absolute discrepancies over all tested ρ on the finer Fourier grid were

| μ | Position | Time | Determinant |
|---|---:|---:|---:|
| 2⁻⁸ | .2256 | .4639 | 1.0234 |
| 2⁻¹⁰ | .0807 | .1828 | .3952 |
| 2⁻¹² | .0232 | .0545 | .1167 |
| Required at both smaller μ | <.06 | <.10 | <.25 |

All three misses at 2⁻¹⁰ came from |ρ|=1.25. At c=0 the predicted time gap 22.426 μ also missed the 2% target at 2⁻¹². The actual gap was 96.62% of the prediction. A check after scoring helps explain the timing error. Substituting the measured position in the quadratic time formula gives 96.82%, since .98398²≈.9682. Most of the discrepancy comes from the position estimate. The remaining terms in the local expansion could matter even here.

## How reliable was the count?

Both Fourier grids and the independent finite-difference replay found 83 events across 39 launches each. Of those launches 22 had three events. Each ended at winding −1 at time 13. The minimum sampled radius outside |x|<2 and 2.5<t<6 exceeded .37. This provides evidence against a remote event in these runs. The search can miss zeros between samples. No all-time or whole-interval guarantee follows.

* On 256 sites the ordinary cell search alone missed one event for each sign at |ρ|=.9, μ=2⁻¹². Following the real zero curve separately recovered both. On 512 sites both searches found all 62 events in the scaled tests. Four Newton starts failed to converge on the coarser grid and two on the finer one. These starts occurred above the predicted fold at μ=2⁻¹². A cell with both components spanning zero need not contain their common zero.
* On each grid, sampling the winding only at solver ticks missed at least one change in 12 launches. Both spatial refinements at the intermediate times agreed with the signed event count. At |ρ|=.9 even the finer native readout showed only 0 → −1.
* The two Fourier estimates of b★ differed by less than 3.5 × 10⁻⁸. With each solver using its own estimated transition and scales, event positions differed by less than 4 × 10⁻⁷ and times by less than 1.8 × 10⁻⁷. The independent replay used eighth-order spatial differences and a fourth-order centered time update after removing damping. It gave b★≈1.17229919904. Compared with the finer Fourier grid its largest position and time differences were below 1.8 × 10⁻⁷ and 2.1 × 10⁻⁸ respectively. All four accuracy misses persisted.

Run `python run.py 241` to regenerate the Fourier records. Run `python -B experiments/241-branch/check.py --replay --details` for the independent calculation. Omitting `--replay` checks the stored measurements and comparisons.

[Axis](axis.csv) records the physical time, real speed v, imaginary slope s, time curvature coefficient H and the two parts of B. [Scans](scans.csv) identifies each launch by grid size n and case number. Signed power p means `μ=sign(p) 2^(-|p|)` for p≠0. Zero denotes a sweep or endpoint control. Mesh and zoom count starting points for the two searches. The last columns give the native sequence and intermediate winding readings at 2¹⁶ and 2¹⁷ sites. [Events](events.csv) orders roots by physical x and gives time t, determinant J, field residual and search source. The final four columns give the predicted cubic root and the scaled measurements y, time and determinant. [Controls](controls.csv) records derivatives, predicted scales and errors. Blank pass flags indicate quantities recorded without a separate threshold.
