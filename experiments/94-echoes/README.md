# 94 · A returning pulse can reveal which way a stripe points

**A sensor at the pulse center identified both stripe orientations in eight of nine weak-wave tests.** It identified 17 of 18 individual orientations and left one unresolved. At higher amplitude the same decision rule failed to separate either member from its partner in all nine tests. The results held on both grids.

The clearest control used 137. In a square, exchanging the two axes left the central reading unchanged. Doubling one side allowed the sensor to tell the directions apart. Adding a second pulse to repeat the original square made the distinction disappear again. The composite label 45 behaved the same way. The placement of the periodic copies explains this switch.

## The test on 137

Take the two wavevectors (11,4)/√137 and (4,11)/√137. Both have length one. We know the box and the two candidates but hide the choice from the decision rule. We reserved the 137 echo measurements when choosing the [templates, thresholds and time windows](PLAN.md). The integer directions themselves were already known from [84](../84-shells/).

Here the short side is L = 2π√137 ≈ 73.543. The pulse has radius 5. The earliest possible influence of a periodic copy at the origin is L−5 ≈ 68.543. We compared an early window t < L−5 and a late window L ≤ t ≤ 1.5L. The table uses **raw field differences** between orientations, measured by root mean square on the weak main grid. The two scores use each unknown trace individually.

| Geometry | Early difference | Late difference | Score for (11,4) | Score for (4,11) |
| --- | ---: | ---: | ---: | ---: |
| Square, one pulse | 1.42 × 10⁻¹⁹ | 1.47 × 10⁻¹⁹ | Unresolved | Unresolved |
| Double width, one pulse | 3.84 × 10⁻¹⁸ | 4.57 × 10⁻⁹ | +1.064 | −0.925 |
| Double width, two pulses | 1.43 × 10⁻¹⁹ | 1.58 × 10⁻¹⁹ | Unresolved | Unresolved |

In the double-width box the horizontal wave count doubles, preserving the physical wavevector. A single pulse has its nearest copies only along the short axis. Adding another pulse one L away along the long axis fills in the missing copies. The stripe already repeats every L there. The whole initial condition then repeats the square, so does its evolution. In a check after the run, the corresponding central field traces in the square and the repeated box agreed within 2.31 × 10⁻¹⁵ across all four swap controls and both main resolutions.

The middle interval L−5 ≤ t < L is also saved. For the single pulse in the wide 137 box its weak raw difference was 8.27 × 10⁻¹³ RMS. The leading edge of this smooth pulse is tiny, so the causal limit alone gives no detection time.

## Why a centered sensor has to wait

We use the real wave of [84](../84-shells/) on a periodic plane. For a stripe with wavevector K and a circular pulse g at the origin the launch is

    h_tt = Δh − 2h − 3h² − h³
    h(0) = 0
    h_t(0) = A√2 cos(K·x) + ε g(x)
    g(x) = max(0, 1−|x|²/25)¹⁴

Repeat the pulse according to the chosen geometry. Set A = ε = 0.001 or 0.20. The physical stripe wavenumber is always one. Both orientations have equal initial energy because the radial pulse has the same Fourier integral in either direction. Changing the box area or number of pulses changes the energy budget.

In the plane a rotation about the origin maps one launch to the other. Until a periodic copy enters the origin's backward cone, that rotation still matches all data the central reading can depend on. [Finite speed of propagation](https://www.math.ucla.edu/~tao/Dispersive/wave.html) therefore gives exact equality in the continuum before L−5. On a square, exchanging the axes is a symmetry even after the echo. Distinct direction families outside that symmetry can separate later.

Move the instrument to (1,0) and the stripe already carries local directional information. At t = 0.25 the four weak square swap controls on both grids agreed with the linear prediction to within 0.00128% relative error. For 137 the raw difference there was −0.00012067. This is much larger than the returning signal at the center. The restriction to a centered observation matters.

## How the prediction works

The linear equation alone would just add the two signals. We subtract a pulse-only calibration in the same box and a stripe-only calibration from the one-dimensional equation. The remainder divided by Aε is X. This uses **one location and three launches**, including the unknown. It requires known amplitudes and pulse shape. We never subtract the other unknown orientation when assigning a label.

The first interaction comes from the cross term of −3h². Multiplying the linear waves shifts a pulse wavevector q to q±K. Their temporal frequencies combine as a sum and difference. The [plan](PLAN.md#prediction-with-no-fitted-parameters) gives the resulting forced-oscillator formula for each candidate template S₁ and S₂. The templates integrate the pulse profile independently of the numerical wave grids. They include pulse wavenumbers up to 16.

Write D = S₁−S₂ and M = (S₁+S₂)/2. If RMS(D) is below 10⁻⁵, leave both labels unresolved. Otherwise take

    score = 2 mean((X−M) D) / mean(D²).

Values above +0.5 indicate the first orientation. Values below −0.5 indicate the second. The rest are unresolved. Exact agreement with a template gives +1 or −1. The following table shows the late scores at weak amplitude on the main grid. The error column separately compares the **paired** contrast X₁−X₂ with D, dividing the RMS discrepancy by RMS(D).

| N | Box | Candidate numerators | First score | Second score | Contrast error |
| ---: | --- | --- | ---: | ---: | ---: |
| 25 | Square | (5,0) and (4,3) | +0.773 | −1.217 | 1.47% |
| 65 | Square | (8,1) and (7,4) | +0.645 | −1.349 | 1.62% |
| 85 | Square | (9,2) and (7,6) | +0.672 | −1.325 | 1.02% |
| 125 | Square | (11,2) and (10,5) | **+0.401** | −1.588 | 2.39% |
| 145 | Square | (12,1) and (9,8) | +0.613 | −1.381 | 1.13% |
| 5 | Wide | (2,1) and (1,2) | +1.007 | −0.989 | 0.30% |
| 13 | Wide | (3,2) and (2,3) | +1.030 | −0.966 | 0.30% |
| 45 | Wide | (6,3) and (3,6) | +1.066 | −0.928 | 0.57% |
| 137 | Wide | (11,4) and (4,11) | +1.064 | −0.925 | 0.75% |

**Why 125 failed.** The two scores averaged −0.594 and their half-difference was 0.994. A mismatch common to both records nearly disappears in the paired contrast. It stays in either individual score. This pushed the first below the decision threshold. We kept it unresolved. All nine weak paired errors were below 2.40% on both grids, well inside the 10% target.

The margins are small. With the calibrations held fixed, the least RMS change of a raw trace needed to reach the nearer threshold is Aε RMS(D) times the distance in score divided by two. The smallest margin among the correct weak decisions was 8.56 × 10⁻¹¹, at 145. For 137 the margins were 1.30 × 10⁻⁹ and 9.76 × 10⁻¹⁰. No measurement noise was added.

At A = ε = 0.20, every two-group square gave two second labels. Every single-pulse rectangle gave two first labels. Contrast errors ranged from 27.3% to 424%. Even 137 gave two positive scores, +8.82 and +7.79. This rules out extending the weak approximation as a reliable classifier to these stronger launches.

## Numerical checks and scope

* No early window qualified for a decision. The largest predicted early RMS separation was below 1.06 × 10⁻¹⁶. Fourier truncation can give small precursors in the computed fields. In the asymmetric weak pairs the largest **normalized** early absolute difference fell from 1.03 × 10⁻¹⁰ to 5.75 × 10⁻¹² under refinement. The largest early-to-late RMS ratio was below 1.10 × 10⁻⁸. At strong amplitude the early maximum fell from 6.01 × 10⁻⁹ or less to below 3.53 × 10⁻¹¹. All symmetry controls had normalized late RMS below 6.10 × 10⁻¹³.
* The main grid retained physical wavenumbers through 8 at step 1/16. The refined grid used 10 and 1/32. The shorter step alone was also tested for the 65 square and both 137 rectangles. Across 40 comparisons with the refined grid, no late decision changed. The largest change in the late contrast divided by refined RMS with a 10⁻⁵ floor was below 0.008%. Maximum relative energy drift at sampled times was below 2.49 × 10⁻⁷.
* [orbits.csv](orbits.csv) enumerates labels 1 through 160. Exactly five odd square labels admit two inequivalent direction families in that range. The swap controls use one family on the square. This selection tests how a boundary symmetry affects a wave measurement. It gives no general prime test. The late window can include longer paths as well as the nearest copies.

Run `python run.py 94` to regenerate [trials.csv](trials.csv) and [traces.csv](traces.csv). The 74 paired trials include both strengths and numerical repeats. Traces contain the central fields, calibrations, moved readings, energies per area and both templates every 0.25 time unit. The summary contrast columns use division by Aε. Blank scores mark an unresolved template comparison. Run `python -B experiments/94-echoes/check.py` to verify the tables. The [checker](check.py) counts the directions independently, calculates selected template values with physical-space quadrature and both wavevector shifts, and rechecks the scores by comparing squared distances to the two templates.
