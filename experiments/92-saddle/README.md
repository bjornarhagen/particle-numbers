# 92 · A delayed turn has a measurable growth rate

**All 57 held-out crossings arrived within .043 time units of the prediction.** Each was a positive phase slip in the broad falling part of the launch. It removed one of three negative turns. The closer the launch was to the transition, the longer the wait. We could see the two possible outcomes start to separate well before the field crossed zero.

The prediction needs a [numerically located transition](../86-cones/), a reference evolution near that transition and one measured crossing per grid. **The transition strength itself changes with the grid.** The very small timing errors apply at offsets from each grid's own estimate. We did not predict a common critical strength to those many digits.

## A single example

Use the [split launch of 86](../86-cones/PLAN.md) on a 256-unit ring. At damping γ = .08, spacing h = 1/128, time step .8h and sampling offset .375h, the search gave midpoint A* ≈ 3.951094874994306. Launch at A* + δ. The anchor is the measured crossing at δ = 10⁻⁶. Times below are in the equation's units.

| Offset δ | Predicted crossing | Observed crossing | Field separation reached .005 |
| ---: | ---: | ---: | ---: |
| 10⁻⁶ | Anchor | 80.8982 | 71.7731 |
| 10⁻⁷ | 86.1399 | 86.1671 | 77.6135 |
| 10⁻⁸ | 91.1956 | 91.2378 | 83.0689 |
| 10⁻⁹ | 96.1017 | 96.1376 | 88.2843 |

These are [runs 128, 130, 132 and 134](trials.csv). All four finished at −2. The corresponding launches at A* − δ finished at −3. The last column measures half the root mean square field difference between the two launches within six units of the fall center. It uses no winding or zero detector. The remaining time from that separation to the slip changed from 9.13 to 7.85. A fixed travel time after separation would miss that change.

## How the forecast works

The [plan](PLAN.md) uses the stationary profile in [Qian, Ren and Sheng, Appendix A, Eq. A1](https://web.math.princeton.edu/string/references/supercond.pdf#page=17). We borrow a local shape. Our field obeys the second-order damped equation of [72](../72-slips/), and we do not impose that profile on the ring.

Near the transition the field looks like a shallow moving dip with one direction in which small differences grow rapidly. For a frozen profile, the formula in the plan gives the growth rate λ from the profile parameter k and damping γ. We estimate k on the midpoint trajectory from the minimum squared magnitude, |u|² = 2k², choosing the negative sign from the direction of the fall. Sample the trajectory every .25 time units. Let t₆ be the observed anchor time. Predict the time t when

    ∫ from t₆ to t of λ(k(s),γ) ds = ln(10⁻⁶/δ).

Ten times closer to the transition requires an additional factor of ten in growth. The rule fits no slope. It uses the midpoint evolution through the forecast interval, so it is a conditional prediction for other launches. The rules and offsets were fixed before seeing their outcomes. Repeated grids probe numerical sensitivity of the same launch family.

## Timing against simpler predictions

Thirteen grids and time-step choices tested γ = .08. Six tested transfer to γ = .12. Every mesh had three target offsets. Signed errors are predicted time minus observed time. The integrated prediction was **early in every case**.

| γ | Offset | Observed crossing range | Mean signed error | Spread across meshes |
| ---: | ---: | ---: | ---: | ---: |
| .08 | 10⁻⁷ | 86.1670–86.1706 | −.02726 | .00361 |
| .08 | 10⁻⁸ | 91.2378–91.2418 | −.04240 | .00399 |
| .08 | 10⁻⁹ | 96.1376–96.1451 | −.03641 | .00752 |
| .12 | 10⁻⁷ | 84.0723–84.0766 | −.01298 | .00431 |
| .12 | 10⁻⁸ | 89.4635–89.4683 | −.02214 | .00484 |
| .12 | 10⁻⁹ | 94.6825–94.6895 | −.02474 | .00702 |

The next table gives mean and worst absolute crossing errors. The tangent uses the measured growth of the midpoint field's derivative with respect to launch strength. The straight line uses two crossings, at 10⁻⁵ and 10⁻⁶, and extrapolates the delay per decade.

| Forecast | γ = .08 mean / worst | γ = .12 mean / worst |
| --- | ---: | ---: |
| Integrated profile rate | .0354 / .0427 | .0200 / .0253 |
| Same rate sampled every .5 | .0347 / .0418 | .0200 / .0252 |
| Rate frozen at the anchor | .3257 / .6749 | .6000 / 1.1022 |
| Zero-current rate | 3.3920 / 4.9068 | 3.8631 / 5.5976 |
| Straight line in log offset | .8035 / 1.3912 | .9663 / 1.6517 |
| Tangent growth | .0510 / .0741 | .0593 / .0841 |

The frozen rate also passed the 1.5-unit tolerance on every target. The straight line passed at .08 and missed six targets at .12. The smaller errors favor tracking the changing profile. Passing the timing threshold alone gives weak evidence for a unique mechanism.

## What the field did before the slip

We differentiated the discrete evolution along the launch-strength direction. In a separate test we took half the difference of two actual nearby fields. For each target, while the predicted difference was between 10⁻⁶ and 10⁻³ and before separation reached .005, the largest **per-pair mean** relative discrepancy from the derivative prediction was .000327. All 57 pairs passed the .03 limit.

For each alternative timing marker we used its own 10⁻⁶ anchor. The field separation and dip times are interpolated between samples spaced .25 apart. The entries are mean and worst absolute timing errors of the integrated profile prediction.

| Marker | γ = .08 | γ = .12 |
| --- | ---: | ---: |
| Separation .002 | .1180 / .1770 | .1571 / .1972 |
| Separation .005 | .1545 / .1857 | .1083 / .1507 |
| Separation .01 | .0886 / .1319 | .1221 / .1562 |
| Minimum magnitude below .25 | .2505 / .3419 | .1661 / .2591 |
| Minimum magnitude below .10 | .0269 / .0430 | .0321 / .0509 |

For the .005 separation the signed mean errors at 10⁻⁷, 10⁻⁸ and 10⁻⁹ were −.118, −.160, −.185 at .08 and −.058, −.117, −.150 at .12. **The tangent was better for this earlier measurement**, with worst errors .00318 and .00287. The straight line missed 26 of 39 and 12 of 18 targets. The dip predictions tended to be late while the zero predictions were early. The choice of event matters.

We separately tested the profile within six units of the fall center over the 16-unit interval centered at t₆. Each entry is the worst mesh's time average, except the last row, which gives the range of per-mesh spans.

| Test | γ = .08 | γ = .12 | Target |
| --- | ---: | ---: | ---: |
| Relative field error | .01504 | .00510 | ≤ .05 |
| RMS current error | .01012 | .00341 | ≤ .05 |
| Speed norm divided by field norm | .01995 | .00868 | ≤ .03 |
| Absolute cosine with the growing mode | .99981 | .99992 | ≥ .95 |
| Relative growth-rate error | .01519 | .01027 | ≤ .10 |
| Span of k | .04583–.04588 | .03905–.03909 | ≤ .01 |

**The constant-k test failed on all 19 meshes.** The shape tracked a drifting family. The growing mode aligned much better than a phase change or a translation, whose mean absolute cosines were below .0013. The zero-current growing direction gave about .9522 and .9492. In an independent static eigenvalue check on [−24,24] at spacing .1, the worst eigenvalue error was .000127 and the minimum absolute cosine exceeded .999999. The static check verifies the formula separately from applying it to a moving field.

## Attempts to break the result

* **Threshold and time resolution.** All searches ended with a bracket about 2.91 × 10⁻¹² wide. We saw no reversals among the tested unperturbed strengths. The largest A* change from spacing alone was .000190 at .08 and .000265 at .12. From changing the step at fixed spacing it was .0000853 and .0001385. Shifting the origin by half a cell changed A* by up to 1.34 × 10⁻¹⁰ at .08. The .12 runs used one origin. Total midpoint ranges were 3.95091412–3.95110391 and 5.61237041–5.61264363. The brackets locate finite-time decisions and cannot rule out narrow additional transitions.
* **Interpolation.** The crossing time averages two triangle interpolations of a spacetime cell. Among held-out crossings the largest difference between diagonals was 1.13 × 10⁻⁶. The end of the solver step lay up to .02336 later than the interpolated time. Sampling the reference every .5 instead of .25 changed predictions by at most .00085. Neither interpolation check bounds the error of the evolving field.
* **Duration and precision.** At time 80 every held-out positive slip was still missing. All 133 positive offsets from 10⁻⁴ through 10⁻¹⁰ had one positive slip by 120. All 133 negative offsets had none. The decisions held at 144 and 192. In the 30 runs extended to 384 no later event occurred. The net contribution outside the 12-unit window was −3 in the unperturbed trials. At positive 10⁻¹⁰ the maximum timing error remained below .030 but the spread across meshes reached .0444. Changing the order of launch arithmetic changed initial speeds by at most 8.89 × 10⁻¹⁶. In six replays no side changed. At the midpoint itself the observed time shifted by up to .194, compared with .00366 or less at positive 10⁻¹⁰.
* **Ring size.** All 28 replays doubled the circumference to 512 by inserting constant plateaus. The initial data agreed in the central 119 units on each side, so the stencil protects the sampled region through time 88. The first observed local discrepancy was between 108.25 and 109.25. Every side and every recorded remote crossing time matched the shorter ring. The sampled fields later differed by as much as .241. Changing the ring alters total energy and can change charge.
* **Perturbing the launch.** Two smooth velocity perturbations with RMS 10⁻⁸, each with both signs, challenged the midpoint and offsets ±10⁻⁸ on four meshes. Projecting the perturbation derivative onto the strength derivative four time units before the anchor predicted all 48 sides. No prediction fell inside the undecided band. Reusing the unperturbed outcome gave 36/48. At .12 the second perturbation with positive sign even suppressed the slip at +10⁻⁸. Only two distinct disturbance shapes were tested.

## Reproduction and limits

Run `python run.py 92` for the trajectories or `python -B experiments/92-saddle/check.py --details` for the independent checks. All 893 [launch records](trials.csv) passed the numerical checks. The largest half-step energy accounting error was below 5.24 × 10⁻⁹. Peak absolute charge differed from the starting magnitude by less than 3.67 × 10⁻¹⁰. Both spacetime triangulations matched the direct winding at every step. [95](../95-chords/) independently checked all 3,153 [event patches](events.csv) for proximity to zero along their edges and diagonals.

[forecasts.csv](forecasts.csv) gives each target and its controls. [trace.csv](trace.csv) samples every .25 time units, with packed offsets in order 10⁻⁴ through 10⁻¹⁰. [profiles.csv](profiles.csv) contains complex samples every four time units. These results support a local growing mode in one family of classical field launches. The 19 numerical configurations are related checks, and the predictions require a calibrated reference trajectory. No universal threshold or unlimited lifetime follows.
