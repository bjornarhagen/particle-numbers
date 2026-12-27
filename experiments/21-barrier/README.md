# 21 · How far can a rotating sphere recoil?

**Close to the minimum charge the switch occurs near a ratio of four.** Prepare a compact sphere, then slow its internal rotation. A small reduction lets it expand and turn back. A larger reduction can take it past the diffuse state. We predicted the dividing ratio using [20](../20-fold/) and checked it with 165 spherical releases.

The ratio compares **excess charge above the minimum**. For example, prepare at 0.04 above the minimum and release at 0.01 above it. The ratio is four even though the two total charges are almost equal. The integer comes from the shape of a cubic potential. Charge itself varies continuously.

## The prediction

Let Q★ be the minimum on the steady family. Choose a small positive δ. Prepare the compact solution at Q★ + rδ. Keep its shape, set radial velocity to zero and change the internal angular rate so that the charge at release is Q★ + δ. Vary r at fixed δ. Every release in that comparison has the same total charge.

Use the scale s and rate B δ^(1/4) from 20. Define y as the drop in central amplitude from the fold value divided by s. Time in the next equation is τ = B δ^(1/4) t. To leading order the steady compact and diffuse states at release charge are at −1 and +1. For the prepared profile the distance from the fold grows as the square root of its excess charge. The same approximate equation as in 20, now above the minimum, gives

```text
y″ = (y² − 1)/2       y(0) ≈ −√r       y′(0) = 0
W(y) = y/2 − y³/6     (y′)²/2 + W(y) = constant.
```

W has a minimum at −1 and a maximum at +1. To pass +1 the initial value of W must exceed W(1) = 1/3. Factoring gives

```text
W(−√r) − 1/3 = (√r − 2)(√r + 1)²/6.
```

Thus the leading prediction is a return below r = 4 and expansion above it. At exactly 4 the limiting trajectory y = 1 − 3 sech²(τ/2) approaches +1 ever more slowly. Small corrections to this equation can change which way a real trajectory departs.

## Where the simulated releases switched

For each δ we tested 11 fixed ratios from 3.5 to 4.5, then bisected four times between the nearest opposite outcomes. These are the two **observed samples** bracketing the switch on the main grid, rounded for display.

| Excess δ at release | Largest r that returned | Smallest r that expanded |
| ---: | ---: | ---: |
| 1/16 | 4.171875 | 4.195313 |
| 1/256 | 4.028320 | 4.029785 |
| 1/4,096 | 4.006348 | 4.006714 |
| 1/65,536 | 4.001465 | 4.001587 |
| 1/1,048,576 | 4.000366 | 4.000488 |

We also measured the charge inside radius 12. As with the central amplitude, subtract the instantaneous value from its fold value and divide by the predicted half gap. For this second coordinate z we obtain that scale from the slope of the interior charge along the steady family. Both readings should follow the same slow motion near the fold. At the smallest δ and r = 4, each stayed within 0.001 of the predicted trajectory through τ = 3 on all four grids. At later times the simulated releases at r = 4 turned back.

We classify **only the first excursion**. For each coordinate separately, wait until it reaches zero. Then record a return when it falls below −0.5 or expansion when it exceeds 2, whichever comes first. Both tests agreed for every release. All 62 expanding cases went on to reach half the fold amplitude at the center. The other 103 returned. This test does not determine their fate over subsequent oscillations.

## Does the equation also give the time?

We checked this after the releases. With a = −√r, the time to move from one value of y to another follows by integrating

```text
|dτ| = √3 |dy| / √[(y − a)(y² + ay + r − 3)].
```

For r > 4 we integrate from a to 2. For r < 4 in the range tested we integrate up to the smaller root of the quadratic and back to −0.5. At 4 the limiting time is infinite. Near this ratio the trajectory spends much of its time close to the diffuse shape.

| Preparation ratio r | Predicted exit time τ | Measured τ at the smallest δ, main grid |
| ---: | ---: | ---: |
| 3.5 | 5.62 | 5.62 |
| 3.96875 | 8.36 | 8.35 |
| 3.998046875 | 11.12 | 10.95 |
| 4.001953125 | 10.25 | 10.47 |
| 4.03125 | 7.46 | 7.48 |
| 4.5 | 4.62 | 4.63 |

At the smallest δ we compared all ten fixed off-critical ratios on four grids. The largest relative difference was 2.22%. For ratios at least 1/32 from four it was under 0.3%. This timing test uses the central amplitude exit, before any later drop to half amplitude. At larger δ even the predicted direction can fail near four, as the switching samples show.

## Precision and reproduction

The main radial grid uses spacing 0.25, time step 0.1 and radius 192. At δ = 1/256 and 1/1,048,576 we repeated the test with the other three grids of 20, using each grid's own Q★. We sampled at intervals of roughly 0.01 in τ. No case needed the full time allowance of 25.

At the smallest δ, halving the time step shifted the observed transition by one bisection interval. The largest measured imbalance in charge was 0.000082 times δ. A change that size in the denominator of r near 4 would change r by about 0.00033, larger than the smallest interval we sampled. These results support a limiting ratio near four. The final digits of the transition at finite δ remain uncertain.

Run `python run.py 21` to reproduce [all releases](trials.csv) and the [trajectories](tracks.csv) for ratios 3.5, 4 and 4.5. Exit codes −1 and +1 denote return and expansion. `python verify.py` checks the charge balance, the sampled ratios and outcomes, and the limiting trajectory against both readings.
