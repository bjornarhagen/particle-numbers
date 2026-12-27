# 78 · How much does a missing corner tell us?

**At equal incoming speeds we reconstructed every hidden corner within 0.05 units. Changing the speeds from 0.970 each to 0.972 and 0.968 broke all 168 predictions for that launch family.** The average speed stayed the same. The geometry also gave the correct offset direction and relative winding signs in all 168 test frames, even with unequal speeds.

## How the points appeared

Two incoming zeros of a complex field had the same winding. As in [59](../59-recheck/), a collision produced a period with six zeros. We measured positions from both real components vanishing inside a grid cell. We initialized two cores. No four-point figure, signs for the new zeros or count of six went into the evolution.

We repeated the launch at three angles on each of two grids. We sampled the **initial** fields at rotated coordinates and evolved them on a fixed mesh. The unrotated cases shared with 59 reproduced the saved positions to within 1.1 × 10⁻¹¹ units. The [plan](PLAN.md) used 59's previous findings to select times 9 through 9.25. Every frame there had six resolved roots and signed sum +2.

## The missing-corner test

Find the two farthest points. Call their midpoint C and the other four points inner. This classification uses the complete set. We then hide one **inner** point and give the predictor only the two far points and three visible inner points. The three have no labels or signs. We test all four choices of hidden point separately.

1. Pick the visible pair A,B whose midpoint is closest to C. Call the third point P.
2. Predict the hidden point by adding the two position vectors A and B and subtracting P. This makes the diagonals bisect each other.
3. Compare with the measured position. Also try simply reflecting P around C, or using the longest side of the visible triangle as AB.

| Launch family | Within 0.05 | Largest error | Largest fraction of inner diameter | Acute angle between inner pair vectors |
| --- | ---: | ---: | ---: | ---: |
| Centered | 168/168 | 0.00285 | 0.043% | 89.93°–90° |
| Offset +0.25 | 168/168 | 0.01454 | 0.225% | 20.88°–38.60° |
| Offset −0.25 | 168/168 | 0.01543 | 0.234% | 20.82°–38.63° |
| +0.25 with unequal speeds | 0/168 | 0.45295 | 8.495% | 21.03°–38.69° |

The smallest unequal-speed error was 0.21394. The simpler reflection rule had the same pass counts. The longest-side rule passed only half the equal-speed tests and none with unequal speeds. The triangle's longest side can connect adjacent corners. All three methods assume we already know the far pair. The four completions of one frame share information. These counts measure coverage of test conditions, not independent statistical trials.

Equal speeds give an initial field invariant under central inversion, which exchanges the two identical factors. The continuum equation respects this symmetry. Opposite pairs should therefore share a midpoint when the six roots form three pairs. The shifted lattice can spoil the symmetry slightly. With unequal speeds inversion exchanges different factors and no longer guarantees bisection. That explains why the fourth point is predictable in one regime and gives no general rule for all collisions.

## What survived the change of speed

Sort the four inner points by distance from C. The nearest two shared the sign of the far pair, and the other two had the opposite sign, in **all 721 resolved six-point frames** through time 10. The checker uses the signs of the local Jacobians only to score this prediction. Conjugating the field flips every winding while leaving all positions intact. Geometry alone cannot choose between those two absolute assignments.

Let v and w join the nearest and remaining inner pairs respectively. Let E join the two distant points. In the test interval, |v|/|w| lay between 0.477 and 0.496 for centered launches and between 0.635 and 0.759 for all three offset families. The signed quantity

```text
cross(v,E) dot(v,E) / (|v|² |E|²)
```

is independent of endpoint order. A reflection reverses its sign. Its magnitude was below 0.0011 for centered launches and above 0.485 for the others. It recovered the sign of b in each offset test frame. At shared times across grids and rotations, the largest spreads within a family were below 1.89° in angle, 0.0224 in length ratio, 0.196 in diameter and 0.0037 in this signed quantity.

For example, at t = 9.125 on the fine mesh rotated by 0.37 radians, the +0.25 offset gave a visible triangle with signed area −3.404 in the recorded A,B,P order and a prediction error of 0.00122. The unequal-speed counterpart gave area −3.752 and error 0.27257. The acute angles were 32.15° and 32.37°. Similar angles did not ensure a common midpoint. Swapping A and B would reverse the reported area sign.

## Trying to break the geometry outside the window

| Family | Sustained six-point readings at h = 1/8 | At h = 1/16 |
| --- | --- | --- |
| Centered | 8.375–10 | 8.34375–9.96875 |
| Both equal-speed offsets | 8.9375–10 | 8.90625–10 |
| Unequal speeds | 9–10 | 8.9375–10 |

The simulation ends at 10. During the earlier centered encounter at exactly 6, the coarse grids showed 6, 10 and 12 roots at the three angles. By time 10 the centered fine grids showed 10, 14 and 18 detected roots, with unresolved cells in the latter two. Three more frames near time 6 in the other families had unresolved cells. Multiplicity at these times is sensitive to sampling and interpolation. The recordings establish neither the number of continuum roots in those frames nor persistent identities of individual zeros.

Of 796 other centered completions, four missed the 0.05 cutoff, all at time 10 on the coarse grid rotated by 1.10 radians. Two centered frames at 8.375 exceeded the 0.01 shear cutoff. Both equal-speed offset launches passed all 960 other completions and the unequal-speed challenge failed all 456. This is evidence for a geometric constraint in the symmetric field. The Euclidean metric was already built into the equation and measurements.

## Reproduce

Run `python run.py 78` from the project root with NumPy and a C++17 compiler. [geometry.py](geometry.py) reuses the [nine-point solver and bilinear detector](../59-recheck/confirm.cpp). [frames.csv](frames.csv) contains all 5,784 readings, including failures. [roots.csv](roots.csv) contains each position and the interpolating cell's corners. [shapes.csv](shapes.csv) contains each withheld point, visible triangle IDs, signed area, guess and control errors. IDs are local to a single frame. Run `python -B experiments/78-geometry/check.py --details` to check root residuals, Jacobian signs, contours, predictions and failures.
