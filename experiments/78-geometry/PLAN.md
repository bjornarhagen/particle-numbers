# 78 · Can we recover a missing corner from a field?

In [59](../59-recheck/) two incoming zeros with equal winding gave way to six zeros. We saw four inner points and two much farther apart. Here we test the geometry on **new evolutions** after rotating the launch relative to the grid, mirroring the impact parameter and changing the symmetry of the speeds. The equation already uses Euclidean distance. The question is whether the field makes a configuration with predictable structure.

## Observations

Use 59's radial profile, wave equation, nine-point stencil and bilinear zero detector. Both incoming windings are positive. In launch coordinates the centers are (−6,b/2) and (6,−b/2), moving toward each other along the horizontal direction. Use

| Label | b | Left speed | Right speed |
| --- | ---: | ---: | ---: |
| centered | 0 | .970 | .970 |
| plus | .25 | .970 | .970 |
| minus | −.25 | .970 | .970 |
| uneven | .25 | .972 | .968 |

Rotate the **initial field and velocity** by sampling at coordinates rotated back by 0, 0.37 and 1.10 radians. Evolve each on the same fixed Cartesian mesh. Use h = 1/8 and 1/16, d = h/2, and shifts (0.31h, 0.17h). Keep the measured square of half-width 16 outside numerical reach of the wall. Save all roots and their interpolation evidence every step through time 10. Compare the three matching unrotated cases on each grid against [59's roots](../59-recheck/zeros.csv).

Retain all frames. Require no unresolved cells, resolved outer contour as in 59 and agreement with the signed sum for a reliable count. Test every frame in the previously identified interval 9 to 9.25 inclusive. Missing or extra roots there fail the six-point test. Also report when the six-point condition starts and stops, and whether results survive outside that interval. Roots carry no identities between times.

## Withhold one corner

Take the diameter pair of six unordered coordinates as the two far points. Their midpoint C estimates the center. This explicitly conditions the test on knowing which four points are inner. Hide each inner point in turn. Give the predictor **only** the two far coordinates and the three visible inner coordinates. Ignore signs, ordering and launch parameters. Within the three, choose the pair A,B whose midpoint is closest to C. For remaining point P predict

```text
hidden = A + B − P.
```

This uses diagonal bisection. A tie for the closest pair within 10⁻¹⁰ is unresolved. Score all four errors against 0.05 in simulation length units. Also report errors divided by the actual inner diameter. Compare simpler controls that reflect P through C or choose the longest visible side for AB. Measure each visible triangle's signed area ½ cross(B−A,P−A) in a reported vertex order, retaining the sign convention. Swapping A and B flips the sign. No geometric inference uses the hidden point to resolve an ordering or select a completion.

Require every completion within tolerance on both meshes and at every angle, separately per launch family. Central inversion predicts a common midpoint for equal speeds in the continuum, so the unequal-speed case is a stronger challenge. A failure there is meaningful even if the symmetric configurations pass.

## Additional predictions

* Rank inner points by distance from C. Predict that the nearest two have the same sign as the distant pair and the other two have the opposite sign. Compare with the withheld Jacobian signs. The test concerns **relative** winding. Complex conjugation preserves all locations while reversing the signs.
* Form vectors v and w joining the near pair and the other inner pair respectively, and E joining the distant pair. Test that the acute angle between v and w lies within 3° of 90° for the centered launch. Report length ratios and angle changes elsewhere. For an offset test the sign of cross(v,E) dot(v,E) divided by |v|² |E|². Predict the sign of b, regardless of endpoint order or a rigid rotation. Treat magnitude below 0.01 as unresolved. Expect magnitude below 0.01 in the centered case.
* Report each discrepancy across angles and resolutions at shared times, and show any failures of these rules near changes of multiplicity. Reversing b mirrors the geometry in the continuous equal-speed problem. This symmetry does not guarantee that a discretized, rapidly changing six-root pattern is resolved or that it remains a parallelogram as the speeds differ.
