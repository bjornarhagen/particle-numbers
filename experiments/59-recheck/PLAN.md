# 59 · Can the returns survive a different detector?

We designed this challenge **after** seeing [55](../55-collisions/). Several opposite pairs disappeared from the central square and then returned as two signed zeros. A speed of 0.50 gave only a short return. A sideways offset of 6 at speed 0.75 still produced a close encounter. In an additional observation, six separate loops gave four positive and two negative turns at time 9 after a fast collision of two positive cores. These are predictions for the new runs, not independent discoveries in the old data.

## What changes

Use the same undamped field and product of two moving static profiles. Keep the centers at (−6,b/2) and (6,−b/2). Use independent code, a nine-point Laplacian including the diagonals and an off-center mesh with different offsets on the two axes. This breaks exact grid reflections even for a head-on launch. The time stepper is still second order. Repeat every launch on three grids.

| Setting | Space step h | Time step dt | End T | Box half-width L |
| --- | ---: | ---: | ---: | ---: |
| Main | 1/8 | 1/16 | 24 | 68 |
| Shorter step | 1/8 | 1/32 | 14 | 76 |
| Finer mesh | 1/16 | 1/32 | 14 | 48 |

Even a diagonal update moves information at most h **along each axis** per step. The enclosing detector lies within 16+h on each axis. In every setting L exceeds 16 + T h/dt by 4 units, leaving room for initialization and interpolation. Far walls cannot change the measured fields.

| Left and right winding | Left speed toward center | Right speed toward center | Offsets b |
| --- | ---: | ---: | --- |
| +1, −1 | 0.50 | 0.50 | 0 |
| +1, −1 | 0.75 | 0.75 | 0, 0.25, 12, 18 |
| +1, −1 | 0.76 | 0.74 | 0.25 |
| +1, +1 | 0.970 | 0.970 | 0, 0.25 |
| +1, +1 | 0.972 | 0.968 | 0.25 |

## What would count

Find zeros in the bilinear interpolant directly. For isolated single zeros require an unambiguous turn along the cell boundary and a Jacobian determinant of the same sign throughout the cell. Check the sum independently on the enclosing square of half-width 16. Save ambiguous readings. Use all eight corner values of each space–time cell to bound the magnitude throughout the trilinear interpolant between samples. Repeat the exclusion test on the sides of a central square of half-width 4. Both squares follow the shifted grid by less than one space step.

1. At speed 0.75 and small offsets, including the unequal speeds, predict a verified approach by both opposite cores inside radius 1, a zero-free interval of length at least 0.25 with a lower bound above 0.03 throughout the enclosing square, and a second resolved pair inside radius 1. Require a magnitude bound above 0.03 across the sides of the central square from close approach to the second pair. A reading of zero winding alone cannot exclude two arrivals. Require separation at least 4 by time 12, sustained at all readings from 12 through 14 and to 24 where measured. Record any earlier losses of resolution. Reject a clean return if any required step fails on any grid. No identity follows across a zero-free interval.
2. At 0.50 predict the same approach, clearing and brief second pair, but no separation of 4 after clearing and no resolved pair at the end. Challenge the encounter test with large offsets. Predict that at least one of 12 and 18 gives a continuous measured pass through time 14 with separation always above 2 and an interior minimum below the starting separation. Do not infer a miss from the input offset.
3. At 0.970 for equal speeds, and again with each perturbation, predict six distinct signed zeros (four +1, two −1) and enclosing winding +2 at **every step from 9 through 9.25**. Record the longest such stretch, the final reading and any difference between the grids. An ambiguous sample fails the uninterrupted test. A short interval with six zeros gives no guarantee of six permanent objects.

Keep all 27 trials, including failed predictions. Bounds concern interpolation of computed values. The tests cannot certify the exact solution of the continuum equation.
