# 55 · Can two opposite turns come back?

**Yes, in this model.** At speed 0.75, two vortices approached the center. For more than two time units the entire observation square was clear of zeros. Then two local turns appeared and separated. The turn on the left had changed from +1 to −1. The turn on the right had changed from −1 to +1. The loop enclosing both read zero throughout.

The signed sum describes what a loop sees. It does not tell us whether there are two cores inside, none, or a field carrying energy through the loop. We cannot follow the identity of either original core across the gap.

## What the detectors saw

A vortex is a zero of both field components. Follow the direction of the field counterclockwise around a small loop. A net turn of +1 or −1 proves a zero inside if the interpolated field is continuous. Zero net turns leave the question open. We searched for the zeros separately and also tested when the magnitude stayed strictly positive throughout the square.

Here is the opposite pair at 0.75 on the main grid. The cores started 12 units apart. All units are dimensionless.

| Time | Left and right local readings | Separation | Energy in central square of half-width 4 |
| ---: | --- | ---: | ---: |
| 0 | +1, −1 | 12.00 | 2.23 |
| 6.125 | +1, −1 | 0.95 | 19.88 |
| 6.3125 to 8.50 | No zeros anywhere in the observation square | — | At least 19.35 at each step |
| 8.6875 | −1, +1 | 0.90 | 19.21 |
| 10.25 | −1, +1 | 4.01 | 17.25 |
| 24 | −1, +1 | 19.26 | 0.74 |

The local counts were unresolved at 6.1875, 6.25, 8.5625 and 8.625. The interval in the table passes the [planned](PLAN.md) test at every sample. As a further check, the magnitude in the trilinear interpolation **between** those clear samples was at least 0.0422. This is a bound on the computed field. It does not prove the same minimum for the exact differential equation.

At time 7 the central field was moving at 2.45. Its kinetic energy summed over the inner square was 13.97. The undisturbed vacuum had zero energy and zero velocity. From time 7 to 24 the net outward flux integrated over the inner boundary was 19.25, close to the 19.23 loss of energy there. This includes both the moving cores and waves. We did not separate the two contributions.

## A return can be brief

For a close approach we required both measured cores inside radius 1 while separation was decreasing. For a clear interval we required at least 0.25 time units above the magnitude bound 0.03. For a return we required a new resolved pair inside radius 8, initially less than 4 apart, then at least 4 apart for 0.25 without losing resolution. We use the first such interval. The following head-on launches used equal and opposite velocities.

| Speed | First clear interval | First later pair | First sustained separation ≥4 | At time 24 |
| ---: | ---: | ---: | ---: | --- |
| 0 | 10.375–24 | — | — | Clear |
| 0.25 | 8.25–11.50 | — | — | Clear |
| 0.50 | 7.0625–9.625 | 9.875 | — | Clear |
| 0.75 | 6.3125–8.50 | 8.6875 | 10.25 | Pair, 19.26 apart |
| 0.90 | 6–7.9375 | 8.125 | 9.4375 | Pair, 29.38 apart |
| 0.97 | 5.9375–7.75 | 7.875 | 9 | Left the detector |

At 0.25 four unresolved readings interrupted the clear interval. At 0.50 the second pair reached only 2.47 apart, last resolved at 12.4375. The square was clear again from 12.6875 through 24. At 0.97 the outgoing cores were already 31.30 apart when last resolved at 23.25. The detector spans slightly less than 32. Losing them there gives no evidence of a second collision.

The offset of 6 at 0.75 failed as a near miss. The cores came inside radius 1, the square cleared and a pair opened to 6.14 at 18.875. By 24 its separation had shrunk to 3.54. The separating launch at −0.75 never came closer than its initial spacing. Starting at rest was enough for an opposite pair to come together.

## Two positive turns

At 0.75 the closest resolved separation was 3.90, then the two cores moved back along the launch axis. Each had winding +1. At 0.90 and 0.97 they came inside radius 1. After a loss of resolution two local +1 readings lay on a line perpendicular to the approach. This pattern survived rotating the 0.97 launch by 45°. At 6.0625 those cores were at (3.04,−3.04) and (−3.04,3.04).

There is a limit to the angle test in the plan. We recorded the first resolved reading at or above separation 4 after one below 4. At 0.90 this gave 4.24. At 0.97 the gap jumped across unresolved readings to 8.37 on the main grid and 5.64 even on the finest grid. We can report the perpendicular outgoing direction. The angle **at** separation 4 and the existence of an exact double zero remain unresolved. Distances between patterns of zeros are not signal speeds.

**An additional observation** at 0.97 motivated [a separate test](../59-recheck/). At time 9, six disjoint loops gave four +1 and two −1 turns, still +2 overall. On the finest grid the positive cores lay near (0,±11.47) and (±1.50,0). The negative cores lay near (0,±3.14). All four spacings and the rotated experiment gave the same signed counts at that time. Later rapid changes in candidate counts depend on resolution. The finest run ends at 12 with an unresolved count. On the main grid the outer turn fell to zero as the two outer positive cores moved out. Rotating the launch changes when cores leave a square detector.

## How to reproduce and check

Run `python run.py 55` with NumPy and a C++17 compiler. The largest two field arrays take about 254 MB together. Run `python verify.py` for the saved tables. The [checker](check.py) recomputes winding by crossing a ray for the saved contours, checks the event rules and integrates the flux again. It does not reconstruct the entire field from the tables.

* [Launch and solver](collisions.py). We used the two-dimensional, undamped restriction of [02](../02-box/) with no preferred angle, u_tt = Δu + (1 − |u|²)u. Each factor is f(r)(X + i s Y)/r with s = ±1, X = (x − x₀ − vt)/√(1 − v²), Y = y − y₀ and r² = X² + Y² in launch coordinates. We solve f″ + f′/r − f/r² + (1 − f²)f = 0 with f(0)=0 and f(640)=1−1/(2·640²) on a radial mesh of 1/128. We initialize the product and its time derivative, then evolve the full field. The launch is an approximation. Equal speeds do not match energy across signs. At 0.75 the initial energies inside 16 were 27.73 and 30.13.
* [Evolution and search](collide.cpp). The five-point Laplacian and centered second difference use dt = h/2 and a Taylor start. Fixed walls are beyond the numerical domain of dependence, including two neighboring layers for flux. We compute only the predecessors of the observed square. Widening L from 68 to 84 gave identical histories through 24. The wider run followed the opposite pair at 0.75 to separation 26.91 at time 32.
* [Cores](cores.csv). Both triangulations of each cell must agree on signed candidate locations within h/2, with a unique match. A root on the shared diagonal counts once when both orientations agree. Ambiguous edge cases fail. Around each midpoint we use a square of half-width at most 0.75, at most a third of the nearest distance measured along the larger coordinate difference, and within the detector. We require at least 2h. On these and the fixed squares we take every grid crossing, require minimum segment magnitude ≥0.01 and maximum phase step below 0.85π. The winding is the sum of principal phase steps divided by 2π. [Raw contours](loops.csv) give both components at times 0, 6, 8, 12 and the end, with the large outer loop saved only at 0.
* [History](history.csv). The outer square reaches the grid vertices at ±(16−h/2). The two fixed inner probes have half-widths 1 and 0.5. Component ranges over four corners enclose the bilinear field in a rectangle. Its distance from zero bounds the magnitude from below. We save the smallest bound as `lower` and repeat with eight corners back to the preceding time as `slab`. A bound of zero proves nothing. A resolved set other than the launch pair is labeled `other`. Uncertain counts, weak clearance and disagreements are `unresolved`. A blank turn has no accepted reading.
* [Trials](trials.csv). The first clear interval after close approach is listed even when it follows a detector exit. Interpret it with the core tracks and outer turn. The return test at 0.75 and 0.97 passed on all grids, including the 45° controls. At 0.97 the first sustained separation of 4 moved from 9.125 at h=1/4 through 9 at 1/8 and 1/16 to 8.984375 at 1/32. The time when local loops first fit around a new pair is more sensitive to spacing.

For the energy in each square we use the cell centers out to half-width 4 or 16. Columns k and u sum h² times |u_t|²/2 and (1−|u|²)²/4. Column g assigns a quarter of each squared neighbor difference to each endpoint. For every edge from inside i to outside j the outward power p includes −(u_t,i + u_t,j)·(u_j − u_i)/2. This follows by differentiating the sum and canceling interior bonds. Column w integrates p with the trapezoid rule. We use centered velocities. The largest absolute residual |E(t)−E(0)+w(t)| for the enclosing region in the opposite 0.97 run was 0.532%, 0.153%, 0.038% and 0.0094% of its starting energy as h halved. The last grid covers only 12 time units.
