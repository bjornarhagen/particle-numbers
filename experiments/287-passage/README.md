# 287 · A small shift changes the degree

**At speed .961 halving the time step alone changed the central winding from +2 to 0.** This happened on the nine-point grid with spacing 1/32. In the shorter-step run a y-axis crossing at radius .1875 preceded the center by just 0.000000637 time units. Both finer spatial grids gave +2 at that speed. The sign at one speed near the transition needs care.

A pattern survived when we measured excess speed from each grid's own fitted transition. Moving from .0002 to .0016 above that speed multiplied the time lead of the earliest y crossing by 65.72 and 64.41 on the two finest spatial grids. A quartic profile predicts 64 in the small-offset limit. A sixth-order alternative predicts about 22.63.

| Stencil | Space step | Time step | Fitted speed | Degree at .961 |
|---|---:|---:|---:|---:|
| Nine-point | 1/16 | 1/32 | .9589789 | 0 |
| Nine-point | 1/32 | 1/64 | .9610541 | +2 |
| Nine-point | 1/64 | 1/128 | .9616565 | +2 |
| Five-point | 1/32 | 1/64 | .9611871 | +2 |
| Five-point | 1/64 | 1/128 | .9616928 | +2 |
| Nine-point, shorter time step | 1/32 | 1/128 | .9608952 | 0 |
| Nine-point, finer radial profile | 1/32 | 1/64 | .9610532 | +2 |

The [fits](fits.csv) use linear time interpolation. Switching to cubic interpolation on the same time samples moved the estimated speed by less than .00003 on each grid. Halving the evolution step and changing how we interpolate between steps are different operations.

## Why the fourth power matters

The [plan](PLAN.md) derives a conditional result for smooth waves and gives the thresholds. We measure the real part on the y axis and find when each point first changes sign. Call the center time T. A point at distance y that changes sign earlier has positive lead G. Near the transition, write

    G ≈ c y² − d y⁴.

For c≤0 and d>0 the earliest local crossing is at the center. For small positive c the largest lead occurs at y²≈c/(2d), and that lead is approximately c²/(4d). The ratio G/(c y²) at the maximum approaches 1/2. A negative sixth-order term in place of the quartic would give 2/3. A grid sees only discrete radii. Its earliest knot can remain at zero for a little while after c becomes positive.

We calibrated each grid from three starting speeds and two nearby launches. We then estimated d at the fitted transition and tested six speed offsets. The coarse nine-point pilot set the test ranges. The [events](events.csv) use the actual maximizing knot, without adjusting it to the prediction. The [samples](samples.csv) give the time brackets and neighboring values. The cubic timing control uses the same solution.

On all seven grids, both negative held-out offsets gave a first crossing at the center with degree +2. All four positive offsets gave an earlier y crossing and central degree zero. The eight ratios G/(c y²) on the finest grids ranged from .4886 to .5292. All 696 [controls](controls.csv) passed across 84 launches, including the full independent replay.

Run `python -B check.py --details` here for the saved decisions and add `--replay` for the separate wave solve. Both solvers use [59's radial solver](../59-recheck/recheck.py), as in [281](../281-centre/). The launch velocity differentiates a piecewise cubic. It can have small jumps as the stencil changes with speed. The fitted transitions are numerical estimates. This study does not establish a continuum critical speed, prove an asymptotic law from finite samples, or count zeros off the axes.
