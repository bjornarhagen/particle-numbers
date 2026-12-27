# 281 · The outward pair forms before the center changes sign

**At speed 0.97 all seven main grids gave two → six → two → six zeros.** The first six-zero interval falls entirely between sampled frames on every one of those grids. With a smaller time step we also saw it in individual frames. This explains how the two positive turns seen in [55](../55-collisions/) can appear to change direction through 90° even when the center has winding zero.

We tested the interpolated numerical field. A proof for the exact wave equation would need additional estimates, especially near the first crossing.

## What happens at 0.97

The two incident positive turns approach on the x axis. In the table each "pair" means two zeros related by inversion through the center.

| Stage | x axis | y axis | Total |
|---|---|---|---:|
| Initial approach | One positive pair | None | 2 |
| Two off-center splits | One positive pair | Negative inner and positive outer pairs | 6 |
| Four zeros meet at the center and disappear | None | Positive outer pair | 2 |
| A second center event produces four zeros | One positive pair | Negative inner and positive outer pairs | 6 |

The rows describe the open time intervals after each change. At either off-center split, two local zeros of opposite sign separate from a single zero of degree zero. At the first central encounter the two incoming positives and both inner negatives meet. The outer positives are already present. The second central event has the opposite effect on the count. The net winding stays **+2**.

At time 9 the nine-point grid with h=1/64 puts the positive x pair near ±1.4992, the negative y pair near ±3.1450 and the positive y pair near ±11.4734. These are the six readings in [59](../59-recheck/) and [78](../78-geometry/), now connected to earlier crossings. The count covers |x|≤2, |y|≤12 over times 5.75 to 9 for the main grids. It does not assign each outgoing zero to an incoming one or describe transport of matter, energy or signals.

## Why the center sign is insufficient

The field has a real part R and an imaginary part I. Separate reflection symmetry makes R even and I odd in each spatial coordinate. A real center crossing therefore occurs when both parts vanish. For smooth solutions the first spatial derivatives also vanish there.

Consider the signs of R a small distance along x and along y at that time. If they agree and I has the sign of xy, then a small loop makes **zero** net turns. Opposite signs, positive along x and negative along y, give **+2**. See the [local proof](PLAN.md#symmetry-and-the-local-degree) for the smooth nondegeneracy conditions and its exact version for the grid interpolation.

The [event table](events.csv) uses A=R(h,0)/h², B=R(0,h)/h² and D=I(h,h)/h² at a linearly interpolated crossing. For example,

| Speed and grid | Time | A | B | D | Degree |
|---|---:|---:|---:|---:|---:|
| .90 nine-point h=1/32 | 6.398654 | .707 | −.04585 | .345 | +2 |
| .97 nine-point h=1/64 | 5.974419 | 4.014 | .01102 | .771 | 0 |
| .97 same grid | 8.316379 | .219 | .04291 | .0683 | 0 |

At .75 we saw no central crossing. The .90 and .75 controls concern the center only, from time 4 to 9. Their smallest absolute sample values there were above .0117 and .624 respectively. We checked those minima directly in the [axis table](axes.csv) because the full-rectangle sample test applies only at .97.

The sign change in B between .90 and .97 motivates a separate speed study. Linear interpolation on each arm and a reconstruction linear in squared radius at the center give the same index. They generally give different rates at which the zeros move away. No unique speed of a zero follows from these data.

## How long the first six zeros coexist

| Grid at .97 | Radius at y split | Split time | First center time | Lead | Second center time |
|---|---:|---:|---:|---:|---:|
| Five-point h=1/16 | 1.7500 | 5.977295 | 5.983685 | .006390 | 8.326387 |
| Five-point h=1/32 | 1.6563 | 5.971852 | 5.976390 | .004538 | 8.318359 |
| Five-point h=1/64 | 1.6094 | 5.970360 | 5.974387 | .004028 | 8.316361 |
| Nine-point h=1/16, pilot | 1.8125 | 5.977348 | 5.984171 | .006823 | 8.326680 |
| Nine-point h=1/32 | 1.6563 | 5.971872 | 5.976516 | .004644 | 8.318432 |
| Nine-point h=1/64 | 1.6094 | 5.970366 | 5.974419 | .004054 | 8.316379 |
| Nine-point h=1/32, finer radial profile | 1.6563 | 5.971872 | 5.976517 | .004645 | 8.318436 |
| Nine-point h=1/32, shorter step | 1.6875 | 5.972451 | 5.977332 | .004881 | — |
| Nine-point h=1/64, shorter step | 1.6250 | 5.970486 | 5.974586 | .004100 | — |

Main grids use step h/2. The [controls](controls.csv) called `one_miss` and `all_miss` refer to the five nominal nonpilot main grids. They all skipped this interval at sampled times. We also checked the pilot and finer radial case from the same crossing brackets. Both skipped it too. The pilot was used to choose forecasts, so it is a reference only.

Shorter steps of 1/256 covered the first event inside |x|≤1, |y|≤6 through time 6.125. At h=1/32 the six-zero frames are 5.97265625 and 5.9765625. At h=1/64 there is one, 5.97265625. All three h=1/64 interpolations have six zeros from 5.970486 to 5.974387. The last refinement reduced the change in all three times and in the first lead, with both stencils. Agreement to this precision cannot rule out a different ordering on finer meshes.

## Checks and reproduction

Use `python -B check.py --details` here to reconstruct the decisions from the tables. Add `--replay` to solve the fields again with NumPy. The [driver](centre.py) and [checker](check.py) share [59's radial solver](../59-recheck/recheck.py), use different formulas for the product and its velocity, and update the field with different array layouts and arithmetic. Both use centered second differences, a Taylor start and conjugate reflections on the axes.

The [axis brackets](axes.csv) give every sign crossing from time 4. Their exact ordering for the saved binary64 endpoints determines where the real part is positive along each axis between samples. The [box bounds](boxes.csv) exclude every off-axis zero in the tested rectangles by a common strict corner sign of one component. In cells touching an axis where the real sign is inconclusive, the off-axis imaginary corners must be positive in the first quadrant. The smallest slab margin exceeded .0000166. The smallest absolute axis sample exceeded 2.4·10⁻⁷ in all .97 runs.

All 223 controls passed on the tables and in the full independent replay. The [plan](PLAN.md) gives the exact exclusion rules, tolerances and limits of the argument. Agreement of two computations challenges numerical error without bounding floating-point error rigorously. The conclusions apply to the stated interpolations.
