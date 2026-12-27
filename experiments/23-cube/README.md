# 23 · Can we prepare a steady cloud on the same grid that evolves it?

**Yes. The minimum charge on our main 3D grid is 64.7683.** The finer radial calculation in [16](../16-profiles/) suggested about 66.84 for a much smaller spatial step and continuous time. The difference exceeds the entire range of excess charges we want to test. Interpolating a sphere and launching it directly on a new grid would hide the threshold.

We repeated the stationary solve on a cube. The solution can reflect across each coordinate plane, but it can have different amplitudes in different directions at the same distance. With spacing 1 the amplitude of v differs by about 0.24% between (6, 8, 0) and (10, 0, 0). At spacing 0.5 that difference falls below 0.06%.

## What survives changes in the grid?

Let Q★ be the minimum of the charge along this family. The last column is the predicted coefficient C for the first expansion of a compact cloud in [22](../22-impulse/). The prediction for the radial phase magnitude is C (Q − Q★)^(3/4). Each grid uses its own minimum.

| Spacing | Half-width | Time step | Q★ | C |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 40 | 0.4 | 64.7683 | 0.30463 |
| 1 | 40 | 0.2 | 65.7521 | 0.30138 |
| 1 | 56 | 0.4 | 64.7858 | 0.30707 |
| 0.75 | 40.5 | 0.3 | 65.6682 | 0.30194 |
| 1 | 40 | 0.05 | 66.0565 | 0.30039 |
| 0.75 | 40.5 | 0.05 | 66.3843 | 0.29963 |
| 0.5 | 40 | 0.05 | 66.6127 | 0.29874 |
| 0.5 | 56 | 0.05 | 66.6315 | 0.30119 |

At fixed spacing and time step, increasing the half-width by 16 shifts Q★ by about 0.018. Even this small change is larger than the smallest offset in [24](../24-release/). C varies by less than 3% across these eight grids. The grid-specific prediction matters most when choosing how much charge to put in the cloud.

## Method

Use the two stationary equations of 16, now with the full three-dimensional nearest-neighbor Laplacian. The outside nodes have u = 1 and v = 0. The steady field is real u and v = V exp(inθ) at step n. The parameter w = 2 sin(θ/2)/dt sets the stationary force. The measured charge uses Ω = sin(θ)/dt = w √(1 − (w dt/2)²). In the following inner products sum over all interior sites with volume h³.

* Start from a radial profile and solve the coupled equations by Newton iteration. Store one octant with its three reflection planes. Weight an interior index by 2 on each positive axis and 1 at zero.
* Solve each linear system by GMRES. As a preconditioner invert the constant-coefficient vacuum operators −Δ + 2 and −Δ + 1 − w². On an axis with sites 0 through N−1 and a fixed boundary at N, the cosines cos((m+½)πj/N) diagonalize the Laplacian. Their product gives the basis on the cube.
* Differentiate the stationary equations once and twice with respect to w. Use those solves to compute the slope and curvature of Q = Ω ⟨V,V⟩. Locate a zero of the slope with positive curvature. Then solve at three positive charge offsets on each side of that minimum for the four release grids.
* Use [20](../20-fold/) for the inertia and [22](../22-impulse/) for the phase projection. Replace the radial inner products by cube sums, with V in place of rV. To invert the phase operator L on the space perpendicular to V, add (1 − w²) times the projector onto V, solve and remove any residual parallel component.

These calculations follow a positive family of steady solutions. They do not exclude other solutions or give a lower bound for arbitrary fields. The measurements in [profiles.csv](profiles.csv) use the shape at each row's charge. Derivatives and coefficients are given only at the minimum. The `anisotropy` column compares (3j,4j,0) with (5j,0,0) in grid indices, choosing j nearest 2/h.

Run `python run.py 23` to reproduce the table. `python verify.py` checks the octant against a full cube, tests the inverse against the discrete Laplacian and independently differences the charge, central amplitude and mean phase shape around the main minimum.
