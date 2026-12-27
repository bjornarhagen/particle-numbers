# 11 · Can the same starting brightness give one cloud or two?

**Yes, in these runs.** We set up three clouds with the same initial brightness at every point. We also matched total energy, internal rotation and all three components of both linear and angular momentum. We changed how the arrows of the second field pointed across the cloud. One arrangement consistently produced two bright regions. Each of the other two produced one.

## What changed

We used the [elongated cloud from 10](../10-cloud/), with coupling g = 4.5 and Q = 500. Each group of three shares the same random disturbance, amplitude A, field u and initial rule v_t = i v. Every cloud starts filled, with zero spatial winding. The angle θ of v changes smoothly in space.

- **Offset.** Near the middle of the cloud, the arrows on opposite sides of x = 0 point nearly opposite ways. The size of that phase difference varies with y.
- **Positive and negative curvature.** Two smooth quadratic phase maps distribute the change in direction across the cloud. The sign refers to the curvature of the radial term. Both clouds rotate in the same direction in time.

Matching the totals leaves room for different local motion. For example, the field equation gives ∂ₜ Im(conj(v) v_t) = Im(conj(v) Δv) = ∇·(A²∇θ) wherever A is positive. Two clouds can have the same initial charge density A² and immediately redistribute it differently. The comparison tests the whole phase map. It does not isolate any one gradient or angle as the cause of the split.

## What we saw

At each sample we counted regions of face-connected cells in 3D at or above 25% and 50% of that frame's peak |v|². We called a split at the first of three consecutive samples with multiple regions at both cutoffs.

| Disturbances | First split with offset | First split with positive curvature | First split with negative curvature |
| --- | --- | --- | --- |
| 1–4, used in 10 | 34, 34, 38, 34 | None through 80 | None through 80 |
| 5–8, new tests | 34, 36, 36, 32 | None through 80 | None through 80 |

At **every sample from time 38 through 54**, the counts were exactly two, one and one at both cutoffs for all eight disturbances. We identified this common interval after examining the runs. The offset clouds kept at least two regions at both cutoffs through time 80. Some counts increased later. A count at just one cutoff can change as a bridge fades.

At time 40, the centers of the two offset regions were **17.15–18.46 units apart**. We used the power-weighted centers of the two largest half-peak regions by integrated power. In disjoint spheres of radius 8 around those centers, the smaller charge share was **18–25%** of Q and the larger was **43–45%**, rounded to whole percentages. Some rotation remained outside both spheres. These are two concentrations in a continuous field. The measurements establish neither independent particles nor a permanent split. No strong central one-turn reading appeared.

## Checks and limitations

We repeated all three starts for disturbance 1 on a finer grid and separately in a wider box. All three grids gave the same counts throughout the common interval. The offset split started at 34 each time. At time 40 its center separation was 17.65 on the main grid, 17.69 on the finer grid and 17.63 in the wider box. The other seven disturbances were tested on the main grid only.

The walls reflect waves. Linear and angular momenta are matched at release and can change later. On the main grid for disturbance 1, the negative-curvature run changed from Jz/Q ≈ 0.676 to 0.907 by time 40. In the wider box it reached about 0.745. The region counts agreed despite these differences. The simulated time is finite and we tested only three families of phase maps.

## Reproduce

Run `python run.py 11` from the root. Use `python verify.py` to check the saved tables. The solver, grids, time steps and moving probes are those of [10](../10-cloud/). We save samples every 2 time units through 80. A second run reproduced both tables and all 24 main-grid projection arrays exactly on the same machine.

1. [phase.py](phase.py) takes the offset phase from 10. For the two controls it uses θ = 0.35 D₂ + b·r + c₁yz + c₂zx + c₃xy + d|r|²/2, with r = (x,y,z). Newton iteration fits the seven coefficients to six momentum components and the phase-dependent part of the energy. The two starts use d = ±0.019.
2. For a nearest-neighbor bond from a to b along axis i, put δ = θ_b − θ_a and F = h² A_a A_b sin(δ)/Q. Its contribution to P/Q is F along axis i. For J/Q take the cross product of the bond midpoint with that vector. The phase-dependent energy per Q contributes h A_a A_b (1 − cos δ)/Q. All other energy terms are common within the group.
3. [matched.csv](matched.csv) records the fit and the independent checks using centered differences of both components of v and the full initial energy. The seven initial totals divided by Q match within 2 × 10⁻¹¹. Here `px, py, pz` and `jx, jy, jz` are the respective momenta per Q about the box origin. The last seven columns give the control coefficients.
4. [history.csv](history.csv) follows the format of 10. Its local charge fractions use adjacent time layers at t − dt/2 and can already differ at the first sample. Total charge stayed within 10⁻⁹ relative error. At the 40-unit checks relative energy change stayed below 0.027%. The columns `separation, small8, large8` describe paired regions when both cuts show a split. We record the shares only when both spheres fit inside the box without overlapping.
5. Each main-grid `cloud-*.npz` contains `power`, the sum of |v|² along z times h, indexed by frame, x and y. Frame 20 is time 40. The counts use the full 3D fields before projection.
