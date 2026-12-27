# 07 · What holds together when we disturb the rotation?

**Two patterns started with one turn. One split into two lobes. The other kept its shape and turn through time 240.** Both carried enough internal rotation to favor concentration over complete dispersal. That energy test alone could not tell us which one would split.

Here **Q** measures the total internal rotation of the second field, **v**. It can vary continuously. A **turn** counts how many times the direction of v goes around as we walk a closed path through space. We supplied one turn and chose Q. We tested what survived.

## Did stronger attraction rescue the original vortex?

No. We repeated the undamped one-turn releases of [06](../06-rotation/) with coupling g raised from 4 to 4.5. The initial fields and velocities matched across g, so Q matched too. The potential energy changed.

| Starting radius | Initial speed | First gap at g = 4 | First gap at g = 4.5 |
| ---: | ---: | ---: | ---: |
| 6 | 0 | 5.85 | 5.55 |
| 6 | 0.8 | 5.60 | 5.35 |
| 10 | 0 | 11.95 | 10.50 |
| 10 | 0.8 | 11.65 | 10.20 |

A gap means the detector found no winding of **u** around a strand. Every run later showed winding again. At radius 10 and speed 0.8, the share of Q within three units of the moving strand at time 5 fell from 57.4% to 48.6% when we increased g. The coarser grid and the 0.6 speed comparison gave the same direction of change. [loops.csv](loops.csv) gives both spacings (0.25 and 0.125), time step 0.4 times the spacing and outer walls at 32.

## Could the rotation make a structure of its own?

We next searched for a shape that could rotate steadily. We allowed both fields to adjust while keeping Q fixed and giving v one turn about the vertical axis. We used much larger Q than in the releases above, which had Q at most 59.13. This is a separate preparation step. Its iterations have no physical duration.

| Prepared profile, g = 4.5 | Rotation rate ω | Energy per Q | Q inside radius 12 | Minimum amplitude of u |
| --- | ---: | ---: | ---: | ---: |
| Q = 300 | 0.9441 | 0.9931 | 93.9% | 0.652 |
| Q = 500 | 0.9021 | 0.9640 | 95.2% | 0.437 |

Both profiles concentrated v in a ring-shaped region. **The first field u had no vortex left.** Starting with and without a vortex gave the same final measurements to within 10⁻⁷. At g = 4, Q = 500, the control spread to the outer wall. Enlarging that box from 24 to 32 reduced the share inside radius 12 from 2.71% to 0.67%.

This distinction makes sense energetically. Replacing u by its magnitude with a constant direction leaves the potential and Q unchanged and removes the cost of spatial changes in its direction. The search favors loss of the original vortex. It could miss a different, locally stable solution. The resulting profiles resemble [spinning Q-balls](https://arxiv.org/abs/hep-th/0205157) in a different field model. A ring of high amplitude alone does not establish a vortex loop.

## Release in three dimensions

We made v up to 5% stronger on two opposite sides and weaker in between. Then we released the fields into the Cartesian solver of [05](../05-coupled/), without damping, driving or a constraint on winding. We kept Q fixed across disturbances by adjusting the initial angular speed. The starting energies differ slightly. This test follows the idea of [checking a prepared circular solution for distortions in 3D](https://arxiv.org/abs/0812.3239).

| Time | Q = 300 inside radius 12 | Q = 500 inside radius 12 | Regions at half peak power, Q = 300 / 500 |
| ---: | ---: | ---: | ---: |
| 0 | 94.0% | 95.2% | 1 / 1 |
| 120 | 84.7% | 95.2% | 2 / 1 |
| 180 | 10.3% | 95.2% | 2 / 1 |

At Q = 300 the region above half the maximum of |v|² first separated into two pieces at time 99. At a quarter of the maximum the first split was at 114. **At time 120 the direction still made one turn** on a circle of radius 5. The two lobes had already separated by both measures. From time 141 the winding test sometimes lacked a strong enough signal or sufficient angular resolution. A blank measurement cannot be read as zero turns.

At Q = 500 we measured one turn and one connected region at both thresholds in every saved frame through time 240. The direction was well resolved. The larger Q came with a **slower** angular speed and more field amplitude. Turning faster and carrying more total rotation are different changes.

The table uses grid spacing 0.375 and reflecting walls at ±24. On the 0.5 grid, halving the time step or moving the walls to ±32 left both first split times unchanged. Halving the disturbance delayed both by 24 time units, to 123 and 138. By time 180 the weaker pattern had split in all disturbed runs. Late positions depend on the walls. In the smaller box the outgoing peaks reach the boundary by time 225. These runs cannot establish what happens to the lobes in unlimited space.

Without the disturbance both patterns stayed concentrated. Exact symmetry can suppress the very distortion being tested. Even the disturbed starts remain symmetric under a half-turn combined with a sign flip of v, and under reflection across the midplane. Also, u starts real with zero velocity and stays real. Survival here tests one disturbance over a finite time. It leaves out many ways to lose a turn.

## Why try g = 4.5?

Use the potential U of [04](../04-core/). Set X = |u|² and Y = |v|². At fixed Y the lowest potential occurs at X = max(1 − gY, 0). For Y > 0 it gives

```text
min_X 2U/Y = 1 + (16 − g²)Y/2          for Y ≤ 1/g
             1 − g + 8Y + 1/(2Y)      for Y ≥ 1/g.
```

At g = 4 this ratio is at least 1. At g = 4.5 its minimum is 0.5 at X = 0 and Y = 1/4. The vacuum remains a minimum. The [scaling argument in 06](../06-rotation/#why-steady-rotation-has-a-limit-here) requires U − ω²Y/2 to be negative somewhere for localized steady rotation in infinite space. Far from the pattern the linearized v equation requires |ω| < 1 for exponential decay. Together these give a possible window √0.5 < |ω| < 1.

For the stationary trial v = V(ρ,z) exp(iφ + iωt) with real V and static u, write

```text
I = ∫ V² d³x                 Q = ω I
E_Q = T + ∫ U d³x + Q²/(2I)
```

T includes all spatial gradients, including V²/(2ρ²) from the turn. The last term adds ω²V to the relaxation force. In dilute vacuum waves the energy density includes (|∂ₜv|² + |v|²)/2, at least the absolute charge density. Thus E/|Q| below 1 disfavors complete dispersal as dilute waves at conserved energy and charge. Two concentrated fragments can still carry that charge. The simulations show why this matters.

## Reproduce and inspect

Run `python run.py 7` from the root. The runner stages the solvers from 04, 05 and 06 in a fresh build folder. Use `WORKERS=1` for sequential releases. Run `python verify.py` to check the saved tables.

- [binding.py](binding.py) starts with the radius-6 profile of 06 or its magnitude for u. For v it uses a smooth tube with an opposite image across the axis. The initial tube radius is √[Q/(0.85 × 0.25 × 2π² × 6)]. A damped search uses step 0.4h and friction 2.8/width for 14 × width units of iteration time. The code checks the derivative of E_Q numerically and requires a maximum absolute residual below 10⁻⁷. [profiles.csv](profiles.csv) lists all 14 searches. The profile table above uses h = 0.25 and width 32. Changing the grid and box shifted E/Q by less than 0.00013 for the concentrated profiles.
- [release.py](release.py) interpolates each vortex-free solution radially, tapering deviations from the vacuum over the last three radial units of the inscribed sphere. It multiplies v by 1 + ε(x²−y²)/(1+x²+y²), then sets ∂ₜv = i(Q/I)v. The step is 0.4h or 0.2h. [release.csv](release.csv) samples every 3 time units. The total signed charge uses adjacent time layers and is conserved to relative tolerance 10⁻⁹. Its share in the central sphere uses the same pair of layers, centered half a step before the frame. Energy uses centered velocities every 60 time units.
- The asymmetry columns give the real part, imaginary part and magnitude of the |v|²-weighted mean of exp(2iφ). Opposite lobes reinforce each other. The component counts use cells sharing a face in 3D. The winding probe interpolates v at 128 and 64 points on the same circle in the midplane. It requires agreement, minimum amplitude at least 0.01 and every angular step below π/2 in magnitude.
- The build also contains the radial profiles and two `midplane-*.npz` files. Their `power` arrays hold |v|² just above the midplane on the 0.375 grid, indexed by frame, x, y. Frame i has time 3i. The binary files are regenerated locally.

The next test is to disturb the Q = 500 pattern unevenly in all directions, including the phase of u, and track winding on paths that move with the pattern. A fixed circle can lose the signal simply because the pattern moves away.
