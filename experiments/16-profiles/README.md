# 16 · How little rotation can a steady sphere carry?

**The spherical family we found turns around at Q ≈ 66.84. Its energy falls below the free-wave limit at Q ≈ 77.6 on the more compact branch.** These are two different tests. A profile can solve the equations for steady rotation even when its energy would allow complete dispersal.

We looked for a constant shape with an internal direction that rotates at a single rate ω. The first field is real and static. The second has no spatial winding. Both depend only on distance from the center. We traced one family with positive amplitudes from ω = 0.864 to 0.99925. The minimum applies to this part of this family. We have no general lower bound for other shapes or time-dependent states.

## Two shapes at the same charge

As we increase ω, the total signed charge Q first falls, reaches a minimum and then rises again. On either side of that minimum we can find two profiles at the same Q. The following examples use radial spacing 1/16 and outer radius 256. The radius column is the root mean square distance from the center, weighted by charge.

| Q | Profile | ω | E/Q | Radius | Charge inside radius 12 |
| ---: | --- | ---: | ---: | ---: | ---: |
| 70 | Compact | 0.98293 | 1.00233 | 7.44 | 93.0% |
| 70 | Diffuse | 0.99462 | 1.00268 | 11.30 | 72.5% |
| 80 | Compact | 0.97237 | 0.99920 | 6.54 | 96.7% |
| 80 | Diffuse | 0.99717 | 1.00187 | 14.85 | 54.9% |
| 110 | Compact | 0.95121 | 0.98880 | 5.95 | 98.8% |
| 110 | Diffuse | 0.99893 | 1.00089 | 23.15 | 28.2% |

The smaller copies in [14](../14-isolation/) started with Q between 103.5 and 131.7 in the main trials. All had E/Q above 1. At a comparable Q of 110, a much more concentrated rotating state is energetically possible. Reaching it would require shedding energy. Escaping waves can also carry away charge. The stationary search alone cannot tell us where a moving peak will end up or how either profile responds to a disturbance.

## What the solver does

Use the [two-field equations](../04-core/) with g = 4.5 and no damping. Write u = F(r) and v = V(r) exp(iωt). The radial Laplacian acting on a function A is (rA)″/r. This gives

```text
0 = ΔF + (1 − F² − gV²)F
0 = ΔV + [g(1 − F²) − 1 − 16V² + ω²]V

I = ∫ V² d³x         Q = ω I
T = ½ ∫ (|∇F|² + |∇V|²) d³x
E = T + ∫ U(F,V) d³x + ω² I/2
```

U is the potential from [04](../04-core/). As in [07](../07-binding/), Q varies continuously. At fixed ω the profile makes E − ωQ stationary. Differentiating along the family gives dE/dω = ω dQ/dω. Thus dE/dQ = ω wherever dQ/dω is nonzero.

1. On a uniform grid from 0 to R we take centered second differences of r(F − 1) and rV. Both transformed fields vanish at the endpoints. This enforces a regular center and sets the outer boundary to vacuum. We extrapolate the central amplitudes from the two nearest interior values using even symmetry.
2. Start at ω = 0.988 with V = 0.25 exp(−r²/32) and F = √(1 − gV²). Newton iteration solves for the interior amplitudes at fixed ω. Each radial node couples to its two neighbors, so we eliminate 2 × 2 blocks from the center outward and substitute back. We require a maximum absolute equation residual below 2 × 10⁻¹² and check positivity and monotonicity.
3. Continue in both directions using the previous solution to start each new solve. To find the minimum we differentiate the radial equations with respect to ω, solve the resulting linear system and locate the zero of dQ/dω. Separately we locate the zero of E − Q. Each search interpolates between two bracketing solutions and solves the equations again.
4. We sum volume terms with weights 4πhr². For T we use the sum of squared nearest-neighbor differences of both transformed fields times 2π/h. In the continuum this follows by integration by parts with zero transformed endpoints. For charge inside radius 12 we use half weight at the last included node.

## Checks and limits

| Grid spacing h | Outer radius R | Minimum Q | ω there | Q at E = Q | ω there |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1/8 | 128 | 66.8171 | 0.990147 | 77.5762 | 0.974571 |
| 1/16 | 128 | 66.8315 | 0.990149 | 77.5910 | 0.974576 |
| 1/32 | 128 | 66.8351 | 0.990150 | 77.5947 | 0.974577 |
| 1/16 | 256 | 66.8315 | 0.990149 | 77.5910 | 0.974576 |

Halving the spacing reduced the change in both charges by a factor close to four. Doubling the radius changed each by less than 10⁻⁷. The most diffuse state depends more on the boundary. At ω = 0.99925, doubling the radius increased Q by 0.28 and the root mean square radius by 0.25.

In unbounded space a uniform spatial rescaling by a factor s changes E − ωQ to sT + s³(E − ωQ − T). A stationary solution has zero derivative at s = 1, so E − ωQ = 2T/3. The `virial` column records the difference divided by Q. Its magnitude was below 10⁻⁵ throughout the scan. The `edge_v` column gives the amplitude one node inside the boundary.

Run `python run.py 16` from the root for a new [profiles.csv](profiles.csv). Each grid has 75 frequency samples and two refined roots labeled `fold` and `binding`. The wider grid also has four pairs at equal charge. Run `python verify.py` for the table checks, independent finite differences of the energy and force, and checks of dQ/dω and dE/dQ on both branches.

[profiles.py](profiles.py) provides `at_charge(q, branch="compact", h=.125, width=128)` and `at_frequency(omega, h=.125, width=128)`. Each returns arrays r, F, V including both endpoints, followed by ω. The charge search covers Q from 67 to 500 for `compact` and 67 to 120 for `diffuse`. Use h of 1/4, 1/8, 1/16 or 1/32 and a radius of at least 96 divisible by h. Prefer radius 256 for diffuse profiles above Q = 100. A direct release on a Cartesian grid changes the spatial discretization. A finite time step also changes the relation between ω, phase advance and measured charge.
