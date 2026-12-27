# 04 · Can a second field gather at a vortex?

Picture a cross-section through a straight vortex. The first field, **u**, is zero at the center. Its direction makes one full turn as you walk around the center. We supplied that vortex and held the outer edge fixed. The question is what happens to a second field, **v**, that starts equally weak everywhere.

At the strongest coupling tested, the center amplitude grew from 0.001 to **0.387**. The field stayed much weaker far from the core. At half that coupling the seed faded, even though the force at the very center alone would favor growth.

## Measurements

All rows use model time 80 and grid spacing 0.125. RMS means root mean square. The inner region has radius at most 2. The outer band spans radii 6 through 9.

| Starting field | Coupling g | Center amplitude | Inner RMS | Outer RMS |
| --- | ---: | ---: | ---: | ---: |
| Vortex | 0 | < 10⁻⁸ | < 10⁻⁸ | < 10⁻⁸ |
| Vortex | 2 | < 10⁻⁸ | < 10⁻⁸ | < 10⁻⁸ |
| Vortex | 4 | 0.38727 | 0.29426 | 0.00197 |
| Uniform | 4 | < 10⁻⁸ | < 10⁻⁸ | < 10⁻⁸ |

The three grid spacings 0.5, 0.25 and 0.125 gave center amplitudes of 0.38739, 0.38730 and 0.38727 at g = 4 with the vortex. At the middle spacing, halving the time step or increasing the box width from 24 to 36 changed the final center value by less than 10⁻⁷. The center varied by less than 10⁻⁵ over the last 20 time units at the saved times. This checks localization on a supplied straight core. The setup excludes bending, closure and twist along the core.

## Model and controls

Both fields have two real components. The coupling favors growth of v where u is weak. It also lets v push back on u. We chose the coefficients to keep the small-amplitude restoring force on v the same at |u| = 1 and to keep the potential nonnegative throughout the sweep.

```text
V = (1 − |u|² − g|v|²)²/4 + |v|²/2 + (16 − g²)|v|⁴/4
u_tt + γ u_t = Δu + (1 − |u|² − g|v|²) u
v_tt + γ v_t = Δv + [g(1 − |u|²) − 1 − 16|v|²] v
```

Here Δ is the spatial Laplacian. We take the same cross-section at every height, so the derivatives along the vortex vanish. Start at rest with u = (x,y)/√(x²+y²+2) or u = (1,0), and v = (0.001,0). The second component of v stays zero by symmetry, so the code evolves only its first component. A seed of exactly zero with zero velocity would stay zero.

The square extends from −12 to 12 in both directions in the main runs. The boundary holds u fixed and reflects v by replacing missing neighbors with the edge value. Centered differences in space and time use damping γ = 0.4 and time step 0.4 times the grid spacing, with a Taylor start. Every two time units we check the winding of u on a square of half-width 3 and record the sum of kinetic, nearest-neighbor gradient and potential energies per unit height.

## Why the seed faded at weaker coupling

Freeze the relaxed, uncoupled vortex U at time 80 on the middle grid. For a tiny perturbation w in the second field, the linear force is

```text
A w = Δw + [g(1 − |U|²) − 1] w.
```

The largest eigenvalue of A tells us whether any small pattern can grow against damping. A positive value permits growth. The gradient cost of confining a pattern to a narrow core can outweigh the local gain.

| Coupling | Numerical bounds on the largest eigenvalue | Prediction |
| --- | ---: | --- |
| 2 | −0.20624 to −0.20542 | Decay |
| 4 | 1.12853 to 1.12904 | Growth |

The code iterates a positive test vector with the nonnegative matrix I + 0.2 h² A. The minimum and maximum component ratios (Aw)ᵢ/wᵢ bound the top eigenvalue because averaging them with weights proportional to wᵢ times the positive top eigenvector gives that eigenvalue. The table rounds the computed bounds outward. This check concerns the frozen discrete vortex. The nonlinear runs allow both fields to change.

Run `python run.py 4` from the project root for fresh copies of [core.csv](core.csv) and [modes.csv](modes.csv). [Experiment 05](../05-coupled/) removes the imposed vortex.
