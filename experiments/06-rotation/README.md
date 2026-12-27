# 06 · What if the field rotates in time?

**The straight vortex kept much of the rotation nearby. The free ring still shrank.** A conserved quantity can survive the disappearance of the structure that first carried it.

In [05](../05-coupled/) we walked along a loop and counted turns of the second field, **v**. Here we can also stand still and watch the arrow at one point rotate as time passes. We give it an initial push perpendicular to itself and then let go. The model decides how fast it turns from then on.

## Does rotation stay near a straight core?

We took the relaxed vortex from [04](../04-core/), reset all velocities and gave v an initial angular speed of 0.6 radians per unit time. We measured internal angular momentum Q, also called charge in this model. It weights rotation by the square of the local field amplitude. A faint arrow can turn rapidly while carrying very little Q.

| Fine grid, time 16 | Initial Q still within radius 3 | Initial Q still in the box | Turns at the center |
| --- | ---: | ---: | ---: |
| Coupled, no damping | 82.1% | 100% | 1.06 |
| Coupling switched off, no damping | 5.2% | 100% | 2.97 |
| Coupled, damping 0.1 | 19.0% | 20.2% | 0.63 |

Initially 92.3% of Q was within radius 3. All percentages use the initial **whole-box** Q as denominator. With damping, about 94% of the *remaining* Q was near the core at time 16. With coupling switched off, the center turned almost three times but most of Q spread away. Switching off coupling changes the potential energy. The initial fields and velocities are identical in those two runs.

Reversing the push reversed the measured turns and Q while preserving the center amplitude. Doubling the initial speed to 1.2 left 75.5% of the initial Q near the core without damping. There was no external drive.

## Does the rotation hold a ring open?

We supplied a circular vortex of radius 6. Its radius is free to change. The ring can collapse, but the imposed symmetry prevents bending or pinching around the circumference. We repeated the comparison with zero and one prescribed spatial turn along the ring. This isolates internal rotation from spontaneous formation.

Each number below is the **first sampled time with no resolved vortex** on the fine grid. The previous sample was 0.05 time units earlier. All of these runs contained a later vortex after a gap. The detector cannot establish that it was the same object.

| Initial push on v | No turns, no damping | One turn, no damping | No turns, damping 0.1 | One turn, damping 0.1 |
| --- | ---: | ---: | ---: | ---: |
| Rest | 5.65 | 5.85 | 5.90 | 6.15 |
| Rotate at 0.6 | 5.45 | 5.70 | 5.70 | 5.95 |
| Increase amplitude at 0.6 | 5.30 | 5.60 | 5.60 | 5.90 |
| Decrease amplitude at 0.6 | 6.35 | 6.45 | 6.55 | 6.70 |
| Rotate at 1.2 | 5.20 | 5.45 | 5.45 | 5.75 |

The three pushes at 0.6 add identical kinetic energy at every point. Two push along the arrow or against it, leaving zero net rotation. The direction of the push matters. The initially decreasing amplitude delayed the first disappearance most for this radius. That ordering changed at larger starting sizes.

**Where did the rotation go?** In the undamped one-turn run at 0.6, 97.2% of Q began within three units of the ring. At time 4, 52.0% was still in that moving region. At 5.65, just before the first empty frame, it held 19.5%. Total Q remained constant through the gap. The region itself changes volume as the ring shrinks, so its share describes where Q is at each instant, without identifying a transport rate.

## How sensitive is this result?

The [size check](sizes.csv) repeats the undamped one-turn test for five initial radii. These are deterministic comparisons, with no random population to average over.

| Initial radius | Rest | Rotate at 0.3 | Rotate at 0.6 | Rotate at 1.2 |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 3.30 | 3.30 | 3.25 | 3.10 |
| 6 | 5.85 | 5.80 | 5.70 | 5.45 |
| 8 | 8.55 | 8.45 | 8.30 | 8.10 |
| 10 | 11.95 | 11.85 | 11.75 | 11.45 |
| 12 | 14.95 | 14.95 | 15.00 | 14.85 |

The only later first disappearance among these rotating cases was one frame at radius 12. The coarse grid gave a tie there. For radius 6 the faster contraction at 0.6 was already visible when the ring passed radii 3 and 1, before its size approached a grid cell.

## Why steady rotation has a limit here

There is a separate analytical check for this particular interaction. Consider undamped, smooth, localized fields in unbounded 3D space, with u static and v(x,t) = V(x) exp(iωt) rotating at a constant frequency. V can include a spatial twist. This is the type of stationary rotation studied in [Battye and Sutcliffe](https://arxiv.org/abs/0812.3239), with different model parameters here.

Substituting this form in the equations at coupling 4 gives a stationary problem with effective potential

```text
U_eff = (1 − |u|² − 4|V|²)²/4 + (1 − ω²)|V|²/2.
```

For |ω| ≤ 1 both terms are nonnegative. Scale the entire spatial profile by λ. The functional at fixed ω is then λT + λ³P, where T is the integrated spatial gradient energy and P is the integral of U_eff. Stationarity requires its derivative at λ = 1 to vanish, giving T + 3P = 0. This forces T = 0. Only spatially constant fields remain. This applies [Derrick's scaling argument](https://doi.org/10.1063/1.1704233) to the rotating equations.

This rules out that family of steady localized rings in this frequency range. It does not predict the collapse time, cover general oscillations, or apply directly to a pinned straight vortex or a finite box. The initial speed in the simulations is free to change and need not equal a stationary frequency.

A useful next test is to change the attraction while keeping the ordinary vacuum stable. For instance, the potential of 04 at g = 4.5 has a negative term in the rotating effective potential proportional to |V|⁴. At u = 0, |V|² = 1/4 and ω = 0.9 the effective potential is negative. That removes the simple scaling obstruction. It leaves existence, localization and stability to be checked.

## Reproduce and inspect

Run `python run.py 6` from the root. The runner copies the exact straight-core code from 04. Run `python verify.py` for the saved-data checks. All times, lengths and amplitudes are in model units.

- [straight.csv](straight.csv) records the straight restart every 0.2 units. The original square has half-width 12. A wider control uses 24. Q is per unit height. Center turns accumulate the principal angle change at every step. The transverse winding of u stays at one.
- [rings.csv](rings.csv) records every step through time 12. We evolve the coupled equations of 04 at g = 4 in cylindrical coordinates ρ, z, φ. We take v = V(ρ,z,t) exp(imφ) and u independent of φ. This adds −m²V/ρ² to the V equation. The integer m is fixed by construction. At z = 0 only the imaginary part of u is odd. Reflecting outer walls are at ρ = 20 and |z| = 20, extended to 28 in a control. We count turns of u around grid cells in a meridian including the symmetry plane. When there is one ring, we interpolate its equatorial zero and measure Q within distance 3 of it. Blank radius and nearby Q indicate no unique ring.
- [sizes.csv](sizes.csv) gives the last occupied and first empty frames for the size check. Outer walls are at 32. Grid spacings are 0.25 and 0.125, with time steps 0.4 times the spacing. For the radius-6 rest and 0.6 rotation controls, halving the coarse time step changed the first empty time by at most 0.05. Moving the walls left those times unchanged.

For a ring of initial radius R we use a smooth vortex and a localized seed. Let d₋ = (ρ−R)²+z² and d₊ = (ρ+R)²+z². Start u at rest and choose the initial velocity of V from 0, iΩV, +ΩV or −ΩV.

```text
u = (ρ² + z² − R² + 2iRz) / √[(d₋+2)(d₊+2)]
V = 0.387 [exp(−d₋/5) + (−1)ᵐ exp(−d₊/5)]
Q = ∫ Im(conj(v) ∂ₜv) d³x
```

[rotation.py](rotation.py) uses a centered damped step and checks the discrete rotation balance at every step. With a = γ Δt / 2 the centered Q is multiplied by (1−a)/(1+a) each step. The code checks the cylindrical force against a numerical energy derivative and tests the detector on a known vortex and a uniform field. Relative energy drift stayed below 0.05% in the undamped fine-grid ring histories. The checks concern this model and these prepared profiles. They do not establish a general law for vortex lifetimes.
