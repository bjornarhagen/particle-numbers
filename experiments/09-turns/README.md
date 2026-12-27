# 09 · What changes when we give the pattern more turns?

**With the same total internal rotation, the pattern with one turn held together longest.** Both two-turn patterns looked connected at time 180. Extending the runs to 300 showed both splitting. The patterns with three and four turns split earlier.

We set Q = 1,000 and coupling g = 4.5. On a walk around the vertical axis, the direction of v initially makes m turns. We supplied that integer, prepared the profile, disturbed both fields and let them evolve freely in three dimensions. The disturbance did not impose a number of lobes.

| Initial turns m | Radius of strongest v | Energy per Q before disturbance | First split, disturbance 1 | First split, disturbance 2 |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 5.25 | 0.9201 | None by 300 | None by 300 |
| 2 | 9.07 | 0.9558 | 260 | 215 |
| 3 | 13.19 | 0.9795 | 145 | 135 |
| 4 | 18.67 | 0.9951 | 115 | 90 |

The profile measurements use grid spacing 0.5. The time measurements use 0.625, with samples every 5 units. A split starts at the first of three consecutive samples where the field has multiple connected regions above both a quarter and half of its instantaneous peak power |v|². We count cells sharing faces in 3D. In both one-turn runs all three moving circles measured one turn in every frame.

At the finer spacing we repeated disturbance 1 through time 180. The first splits for three and four turns occurred at the same sampled times as on the coarser grid. That run ended too early to check the two-turn split. The walls reflect waves and can affect late behavior. We checked the box size for the initial profiles only.

## Do three turns give three pieces?

At time 180 the first disturbance gave exactly three bright regions for three turns and four for four turns, at both power cutoffs and on both grids. Changing the disturbance gave a different result.

| Disturbance 2 at time 180 | Regions at 25% of peak | Regions at 50% of peak |
| --- | ---: | ---: |
| 3 initial turns | 2 | 3 |
| 4 initial turns | 4 | 5 |

A faint bridge can join regions at the lower cutoff. The counts can also change later. For example, at time 300 both two-turn runs had three regions at both cutoffs. A region count describes the shape of the field at that time. It cannot tell us whether each part carries a turn or survives independently.

Increasing m also changes the radius, energy and field strength. We held Q fixed, so the ordering here concerns these particular prepared patterns. It gives no universal relation between m and lifetime. The system has yet to select its own turn count in this test.

## Reproduce

Run `python run.py 9` from the root. Set `WORKERS=1` for sequential releases. Check the saved tables with `python verify.py`.

1. [profiles.py](profiles.py) minimizes the [07 fixed-charge energy](../07-binding/) numerically using v = V(ρ,z) exp(i m φ + i ω t). The spatial energy includes m²V²/(2ρ²). We start u with no vortex and use the smooth positive tube of 07 with starting radius max(6, 3m) and an extra factor tanh(ρ/2)ᵐ⁻¹ in V. This gives the required order of vanishing at the axis. We reduce the relaxation step to h × min(0.4, 0.82/m) and require maximum force residual below 10⁻⁷.
2. [shapes.csv](shapes.csv) gives all 12 preparations. We interpolate the maximum of |V| in the first layer above the midplane with a parabola through three neighboring radial samples. The two spacings changed this radius by less than 0.018. Moving the outer walls from 40 to 48 at h = 0.5 changed it by less than 0.001. The maximum amplitude on the outer walls stayed below 0.001.
3. [turns.py](turns.py) maps each profile into a cube with walls at ±40. It interpolates in cylindrical radius, applies exp(i m φ) and tapers deviations from the vacuum smoothly across the outer three units of the inscribed sphere. We reuse the [08 random waves](../08-disturbances/) with seeds 1 and 2. The ring radii now differ substantially, so we replace the fixed window with the local initial amplitude |v| divided by its maximum. This puts the disturbance where each pattern carries power. The additive perturbation to v has 5% of its spatial L² norm. We change the phase of u and reset the initial angular speed of v to Q/∫|v|². The perturbation energies differ.
4. We evolve the [05 three-dimensional equations](../05-coupled/) with no damping, at time step 0.4h. [releases.csv](releases.csv) records 12 runs. Charge is conserved to relative tolerance 10⁻⁹ at sampled times. The relative change in centered energy at the 60-unit checks stayed below 0.05%. We measure turns using the [08 moving plane](../08-disturbances/tracker.py) at the initial peak radius and one unit to either side. Blanks mark unresolved measurements. We also test the winding detector on synthetic fields with −4 through 4 known turns.

Each build saves a `projection-h-m-seed.npz` file for each release. Its `power` array sums |v|² along z times the grid spacing, indexed by frame, x, y. The 3D region counts use the original field, so overlapping regions in a projection can still be separate in space.
