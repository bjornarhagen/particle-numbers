# 10 · Can a filled cloud develop a turn?

**The cloud can keep rotating in time without a detectable turn around its center.** In the stronger-coupling round runs, the average direction near the center made about 34 revolutions in time. At time 240, 66–72% of the total internal rotation was still within 12 units of the moving center. The same initial fields with weaker coupling kept only about 10% there.

Imagine drawing an arrow at each point of the cloud. Watch the arrows near the center and they keep turning. Freeze the clock and walk a circle around the center. The arrows need not make a full turn along your walk. These are two different measurements.

## Results

The main grid used four disturbances. The ranges below cover those four runs per row. Q is the signed charge that measures internal rotation. The radius-12 spheres follow the center weighted by |v|⁴.

| Start | Coupling g | Fraction of Q nearby at time 240 |
| --- | ---: | ---: |
| Round | 4 | 10.3–10.4% |
| Round | 4.5 | 66.3–72.4% |
| Round with uniform u | 4.5 | 51.1–51.7% |
| Round with stronger phase noise | 4.5 | 44.0–56.0% |
| Elongated with shear | 4.5 | 65.7–66.8% |

None of the 42 releases produced a strong central one-turn reading on our probes. Even the shear starts, with initial spatial angular momentum Jz/Q between 0.86 and 0.90 on the main grid, missed that test. A weak or off-center turn can escape these probes.

**Smaller circles did find local turns.** With stronger phase noise and seed 1, the local test found unit winding at times 4, 6, 8, 10 and 12 on all three grids. It found none later in the moving search cube for that seed. This test cannot tell whether we saw the same strand each time, or whether a strand left the cube.

An elongated cloud with a smooth phase offset across its middle split into two bright regions in all four trials. That change also altered its energy and momenta. [Experiment 11](../11-phase/) matches those totals and tests four more disturbances.

## Preparation

We evolve the [two coupled fields](../04-core/) in three dimensions with zero damping and reflecting walls. The initial cloud is filled everywhere. We start v = A exp(iθ) and v_t = i v. This gives unit angular speed and Q = ∫ Im(conj(v) v_t) d³x = ∫ A² d³x = 500. The field u starts real and at rest with u = √(1 − 4.5 A²), including in the g = 4 comparison. The uniform control sets u = 1.

The amplitude A is proportional to exp(−[(x/a)² + (y/b)² + (z/c)²]/2) × (1 + 0.1 tanh D₁). D₁ and D₂ are successive sets of [12 tapered random waves](../08-disturbances/disturb.py) from the same seed. The widths (a, b, c) are (9, 9, 9) for round clouds and (12, 6, 10) for elongated clouds. Put X = x/12 and Y = y/6. Angles are in radians.

| Case in [starts.csv](starts.csv) | Initial θ |
| --- | --- |
| round, flat | 0.35 D₂ |
| rough | 1.8 D₂ |
| stretch | 0.35 D₂ + 0.6 (X² − Y²) |
| shear | 0.35 D₂ + 1.2 XY |
| offset | 0.35 D₂ + tanh(x/2.4) [1.5 + 2.4 tanh(y/16)] |

The phase is a single continuous real function with positive amplitude everywhere. All neighboring phase differences start below π/2. Each central probe resolves zero turns at release. This is an exploratory set of starts. We added the stronger noise and offset cases after the first trials.

## Measurements

- [cloud.py](cloud.py) samples every 2 time units through 240. The main grid uses spacing 0.75, time step 0.25 and walls at ±30. We repeat seed 1 at spacing 0.5 with time step 0.2 and separately at the original spacing with walls at ±39. Charge stays within 10⁻⁹ relative error. The largest relative energy change at the 40-unit checks is below 0.5%. The walls can return radiation to the cloud.
- [history.csv](history.csv) records charge on adjacent time layers, Im(conj(v(t−dt)) v(t))/dt integrated over cells. The fractions `moving6` and `moving12` use spheres of radii 6 and 12. A blank in `moving12` means the sphere extends outside the box. The temporal estimate sums principal phase differences between successive complex means of v inside radius 6 and divides by 2π. For the stronger round runs the mean amplitude stayed above 0.29 and sample steps were below 2.01 radians. This estimate assumes no missed revolutions between samples.
- [winding.py](winding.py) checks circles about the moving center with 13 normals along axes and face and body diagonals. Each direction must agree at radii 4, 5 and 6 with both 128 and 64 samples, including closure. We interpolate the field components, require each phase step below π/2 and count a strong reading only if |v| stays at least 0.10 at every sample. The column `unit` counts strong directions with winding ±1. Blanks in `z_turn` indicate unresolved measurements.
- The local search tests every grid face with phase circulation in a cube of half-width 6 around the center. It uses circles of radii 1.5 and 2.5 normal to ∇Re(v) × ∇Im(v) at the face center, with the same sampling checks and minimum amplitude 0.08. Several faces can belong to one strand. The column `local_count` counts qualifying faces. The columns `px, py, pz` locate the strongest agreeing unit pair, even if weak.

Run `python run.py 10` from the root to reproduce the tables and top-down power projections for the main grid. Run `python verify.py` to check the saved results and synthetic fields with known winding.
