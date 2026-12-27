# What happens to a twist when the field can tilt?

Experiment 01 · Particle Numbers · 20 December 2026

A toy model for exploring the question about how a pattern can keep its number while it moves. This experiment illustrates known topology and asks which states a particular dynamical model selects. It offers no evidence for a physical origin of arithmetic.

## The result in plain language

Imagine a necklace of little arrows. Each arrow tries to match its neighbors, prefers a length of one, and loses energy as it moves. Walk around the necklace and watch which way the arrows point. Sometimes the directions wind all the way around once or twice before you get back to the start.

I used 1,000 random starts, each replayed with three ways of joining the ends. I also took every settled ordinary ring, reset the velocities, and gave it a small second nudge. The numerical choices below are exploratory. The trials share the same dynamical rules and differ in the starting disturbance.

| Joining rule | Results at model time 400 |
|---|---|
| Ordinary loop | 466 had zero turns, 467 had one, 66 had two and 1 had three, counting both signs |
| Unjoined ends | All 1,000 had a twist signal below 0.000002 in magnitude |
| Half-turn on crossing the join | 767 were near ±0.5, 219 near ±1.5 and 14 near ±2.5 |

For the second nudge the arrows either remained in the plane, could tilt against a weak restoring force, or could tilt freely. I used the same random array of tiny velocities for each condition, applied along a direction within the plane for the first and perpendicular to it for the other two.

| Original turns in either direction | Runs | Stay flat | Weak pull toward the plane | Free tilt |
|---|---:|---:|---:|---:|
| 0 | 466 | 0 | 0 | 0 |
| 1 | 467 | 1 | 1 | 0 |
| 2 | 66 | 2 | 1 | 0 |
| 3 | 1 | 3 | 1 | 0 |

Entries in the last three columns are the final magnitudes of the turn counts. All cases with a remaining turn kept their original sign. These are observations from this particular batch, including only one three-turn example. The result for three turns is especially tentative.

The shape of the nudge matters. A separate test using a perfectly uniform upward kick with the same weak restoring force sent the 67 higher-turn samples toward zero measured twist. An uneven kick left them with one turn. Highly symmetric motion can be sensitive to numerical noise. The linear calculation below predicts when tilting can grow, without predicting which state it eventually reaches.

## How to check it

Read the CSV files directly, or run the following from this folder in a copy of the extracted archive. The first command reads the included tables. The second recomputes and replaces the tables and writes intermediate NPZ files. The tests used Python 3.12 and NumPy 2.3.5 on Linux. A C99 compiler such as GCC or Clang is required to rerun. OpenMP acceleration is optional.

```sh
python3 verify.py
python3 run.py
```

The same random starts are sampled at 256 and 512 sites. Agreement within 0.01 turns was 998/1,000 for the ordinary loop, 1,000/1,000 for the cut and 998/1,000 for the half-turn. The discrete plateaus persisted. A few individual disturbances selected different final states. Only the formation runs were repeated at the higher resolution. Floating-point arithmetic and compiler choices can affect individual outcomes.

## Model and measurements

The domain is one-dimensional. A site's field u has two components in a plane, or three when allowed to tilt. No extra spatial or temporal coordinates are added. The model is a damped nonlinear wave equation in dimensionless units.

```text
u_tt + γ u_t = u_ss + (1 − |u|²)u − κ u_z e_z
```

Here s is position, t is time, γ = 0.10, and the last term acts only on the third component. The length L is 64. The mesh has N = 256 cell centers, spacing h = L/N, and time step h/2. The fine run doubles N and halves the time step. The C solver uses centered second differences, centered damping, and a second-order Taylor start. The join is periodic, free (copy the end cell to the exterior ghost cell), or antiperiodic (negate each field across the join). The half-step shift is imposed by the latter boundary condition.

The field begins at exactly zero, where winding is undefined. The initial velocities have two Cartesian components independently sampled from a Gaussian with standard deviation 0.05 on unit-spaced knots. The endpoints are pinned to zero at initialization. Cubic smoothstep interpolation samples the velocity at cell centers. A NumPy PCG64 stream uses seed 20261220. Every join uses identical Cartesian velocity samples. The solver does not assign or target a winding.

D measures signed circulation in the original plane using neighboring cross products. Let x and y be the first two components. The mean in the numerator uses actual bonds, including the appropriate seam rule. The denominator uses all sites and all components.

```text
D = N/(2π) × mean(x_j y_next − y_j x_next) / mean(|u_j|²)
```

This is a continuous, unrounded signal. It is undefined at initialization. For a uniform planar twist of w turns the discrete prediction is N sin(2πw/N)/(2π). For example, two turns give 1.9991969 on this grid. The source and tables use this signal before any classification. Near-integer signals are classified after settling, well within 0.01 turn. During tilt the signal measures projected circulation and can be fractional. It need not equal a topological winding. Low residual gradients independently check that free-tilt states actually became spatially uniform.

On a continuous loop a nonzero planar field has integer winding by geometry. Once normalized, its directions lie on a circle. Smooth changes that keep the length nonzero preserve this winding, although the model permits the length to vanish and a discrete grid can miss a phase slip between sites. Directions in three components lie on a sphere. A loop of directions can shrink to a point there. This is why selection and retention are empirical questions even though the origin of the allowed whole steps is already understood.

### Prediction for a weak pull

Take a settled planar twist w. Its squared amplitude is 1 − K, where K = 4 sin²(πw/N)/h². To first order a uniform perpendicular deviation z follows

```text
z_tt + γ z_t = (K − κ) z
```

If K exceeds κ, a uniform tilt can grow. When K is smaller, damping reduces the tilt. The critical values for one, two and three turns are about 0.00964, 0.03855 and 0.08671. I chose κ = 0.020 between the first two thresholds to test selective loss of larger twists. The homogeneous kick gave the predicted split in every trial, using peak root-mean-square tilt greater than 0.1 as the growth test through time 150 sampled every 2 units.

For all kick tests the state at time 400 is used with velocity reset. The uniform impulse is 0.0001. Uneven kicks use independent site values of standard deviation 0.0001, seed 20261221. Time after the kick runs from 0 to 400. Each is a separate restart.

## File guide

- `field.c`, `experiment.py` and `follow.py` implement evolution, matched starts, measurement, uniform kick controls and mesh checks.
- `threshold.py` and `robustness.py` test the weak pull and compare spatially varying kicks.
- `closed.csv`, `cut.csv` and `half.csv` contain the formation runs. D1, D8, D320 and D400 are continuous readings at the indicated times. All IDs start at 1 and refer to the same initial disturbance across files.
- `resolution.csv` compares formation outcomes at both resolutions.
- `kicks.csv` contains uniform in-plane and free out-of-plane controls. `restoring_force.csv` contains uniform kicks with the weak pull. `random_kick.csv` contains the matched uneven tests. RMS gradient measures spatial variation and min length records the shortest vector at the stated time.
- `replay.py` and `replay.csv` follow trial 31, the first positive two-turn case, under the matched uneven nudges. The 16 sampled arrows are for display. D uses all 256 sites.
- `run.py` reproduces the tables. `verify.py` checks the data and prints summaries.

## Related work

- [Corman et al., Quench-induced supercurrents in an annular Bose gas (2014)](https://arxiv.org/abs/1406.4073). Figure 2 shows real interference patterns. The equations here are an illustrative model, separate from that experiment.
- [Sonin, Superfluid spin transport in ferro- and antiferromagnets (2019)](https://arxiv.org/abs/1810.07020). Background on how favoring a plane changes stability.
