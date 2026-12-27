# 03 · Can a loop support itself?

A loop under tension tends to shrink. A twist squeezed into a shorter distance costs more energy. If these tendencies balance, a disturbed loop could return to a preferred size. What happens when the internal wave can also fade to zero or turn out of its plane?

![Two pairs of length trajectories](recovery.png)

## What the solver found

We started from 432 lengths measured in experiment 02. Each new internal field began perfectly aligned. A single randomly varying sideways kick started the wave. The solver never sets the number of turns. The length responds to the field gradients and local potential. It has no target value in the code.

At tension 0.04 the finest mesh gave the following results.

| Outcome by model time 500 | Cases | Final length in model units |
| --- | ---: | ---: |
| Reached the small-size cutoff | 353 | At or just below 2 |
| Settled with one turn in either direction | 76 | 20.61 |
| Settled with two turns in either direction | 3 | 41.21 |

These are counts in one exploratory sample. The 432 inputs come from 32 boxes and are correlated. Only three two-turn examples settled on the finest mesh. A length of 2 is where integration stops. Nothing in the simulation follows a loop all the way to zero.

Each of the 79 settled fields was then restarted separately in six ways. Except for the stated kicks, restart velocities were zero. Each run used its starting length for its reference mass.

| Disturbance | Outcome |
| --- | --- |
| Compress by 20% | All 79 recovered their former lengths within 0.001 |
| Stretch by 20% | All 79 recovered within 0.001 |
| Raise tension to 0.06 | All 79 retained their turns. The lengths fell to about 15.86 and 31.72 |
| Raise tension to 0.10 | All 79 reached the cutoff |
| Allow a third internal component with a restoring force | All 79 recovered within 0.001 |
| Allow that component to move freely | All 79 reached the cutoff |

The last two tests share the same tiny random kick in the new direction. An extra internal component changes which paths are available to the wave. The model has no extra spatial dimensions. A separate batch started from scratch at tension 0.10. All 432 reached the cutoff on each mesh.

**Important limitation.** This is a reduced model of existing closed loops. Only their measured lengths carry over from experiment 02. We supply a new wave and the coupling to length. There is no 3D bending, collision, reconnection or continuous handoff of the original field. The final internal patterns are nearly static as energy dissipates. The observed integers count spatial turns, independently of the temporal vibration rate.

## Where the numbers come from

Let q run from 0 to 1 around the loop. The internal arrow u(q) has two real components, or three for the tilt restarts. L is the current length, L₀ the initial length of the run, T the tension, and brackets denote the average over q. The local potential is

```text
V(u) = (1 − |u|²)² / 4 + κ u_z² / 2
E = T L + ⟨|u_q|²⟩ / (2 L) + L ⟨V⟩ + L₀ ⟨|u_t|²⟩ / 2
```

The field evolves as a damped wave. The length relaxes in the direction that lowers energy.

```text
u_tt + 0.4 u_t = u_qq / (L L₀) + (L / L₀) [(1 − |u|²)u − κ u_z e_z]
P = ⟨|u_q|²⟩ / (2 L²) − ⟨V⟩ − T
L_t = 0.5 L P
dE/dt = −0.4 L₀ ⟨|u_t|²⟩ − 0.5 L P²
```

The plane has κ = 0 and no z component. With tilt we use κ = 0.15 or 0. A change of winding is possible while the arrow vanishes, while its projection vanishes, or when a grid under-resolves a rapid turn. There is no hard constraint that protects the measured winding.

For a uniformly twisted planar equilibrium with w turns, write s = (2πw/L)². The wave equation gives squared amplitude 1 − s. Substitution into P gives s/2 − 3s²/4 − T. The positive pressure available to offset tension peaks at 1/12. Below that value, the larger-length equilibrium is

```text
s = (1 − √(1 − 12T)) / 3
L* = 2π |w| / √s
```

At T = 0.04 this predicts 20.60745 per turn. The shorter equilibrium uses the other sign and is unstable to changes of length along the relaxed uniform branch. Zero turns have no positive balance of this kind. On a mesh of N sites, replace 2π|w| by 2N sin(π|w|/N). The predicted finite-grid lengths agree with every recorded settled length to within 0.001. This agreement checks the solver against the model. The proportionality follows from the energy we chose.

For a small spatially uniform perpendicular tilt the linear growth term is proportional to s − κ. At T = 0.04 the large-length branch gives s ≈ 0.093. This motivates testing 0 and 0.15. The linear test alone cannot predict the entire subsequent contraction.

## Numerical details

- `harvest.py` reruns experiment 02 at time 4, grid 64³ and kick 1.0. It collects the 432 loops passing the size, clearance and local winding checks. Each starting length is the sum of segment lengths. The original loop geometry then drops out.
- The initial internal field is (1,0). The second component of its velocity is a periodic smoothstep interpolation of zero-mean random values at about one knot per length unit. Each profile has continuous RMS 2.2. NumPy PCG64 uses seed 8675309 plus the loop ID. Pilot sweeps over several kicks informed this choice. Lengths and kicks are dimensionless. We assigned the two experiments the same unit of length as a modeling choice.
- The base grid uses max(64,16 ceil(L₀/4)) sites. The other grids double and quadruple that count and refine the time step. Space uses centered differences and a matching bond energy. A centered damped time step with a Taylor start advances the wave. The logarithm of length uses an explicit Euler update. Each time step is at most 0.05 divided by the mesh factor, and at most 0.60 √(2L₀)/N. Energy checks compare saved snapshots, sampled every unit and at termination.
- Settling requires length above the cutoff, absolute pressure below 0.00001, kinetic energy below 0.000001, minimum planar amplitude above 0.5, maximum adjacent phase difference below 0.3 radians and length change below 0.01 over the last 20 time units. The predicted equilibrium length plays no role in this classification.
- We measure signed winding by summing the principal phase differences of adjacent planar projections including the closing bond, then dividing by 2π. The CSV field `min_amplitude` is the minimum planar projection length. During formation and near cutoff the projection may be tiny and the phase poorly resolved. Use the settled rows to interpret winding. The transverse restart kicks are identical arrays of independent zero-mean normal samples with standard deviation 0.001, using seed 99991 plus the loop ID.
- At tension 0.04 the base, double and quadruple grids produced 75, 76 and 79 settled cases respectively. The last two agreed on the signed settled turn count or cutoff in 429 of 432 trials. The three two-turn cases on the finest grid also had two turns on the other two grids. This agreement is empirical and can depend on floating point details.

## Reproduce or inspect

From the repository root run `python run.py 3` for a new copy of the results under `build/`. Open `index.html` there or in this folder. `study.py` computes results, `model.py` defines the kick and analytic check, and `twist.cpp` evolves the field. `replay.py` exports the two examples to `traces.js`. The optional `figure.py` uses Matplotlib to render the README figure. `harvest.py` optionally replaces `lengths.csv` from experiment 02. Run it from this source folder in a separate checkout before rerunning the numerical study.

## Related work

[Harland, Speight and Sutcliffe](https://arxiv.org/abs/1010.3189) model Hopf solitons with elastic rods that can bend and buckle. [Battye, Cotterill and Pearson](https://arxiv.org/abs/2112.08066) test vortons in a field theory with trapped charge and current. Both address effects omitted here. Our toy equation uses its own energy and a single size variable. It cannot establish that a Hopfion or a vorton formed.
