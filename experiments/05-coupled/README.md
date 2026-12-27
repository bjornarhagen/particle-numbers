# 05 · Can a loop form with a twist of its own?

**Yes, briefly.** We found a loop where one field made a full turn around the strand and the other made a full turn along the loop. The two turns were present together on two grids. The loop still shrank and disappeared.

Imagine a bracelet around a piece of wire. Follow the bracelet to measure the first turn. Follow the wire all the way around the loop to measure the second. These are separate measurements of two fields. Neither count measures how fast anything spins in time.

## A closer look at one event

We chose seed 20261226 after seeing a resolved turn in the coarse survey at time 7. We reran both couplings on both grids and sampled every solver step in a small region. This is a selected example. The finer rerun of this seed is separate from the four fine-grid survey pairs.

At time 6.8 the region held one loop. It split into two, with one turn along the longer branch at time 7. Both grids and both choices of tetrahedral subdivision gave a turn of magnitude one along the longest contour at 6.8, 7.0 and 7.2 in the coupled run.

| Time on the 128³ grid | Loops in region | Longest length | Minimum amplitude of v along it | Turns along it |
| ---: | ---: | ---: | ---: | --- |
| 6.8 | 1 | 22.65 | 0.0137 | 1 |
| 7.0 | 2 | 13.64 | 0.0189 | 1 |
| 7.7 | 1 | 6.68 | 0.0104 | 1 |
| 7.8 | 1 | 5.45 | 0.0037 | Unresolved |
| 7.9 | 1 | 3.41 | 0.0154 | 0 |
| 8.0 | 0 | — | — | — |

The signal became too weak to read just before the measured turn changed. The sampled data do not locate an exact zero or establish how the winding changed. The first empty frame came at **8.0 on the fine grid and 8.2 on the coarse grid**, with or without coupling. Within each grid's time resolution the extra turn bought no visible delay in this example.

We evolved the full box and then inspected the cube of side 8 starting at (3, 21, 1.5). The space-time check from [experiment 02](../02-box/) found one connected surface with Euler characteristic −1 across the split and no escape across the sides of the crop. Length rank is assigned anew in each frame. A split makes the lifetime of a single object ambiguous. The reported interval describes the presence of this family of contours in the region.

## Paired survey

Each pair shared exactly the same two sets of kicks. We used the first eight seeds of experiment 02 at 64³ and repeated the first four at 128³. We sampled times 1 through 16, then 20 and 24. We found **no closed curves in any box at 16, 20 or 24**. Open strands and events between samples remain possible.

| Grid | Coupling | Verified loop observations | Zero turns along | Nonzero turns along | Unresolved |
| --- | ---: | ---: | ---: | ---: | ---: |
| 64³ | 0 | 400 | 0 | 0 | 400 |
| 64³ | 4 | 400 | 50 | 1 | 349 |
| 128³ | 0 | 207 | 0 | 0 | 207 |
| 128³ | 4 | 207 | 26 | 2 | 179 |

Each appearance at a sampled time counts once. These observations can include the same loop more than once. All uncoupled signals and most coupled signals failed the resolution tests. We cannot estimate how often a twist forms from these counts or compare twist rates between conditions.

At time 7 all eight coarse coupled boxes had verified loops. The median of the eight core RMS amplitudes was 0.0679, compared with 0.0233 for the surrounding field. On the fine grid these medians were 0.0777 and 0.0231. These are descriptive comparisons. We sample the core by interpolation along curves, and the surrounding field at grid sites where |u| ≥ 0.9.

## How to reproduce it

Run `python run.py 5` from the root. The runner copies the kick generator, contour detector and space-time tracer from experiment 02 into an isolated build folder. Set `WORKERS=1` to limit memory use. The initial checks compare the uncoupled evolution to experiment 02 and test the winding measurement on synthetic signals.

- [coupled.cpp](coupled.cpp) evolves the two planar fields from [experiment 04](../04-core/) in a reflecting cube of side 32. The centered update uses step 0.4 times the cell width, with damping 0.10 as in experiment 02. Initial u = (1,0), v = (0,0). The velocity of u is the original sideways kick at strength 1. The components of the velocity of v use the same smooth generator with seed offsets 1000 and 2000 and RMS 0.001 each. No loop or spatial twist is supplied.
- [paired.py](paired.py) produces [paired.csv](paired.csv). The original size, clearance and five transverse winding tests select verified loops. Along each such loop we sample v at equal arc intervals of at most a quarter cell. The core RMS weights curves by length. Blank core values indicate no verified loop. We sum wrapped phase increments including the closing segment. We require amplitude at least 0.01 everywhere sampled, phase steps below π/2 and matching counts after dropping alternate samples. These exploratory thresholds leave weak readings unresolved. Denser interpolation cannot recover features lost on the underlying grid.
- [event.py](event.py) writes [event.csv](event.csv) and [event.json](event.json). The close-up includes small closed curves. The CSV reports the longest contour, with a separate flag for the five transverse probes and a second longitudinal reading after reflecting the subdivision. A blank turn count means unresolved or absent. The JSON includes all contours, with samples ordered as x, y, z, v₁, v₂. The final point connects back to the first. Winding magnitudes avoid dependence on tracing direction.

## What could hold the loop open?

Experiment 03 let a loop change length but gave its internal wave a fixed form of support. In 3D the entire field profile can shrink. For a static localized configuration in unlimited space, shrinking all spatial dimensions by a factor λ scales gradient energy by λ and potential energy by λ³. Both terms are nonnegative here. A smaller copy costs less energy. This is [Derrick's scaling argument](https://doi.org/10.1063/1.1704233). The finite box and the pinned straight vortex in 04 have different boundaries. The argument gives no collapse time.

Another possible source of support is rotation in time. With reflecting walls the integrated internal angular momentum Q = ∫(v₁ ∂ₜv₂ − v₂ ∂ₜv₁) d³x obeys dQ/dt = −0.10 Q. This follows directly from the two component equations by integration by parts. Since v starts at zero, net Q starts at zero even with random initial velocities. Local rotations can still cancel. Spatial turns alone do not supply a conserved net rotation.

[Battye and Sutcliffe](https://arxiv.org/abs/0812.3239) studied bending and pinching in a related two-field model. [Battye, Cotterill and Pearson](https://arxiv.org/abs/2112.08066) studied loops supported by trapped charge and current in a gauged model. Our damped equations omit those gauge fields. A useful next test is to give a straight core a controlled rotation, vary damping separately and measure the fraction of rotation that remains near the core before trying a free loop.
