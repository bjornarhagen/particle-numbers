# 133 · Can the grid change the permanent integer?

**Yes. At the same time step and with the same physical launch, halving the spatial spacing changed the permanent winding from 0 to −1.** This happened on six-mark mask A and again with only three of its marks present. The late loss of one turn occurred on both grids. Only the coarser spatial grid gained the turn back.

| Grid | A | B | Isolated triple P | Late changes on A, approximate event times |
| --- | ---: | ---: | ---: | --- |
| C | 0 | 0 | 0 | −1 at 44.420021, +1 at 46.367793 |
| C₂ | 0 | | 0 | −1 at 44.458797, +1 at 46.159771 |
| F | −1 | +1 | −1 | −1 at 44.284863 |
| F₂ | −1 | | | −1 at 44.297250 |
| G | −1 | | | −1 at 44.245080 |

The integers in the table are the permanent windings under integral normalization. Blank entries were outside the test. Every launch had winding 0 at time 42. The event times use the bilinear interpolation inside each step. For example, the late loss on C occurs in tick 889, ending at 44.45.

The decisive comparison is **C₂ versus F**. Both have d = .025. The time-step changes alone on C versus C₂ and F versus F₂ kept the same permanent winding on A. The next spatial refinement, F₂ versus G, also kept it. These checks disprove grid independence for this discrete update. They leave the limit under further refinement open.

## What is held fixed?

A grid changes two things at once if we rescale a pulse after sampling it. The number of sample points changes, and the same nominal strength can then give a slightly different physical velocity. For the main comparison we define one continuous initial velocity by its exact integrals. Every grid samples that same function at its own site centers. A separate control uses the sample means as in [115](../115-protect/).

The length is 216, divided into 27 slots of width 8. Every arrow initially points to 1 in the complex plane. A marked slot receives a smooth pulse on top of a constant background velocity. The background remains the same even when we delete marks. The [plan](PLAN.md) gives the formulas and all twelve settings.

| Grid | Spatial spacing h | Time step d | Sites per slot |
| --- | ---: | ---: | ---: |
| C | 1/8 | .05 | 64 |
| C₂ | 1/8 | .025 | 64 |
| F | 1/16 | .025 | 128 |
| F₂ | 1/16 | .0125 | 128 |
| G | 1/32 | .0125 | 256 |

The sampled control on A lowered the physical speeds in magnitude by about .207 parts per million on C and .013 on F. The signed events after time 42 stayed in the same ticks and bonds and gave the same permanent windings as in the table. Yet the interval bounds detect a shift in all three events. Each moved by **more** than 2⁻²⁰ of a step in time and 2⁻²⁰ of a bond in space. Keeping the physical normalization fixed matters for a comparison at this precision.

## Why these masks?

The four earlier disagreements all had a similar pair of late changes on the coarse grid. One disappeared on the finer grid. After aligning signs by orientation, the masks shared one translated triple of marks, **0,7,10**. We chose two of the masks and isolated the common triple P. In A the triple runs through slots 17,24,0. In B it runs backwards through 12,5,2.

We tested whether the same changes occurred at the same places after deleting the other three marks. The measurements use the signed zeros after time 42, including any pairs with zero net effect. A step is the time between successive fields. Each spatial bond over that step forms a cell. The [127 test](../127-sites/) bounds a zero's position within that cell.

* All eight predictions from P matched the tick, mapped bond and sign on the full masks. There were two each on A and B on C, two on A on C₂ and one each on A and B on F. No extra late zeros occurred. Shifting the prediction by one more slot missed every time.
* After mapping, the corresponding intervals had identical endpoints. Their widths bound the displacements by at most 15 × 2⁻³⁶ of a step and 5 × 2⁻³⁶ of a bond, both below the planned 2⁻²⁰ threshold. Equal intervals still allow different positions.
* Removing the other marks changed the earlier history substantially. For instance, A on C had 107 gains and 107 losses through time 120. P had 42 of each. The common triple sufficed to reproduce the late grid effect here. This test cannot establish that every mark of P is necessary, or how often the effect occurs on other masks.

## Checks

The nine endpoint forecasts and all twelve late sequences passed. The forecasts for P concerned its late events alone. All 12 runs passed both [115 protection tests](../115-protect/) at time 120 and the [125 convergence test](../125-limits/). On each exact grid the winding persists forever and the field converges to a uniform twist, with a free overall angle. These guarantees concern the discrete recurrence. They do not apply to arbitrary rounded continuations.

Across all 12 launches the records cover 199,065,600 site updates, 21,782 candidate cells and 2,216 resolved zeros with none unresolved. The checker found 1,106 gains and 1,110 losses. Every deliberately low-precision attempt at 128 bits failed the required error budget. Every 1,280-bit start succeeded under the decreasing precision schedule.

## Reproduction

Run `python run.py 133` at the project root. Run `python -B experiments/133-mesh/check.py --replay --details` to reconstruct every reference trajectory. Independent replay passed for all 12 launches. Without `--replay` the checks are conditional on the recorded trajectories.

The [trial table](trials.csv) gives the mask, grid and normalization, then the event counts, winding and terminal tests. `q` and `rate` are the reciprocals of h and d. `r` is the radius in the energy test. [controls.csv](controls.csv) gives the precision attempts. [envelope.csv](envelope.csv) contains the per-step error records. [states.csv](states.csv) gives the last two rounded layers. [patches.csv](patches.csv) gives candidate space-time cells in units of 2⁻⁴⁰ for the field components. [contacts.csv](contacts.csv) gives the signed zeros after time 42. Its interval endpoints are in units of 2⁻³⁶ of a step or bond.
