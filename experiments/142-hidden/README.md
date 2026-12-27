# 142 · Equal scattering, equal memory, different turns?

**Yes. Two 27-slot patterns give the same ideal powder intensity at every scattering magnitude and agree on every cubic memory reading at one retention. Yet one settles at −2 turns and the other at −1.** Even agreement on all triple counts allows +1 versus 0 on 24 slots.

The new 36-slot forecast failed. The rings agreed at every winding reading. Most of the 27-slot pairs also tied.

## What separated?

On 27 slots the labels give the three gap lengths a,b,c in the [plan](PLAN.md#fixed-pairs). For example, 127 means 1,2,7. Each has its own exceptional retention. “Through” gives the last tick through which local comparisons guarantee equal counts of gains and losses separately. The last three columns count disagreements among [6,001 readings](comparisons.csv).

| Pair | Permanent X, Y | Through | First different winding | Different event counts | Different winding | Different magnitude |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 127 | −2, −1 | 1,244 | 1,840 | 7 | 4,061 | 4,061 |
| 136 | −1, −1 | 1,244 | — | 0 | 0 | 0 |
| 236 | 0, 0 | 1,393 | — | 0 | 0 | 0 |
| 145 | 0, 0 | 1,244 | — | 0 | 0 | 0 |
| 245 | +1, +1 | 1,393 | — | 0 | 0 | 0 |
| 345 | +1, +1 | 1,542 | — | 0 | 0 | 0 |
| 24 slots | +1, 0 | 200 | 782 | 29 | 5,118 | 5,118 |
| 36 slots | 0, 0 | 1,244 | — | 0 | 0 | 0 |

The 27-slot forecasts passed. One split occurred with a=1 and none with a=3. The geometries 236, 145, 245 and 345 already appeared up to alignment in [103](../103-neighborhoods/). The 24-slot result certifies an earlier numerical observation in [96](../96-triples/). Its event counts first differed at tick 540, well before the winding split at 782. None of the eight tests ended with opposite signs of equal nonzero magnitude.

### Why seven different impulses can change thousands of readings

For 127 the marked slots are

    X   0, 7, 8, 16, 17, 19
    Y   0, 1, 9, 16, 17, 19.

At tick 1,688 both have winding −2. X never changes again. On Y all remaining zeros lie on bonds 2,937 through 2,984, between the shared marks 19 and 0. Gains at ticks **1,840, 1,868, 2,070 and 2,136** alternate with losses at 1,855, 2,037 and 2,082. The last gain remains. This is a retrospective localization from the [event records](patches.csv). Establishing which nearby marks cause it needs a separate test.

On 36 slots the longest common width of consecutive words is ten. The [word counts](PLAN.md#dynamics-and-falsification) let us pair each bond with one on the other ring so that the surrounding launches agree over a long interval. The weighted influence of the other marks stays within the classification error through tick 1,244. The last zero on either ring came at **1,162**, inside that interval. Each ring had 95 gains and 95 losses. Their winding histories agreed despite repeated excursions away from zero. Both the transient and permanent forecasts of a split failed.

## Two measurements of one geometry

Put identical point scatterers on the marked vertices of a regular polygon. For a fixed orientation, each contributes a unit complex amplitude with phase given by the scattering vector dotted with the position. Square the magnitude of the sum. Each ordered pair contributes a term involving its **directed displacement**.

Now average over all directions of the scattering vector in three dimensions. For magnitude Q in radians per unit length, a pair separated by distance r contributes

    sin(Qr)/(Qr),

with value 1 when Qr is zero. This is the equal-amplitude case of [Debye's scattering formula](https://doi.org/10.1002/andp.19153510606). The [IUCr account](https://onlinelibrary.wiley.com/iucr/itc/Ha/ch3o2v0001/) uses a convention with the factor 2π outside its scattering coordinate.

At unit radius, marks ℓ slots apart on n slots have chord length 2 sin(πℓ/n). Thus equal counts at every separation imply identical ideal powder intensity **at every Q**. Measuring more Q values cannot retrieve the lost orientation. For a fixed sample, however, the recorded [chord counts](pairs.csv) show which arrangements differ. The [proof](PLAN.md#what-scattering-can-distinguish) uses the directions of the chords and allows all rotations and reflections of the slot labels.

These statements assume the sites stay fixed and scatter equally. They say nothing about whether atoms would adopt such arrangements. The second measurement uses our separate wave equation along the ring in slot order. The polygon supplies the same marks to both calculations.

All eight pairs gave different directed chord counts under **every dihedral alignment**. The minimum number of unmatched directed chords on one side was 18 in each 27-slot pair, 40 on 24 slots and 90 on 36. It was zero in the reflected control. The comparison concerns the full oriented intensity. We did not test reconstruction from finitely many noisy samples or optimize over arbitrary changes of the coordinate axes.

## Which memory loses the distinction?

On 27 slots use all six choices of gaps in [140](../140-blind/). Each has a specific retention at which the entire sequence of cubic readings agrees. Changing the retention to 1/2 reveals every pair. In contrast the 24- and 36-slot pairs agree on **all triple counts**. For any common linear filter the cube of the filtered value expands into a sum of triple products. Summing over all starting positions thus gives identical readings, however the filter is chosen.

The 24-slot pair comes from [96](../96-triples/). The new 36-slot example starts with these two 12-slot rings from [134](../134-six/).

| Ring | Marked slots |
| --- | --- |
| X | 0, 1, 3, 4, 5, 8 |
| Y | 0, 3, 4, 5, 7, 8 |

They are reflections of one another. Replacing each marked slot i by marks at 3i, 3i+1 and 3i+2 keeps this symmetry. Move the last of the three marks halfway around the new ring. The new offsets are 0, 1 and 20. The reflection relation breaks because the new group has a direction. The common decoration still preserves every triple count. Pick an offset for each of the three marks in a proposed triple. Subtract the chosen offsets. The result counts an original triple on each ring scaled by three, or zero for both. Summing over all 27 choices gives the claim.

## Verification

All sixteen trajectories passed both tests for permanent winding and the convergence test at time 150. The 1,536-bit launches resolved all 19,350 candidate cells. Reflection of the terminal layers negates the winding. For the 24-slot launch, reflecting the whole trajectory also changes the sampling shift from 3/8 to 5/8. Reversing the marks alone while keeping 3/8 need not produce that trajectory.

Use `python run.py 142` from the project root. Run `python -B experiments/142-hidden/check.py --details` to check the geometry, polynomial identities and recorded wave data. Add `--replay` for independent reconstruction from launch. The [plan](PLAN.md) fixes all masks and settings in advance. The [launch tables](trials.csv) use the [119 conventions](../119-launch/) and the convergence criteria of [125](../125-limits/).
