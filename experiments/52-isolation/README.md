# 52 · Does a newly formed turn survive in isolation?

**All three newly formed turns appeared at the same positions and orientations on a finer grid. All survived the transfer. From elapsed time 44 through 120, none of their 12 copies registered a strong turn on either set of circles.** At 120 all 12 still had a concentrated core around the brightest eligible site. The four copies of the deliberately prepared control kept a strong turn throughout.

We chose three promising snapshots after seeing [50](../50-formation/). These are individual cases. They cannot tell us how frequently turns form or survive. We wrote down the [selection and survival tests](PLAN.md) before the new runs.

## Did the original turns reproduce?

At each selected time we took the strongest three-circle turn with at least 12 units of clearance from the absorbing layer. We fixed the center and oriented normal from the main grid. On each grid we repeated the evolution up to that time, including the disturbance at 120 for seed 4. The [independent sampler from 10](../10-cloud/winding.py) measured one positive turn at every fixed probe.

Each pair below gives the **main / fine** readings before cutting. The minimum is the lowest amplitude of v across the three circles. Contrast is the mean power |v|² inside radius 8 divided by the mean in the shell from 8 to 12.

| Start | Source time | Minimum amplitude | Contrast | Concentrated on both grids |
| --- | ---: | ---: | ---: | --- |
| Seed 2, negative shear | 62 | 0.117 / 0.124 | 2.079 / 2.055 | Yes |
| Seed 1, positive shear | 72 | 0.209 / 0.208 | 1.854 / 1.834 | No |
| Seed 4, positive shear | 150 | 0.238 / 0.228 | 1.671 / 1.631 | No |
| Prepared control | 62 | 0.451 / 0.451 | 3.235 / 3.104 | Yes |

Concentration requires contrast at least 2, signed charge at least 100 and peak power at least 0.16 inside radius 8. All four starts passed the charge and peak tests. Seed 2 had the weakest turn but was the only spontaneous case to pass the full concentration test on both grids.

## What did isolation change?

For each grid we made two copies. We moved both time layers by whole cells into a fresh box, keeping the exact probe position relative to the grid. We left both layers unchanged through radius 8 and used a cosine taper to reach vacuum at radius 14 or 18. Both cuts preserved the initial turn and its minimum amplitude. They changed the energy, total charge and surrounding waves.

**The cut itself could make a core pass the contrast test.** At the selected seed 1 face on the main grid, contrast rose from 1.854 to 3.292 with cut 14 and 2.354 with cut 18. For seed 4 it rose from 1.671 to 3.028 and 2.138. In both cases the charge, peak and mean power inside radius 8 stayed the same. The taper lowered the shell power.

## How long could we follow a turn?

We started a new clock at transfer and sampled every two units. Each entry gives the **last elapsed time of an uninterrupted chain** for the turn alone / the turn with concentration required from 20 onward. A 0 means the chain reached only the initial sample. An 18 in the second position means the first required concentration check failed.

| Start | Main, cut 14 | Main, cut 18 | Fine, cut 14 | Fine, cut 18 |
| --- | ---: | ---: | ---: | ---: |
| Seed 2 | 2 / 2 | 2 / 2 | 2 / 2 | 0 / 0 |
| Seed 1 | 30 / 20 | 42 / 18 | 32 / 18 | 42 / 18 |
| Seed 4 | 32 / 22 | 34 / 18 | 36 / 20 | 38 / 18 |
| Prepared control | 120 / 120 | 120 / 120 | 120 / 32 | 120 / 120 |

**Our prediction for the prepared control failed in one of four copies.** On the fine grid with cut 14, the detector found 20 strong turn faces at time 34. The highest peak power around any of them was 0.15908, just below 0.16. Five faces passed concentration again at 36. The gap ends the chain under the original rule. As a sensitivity check after seeing this result, we lowered only the peak cutoff to 0.159 and recovered the full chain. The table retains the original cutoff.

For the three spontaneous starts, every turn-only chain ended at a sample followed by **no qualifying three-circle face anywhere in the search region**. Changing the concentration cutoff cannot repair that gap. At time 120 the signed charge within radius 8 of the brightest eligible site ranged from 160 to 282 across the 12 copies. The field could remain concentrated after the strong winding signal was lost.

## What the detector can establish

* The [face search](../50-formation/detector.py) uses the cross product of the gradients of the two components of v as the circle normal. Each center needs at least 6 units of clearance from the absorbing layer. We require one turn of the same sign at radii 4, 5 and 6, minimum amplitude 0.10, agreement at 64 and 128 samples and phase steps below π/2 including closure. A separate count uses radii 1.5 and 2.5 with minimum amplitude 0.08.
* We orient each normal for positive winding. The first face must lie within 2 units of the transferred probe. Later steps allow 3 units of travel. The orientation can change by at most 60° at each step, including the first. We follow all possible continuations. Concentration requires 12 units of clearance and is tested around each linked face. The brightest-site test is separate.
* Multiple faces can sample one strand, and a chain can switch strands. The observations leave open whether weak turns remain, whether a structure left the search region or whether the sampled circles missed it. The cuts and finite observation time also limit what we can infer about the original cloud. [Experiment 53](../53-zeros/) checks for hidden winding throughout the final cores.

## Reproduce

Run `python run.py 52` to regenerate the [fixed probes](probes.csv), [976 sampled states](records.csv) and [6,450 face readings](hits.csv). The [driver](isolation.py) uses spacing 1 and step 1/4 on the main grid, spacing 2/3 and step 1/6 on the fine grid, and the [absorber of 15](../15-escape/) from 24 to the wall at 32. Seed 0 denotes the prepared control.

Run `python experiments/52-isolation/check.py --details` to reconstruct the starting probes from 50, check the charge and energy balances after each cut, and see the starting face counts, longest chains and first failed links. Blank concentration fields in the face table indicate insufficient clearance.
