# 57 · Can opposite charges survive a head-on collision?

**Our prediction failed at the higher speed.** Two concentrations of opposite charge reappeared at speed 0.28 for all three starting phase settings. At 0.52 the outgoing peaks were too faint and held too little charge in a radius-8 ball. Each half of the box still carried substantial signed charge.

Here charge measures how a complex field rotates in time. It can vary continuously. We started with the compact Q = 110 cloud from [16](../16-profiles/) and reversed one rotation to make a negative charge. We imposed axial symmetry. The clouds can move along the axis or spread radially. Sideways deflection and asymmetric breakup are excluded. This study does not test spatial winding.

## What counted as two outgoing clouds?

The [plan](PLAN.md) required a large signal near the middle, followed by three consecutive final readings with both peaks at least 12 units from the midplane, peak powers at least 0.08 and absolute charges at least 55 in balls of radius 8. The signs had to stay consistent. We sampled every two time units until 172 at the slower speed and 94 at the higher speed. We required agreement after halving both the spatial and time steps, plus agreement in the larger box where tested.

The table gives the **last** reading on the fine grid. Each pair of numbers is in left-to-right order. A pass uses **all three** final readings on both grids. Phase is the extrapolated right-minus-left angle at nominal contact.

| Speed | Incoming signs | Phase | Final ball charges | Final peak powers | Pass |
| ---: | --- | ---: | ---: | ---: | --- |
| 0.28 | + − | 0 | +78.04, −78.04 | 0.139, 0.139 | Yes |
| 0.28 | + − | π/2 | +78.04, −78.04 | 0.139, 0.139 | Yes |
| 0.28 | + − | π | +78.04, −78.04 | 0.139, 0.139 | Yes |
| 0.52 | + − | 0 | +41.57, −41.57 | 0.049, 0.049 | No |
| 0.52 | + − | π/2 | +39.23, −39.23 | 0.052, 0.052 | No |
| 0.52 | + − | π | +40.13, −40.13 | 0.052, 0.052 | No |
| 0.28 | + + | 0 | +70.46, +70.46 | 0.125, 0.125 | Yes |
| 0.28 | + + | π/2 | +94.32, +70.68 | 0.162, 0.126 | Yes |
| 0.28 | + + | π | +92.26, +92.26 | 0.159, 0.159 | Yes |
| 0.52 | + + | 0 | +29.22, +29.22 | 0.028, 0.028 | No |
| 0.52 | + + | π/2 | +51.47, +29.17 | 0.070, 0.028 | No |
| 0.52 | + + | π | +58.30, +58.30 | 0.084, 0.084 | Yes |

Changing the charge threshold to 44 or 66 left every opposite-pair decision intact. The fast positive pair at π failed at 66. Its smallest fine-grid peak power in the final three samples was 0.0824, close to the cutoff. All four single-cloud controls reached the right with positive charge and passed even at 66.

We also tried to overturn the speed difference by moving the observation window. **After seeing the results**, we retested every three-sample window beginning after nominal contact. At speed 0.28 all six standard opposite-pair runs passed every window ending at times 132 through 172. At 0.52 none passed any window. The fast runs still have a shorter follow-up after the encounter. Later recovery remains open.

## Where did the signed charge go?

All runs put at least 89% of the initial total power into |z| ≤ 8 at some sample. Power here is the volume integral of |v|². It can change, and this ratio sometimes exceeded 100%. Central power alone cannot tell us whether two peaks crossed.

For standard opposite-pair launches, **the left charge never fell below 73.97 at a saved time**. Its final value on the fine grid was 96.91–96.92 for slow pairs and 83.74–83.90 for fast pairs. At the higher speed roughly half that charge lay outside the final ball. The accumulated signed transfer through the midplane peaked at sampled values of 33.67–35.82 in those fast runs and ended at 25.93–26.08. Some net current reversed. Local redistribution and spreading matter even though the total charge is zero.

Reflection in z combined with complex conjugation and a constant phase shift preserves each opposite-pair launch. This symmetry enforces equal powers at mirrored points and opposite charges on the two sides. It leaves open **which** side ends positive. The observed signs disfavor a complete swap of the two charges. A rebound, exchange of charge, or formation of new peaks can give the same signs. No measurement here identifies a persistent individual cloud or establishes annihilation.

## Checks on the comparison

* We used the [moving profiles of 18](../18-motion/) at two time layers, then evolved the coupled fields. Occupied halves started with absolute charges between 109.17 and 109.85. Net charge in opposite pairs was below 3 × 10⁻¹⁴ in magnitude. Less than 0.00025% of initial power lay in |z| ≤ 4.
* In a single-cloud run the predicted phase at the origin at time 24/b is zero. We averaged the cells nearest the axis on each side of z = 0 and interpolated the complex value between adjacent times. The measured phase errors on coarse and fine grids were +0.1087 and +0.0273 radians at speed 0.28, and +0.0308 and +0.0075 at 0.52. For two noninteracting copies with opposite charges the relative angle would shift by twice this error with the opposite sign. Individual phases during overlap are ambiguous.
* Reversing both charges in the two coarse opposite-pair runs at phase zero preserved powers and flipped the charge histories. Moving the damping layers farther away changed final ball charges by less than 0.00005 in these two original-sign cases. The grid change mattered more. For example, at 0.52 and π the final peak power dropped from 0.0602 to 0.0524. These checks support the classification, with limited precision on individual peak values.
* Total charge plus absorbed charge, and each half's charge corrected for absorption and midplane current, agreed with their launch values to within 4 × 10⁻¹². The discrete half-step energy plus damping work minus the accumulated integration defect agreed within 10⁻¹². This is a check of the update identity. **The centered physical energy varied more.** Its largest relative change was 3.58% or less, including loss to damping. Adding back damping work reduced that maximum to 0.396% on the coarse grid and 0.098% on the fine grid.

## Reproduce

Run `python run.py 57` to regenerate [starts.csv](starts.csv) and [history.csv](history.csv). The [driver](rotations.py) compares one step of the [cylindrical solver](axial.cpp) to independent flux differences before the 32 runs. Cells have volume 2πρ h². The radial flux uses face radii with zero flux on the axis. The outer faces reflect. Inside the damping layers the friction coefficient is 0.8 times the square of the greater fractional depth. The grid spacings are 0.5 and 0.25 and the time steps are 0.2 and 0.1.

The phase index `offset` is in quarter turns. The start table includes complex readings bracketing nominal contact. In the history, `ql` and `qr` integrate the adjacent-layer charge Im(conj(v_old) v)/dt on either side. `pos` and `neg` sum the positive and negative parts over the full box. `transfer` is positive for net charge flowing to the right. `lz` and `lr` give axial and radial coordinates of the brightest undamped left cell, `lp` its power and `lq` the charge in a ball on the axis at that z. Right columns follow the same convention. Near contact the balls can overlap.

Run `python experiments/57-rotations/check.py --details` to check the 2,160 records and print the comparisons. [The checker](check.py) separates the planned rules from the later timing check.
