# 207 · Why the atomic ring falls outside the no-slip guarantee

**The experiment measured phase slips. Our one-dimensional bound cannot rule them out under any of the 50 modeled settings.** If we drop the obstacle term, all 50 comparisons pass. That would omit the very part of the apparatus used to drive the slips.

This is a retrospective check against [Wright et al.](https://arxiv.org/abs/1208.3608) It tests whether [205's guarantee](../205-obstacle/) can be applied. A failed estimate gives no critical speed and does not predict a slip.

## The experiment has more than one path around the ring

Three observations limit the comparison.

* The radius at the density peak was 19.2(3) μm. The radial half-width was 10.5(8) μm, more than half the radius at the central values. The estimated chemical potential divided by Planck's constant was about 2,000 Hz, over three times the 600(5) Hz vertical trap frequency. Those scales give no reason to assume frozen transverse motion. See the [trap description on page 2](https://arxiv.org/pdf/1208.3608#page=2).
* The authors report annular vortices above 2 Hz. The winding can then differ between the inner and outer contours. Our one-dimensional field has only one winding at a given time. See [Figure 3 and the discussion on page 4](https://arxiv.org/pdf/1208.3608#page=4).
* The light spot was about 8 μm wide at half maximum and scanned radially. Treating this as the longitudinal width of a one-dimensional potential and setting the ideal interaction scale equal to the reported chemical potential are modeling choices. The [optical procedure](https://arxiv.org/pdf/1208.3608#page=2) does not establish either identification.

## What happens if we make those assumptions anyway?

The [conversion](PLAN.md#formal-projection-with-all-scale-assumptions-visible) removes the reported 1.06 correction from the effective circulation frequency 1.26 Hz. Those values come from the [finite-width analysis](https://arxiv.org/pdf/1208.3608#page=4). This gives a nominal thin-ring frequency of 1.19 Hz, healing length of .331 μm and circumference of about 364 healing lengths.

The resulting uniform sound speed corresponds to about 48.76 Hz around the ring. Even the largest barrier rotation rate, 3 Hz, is below 7% of that scale. The first steps are much lower still. Requiring the drive to reach the **uniform** sound speed cannot account for the observations. This test says nothing about the velocity or sound speed locally inside the density depression.

| Height divided by chemical potential | Fitted first step | Obstacle term B | Largest modeled height covered at that speed |
| ---: | ---: | ---: | ---: |
| .50 | .72 Hz | 2.03 | .204 |
| .57 | .52 Hz | 2.32 | .214 |

The heights use the nominal [Figure 3 labels](https://arxiv.org/pdf/1208.3608#page=3). The text gives .50(7) for the lower setting and a 14(2)% increase for the higher. The step frequencies above come from [Eq. 5](https://arxiv.org/pdf/1208.3608#page=4) with the authors' fitted parameters β=2 and 1. The fit used the observed steps as input. The last column is an approximate sufficient limit in the assumed shape, in the same units as the first.

A full barrier pulse contributes B to the bound in 205. It must fit alongside the speed term within √.939≈.969. Here B alone exceeds that budget. Even without specifying the exact profile, suppose the potential reaches at least half height across 8 μm and is at most 1% of peak on half the ring. Then the [two-region estimate](PLAN.md#formal-projection-with-all-scale-assumptions-visible) gives B above 1.13 and 1.29 respectively. Those width and tail conditions remain assumptions.

## Sensitivity to the interpretation

The [50 projections](projection.csv) combine both heights with five frequency probes and five sets of scale assumptions. Each probe is a calculation, with no claim of a raw experimental observation at that frequency. All compact profiles failed the guarantee. The two-region estimate was enough to explain failure in 46 cases. It was inconclusive at the lower height and zero speed when using 1,000 Hz for the chemical-potential scale, and in three 4 μm cases at zero speed or the lower barrier's fitted step.

At 3 Hz the nominal compact profile admits heights up to about .094. The [controls](controls.csv) pass at .05 and fail at .10. Keeping the corrected 1.26 Hz in the length conversion raises the limit to about .102, so even that nearby .10 result depends on the interpretation. Across all five scale sets the 3 Hz limit ranges from about .079 to .130. The scale sets test sensitivity without assigning any probabilities.

Run `python run.py 207` and `python -B experiments/207-ringdata/check.py --details` from the project root. The [input table](inputs.csv) gives the sources by page. Columns ending in 9 are lower endpoints in units of 10⁻⁹. Add one unit for the upper endpoint. That precision checks the arithmetic on given numbers. It does not reduce experimental uncertainty.
