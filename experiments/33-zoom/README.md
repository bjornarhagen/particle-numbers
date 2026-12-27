# 33 · Can we predict a seven-meeting window on a finer grid?

**All 24 speeds predicted to lie inside the four selected windows gave the expected number of meetings.** All 16 outside probes failed to reach the last separation detector before the cutoff. The narrowest window was only about 0.000000029 wide in incoming speed. Moving to a finer grid displaced it by many times its own width.

This is a follow-up to the known φ⁴ resonance windows in [29](../29-windows/). We keep that experiment's real-field restriction, launch separation, detectors and time limit of 240. The [tilt test](../30-tilt/) shows why these results do not extend automatically to a field free to turn in the complex plane.

## Locate the same feature on different grids

We first examined the results of 29. Below the broad band of two meetings near speed 0.198, we found another band near 0.18855 with three meetings. Below that lie still narrower bands with more meetings. To compare widths, use the following procedure on the first three grids.

1. Bracket the three-meeting band containing 0.18855 using 0.1882 and 0.1889 on either side. Bisect toward its two edges. Use the average of the interior bounds as the reference speed.
2. Subtract between 0.000480 and 0.000620 from the reference speed. Use steps of 0.0000002 and two finer surveys down to 0.00000001. Count shared speeds once. This gives 2,461 speeds per grid.
3. For each meeting count, take the widest contiguous sampled band with an outside sample on each side. Break ties toward lower speed. Initially we required three samples inside. Only two adjacent samples hit the narrow seven-meeting band on the third grid. We relaxed that requirement to two and repeated the scan before predicting the final two grids.
4. Bisect between an interior sample and each adjacent exterior sample until the two brackets are at most 10⁻¹⁰ wide. This precision describes the search on a particular grid. It cannot exclude unresolved gaps.

| Spacing | Reference speed | Width for 4 | Width for 5 | Width for 6 | Width for 7 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1/8 | 0.188562911 | 30,187 | 2,273 | 343.2 | 28.83 |
| 1/16 | 0.188571934 | 30,184 | 2,273 | 343.3 | 28.75 |
| 1/32 | 0.188572450 | 30,184 | 2,273 | 343.2 | 28.75 |

Widths use units of 10⁻⁹ in speed. The reference moved by roughly 9,024 of those units between the first two grids, then 516. At equal offsets from that moving reference, 58 of 2,461 results changed on the first refinement and 10 on the second. This helps us find the same features. It does not test a prediction at a fixed speed.

## Predict without moving the reference again

We used time step h/5 throughout. The solver in 29 has fourth-order time and sixth-order spatial accuracy for smooth solutions. As an empirical model, fit each of the two **absolute** edge speeds to a + b h⁴ + c h⁶ using the first three grids. There are exactly enough values to set those coefficients. The actual test uses new grid spacings 1/64 and 1/128. We did no new centering or searches on these grids.

At each predicted center and at ±40% and ±65% of the **full** predicted width, run the collision once. The three inner probes test separation after the specified number of meetings. The two outer probes test whether that count disappears. For the finest grid, the predicted center for seven meetings was 0.187981908581. All three inside reached the detector on the seventh meeting. Neither outside probe reached it during the run.

These checks give evidence for a reproducible sequence of narrow bands. The widths shrink by unequal factors. We selected one part of the speed range after seeing the coarser data. The test establishes neither a dimension nor infinitely many bands. The no-separation outcomes are time limited.

Run `python run.py 33` for [reference speeds](anchors.csv), [aligned samples](scan.csv), [edge brackets](bands.csv) and [new-grid tests](forecast.csv). The offset column uses units of 10⁻⁹. Zero outcome means the three separation detectors did not all trigger by time 240. `python verify.py` reconstructs the band choices and the 40 new test speeds.
