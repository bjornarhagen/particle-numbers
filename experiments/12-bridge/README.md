# 12 · Does a cloud split abruptly?

**The count jumped while the cloud changed smoothly at the scales we measured.** We found two ways to lose the split at time 40. Moving toward the negative-curvature start made the second peak too dim to pass the higher cutoff. Moving toward the positive-curvature start made the bridge bright enough to join the peaks at the lower cutoff.

## What held up

At the original offset, **the same two peaks stayed separate for every cutoff from 19% through 77%** across all eight disturbances at time 40. Even the brightest bridge was below 19% of the maximum and the dimmest selected second peak was above 77%. This guarantees at least two regions throughout that range. Other small regions could exist as well.

At s = +0.2 the very same field gave one region at 25% and two at 50% in all eight trials. Here are three snapshots from disturbance 1 at time 40. Percentages use that snapshot's highest power.

| Starting phase s | Second peak | Bridge | Regions at 25% | Regions at 50% |
| ---: | ---: | ---: | ---: | ---: |
| −0.5 | 44.5% | 8.0% | 2 | 1 |
| 0 | 80.0% | 11.6% | 2 | 2 |
| +0.2 | 76.0% | 30.8% | 1 | 2 |

Moving away from the offset in each direction gave the same two mechanisms in all eight disturbances and in two grid checks on disturbance 1. We narrowed each of those 20 intervals six times. **Every time we halved the step, the difference between the normalized power distributions fell by a factor of 1.94 to 2.07.** The last pair in every interval differed by less than 0.162% in total variation distance. The largest difference at any single cell was below 0.4% of peak power.

For example, the last pair on the negative side of disturbance 1 had second peaks at 50.008% and 49.977%. On the positive side, the bridge rose from 24.958% to 25.002% while the second peak stayed near 78%. Those extra decimals show why the count changed on this grid. Changing the grid or the disturbance shifted the crossing by more than the final step.

The finite-time calculations show no abrupt change in power at these particular count boundaries. They do not establish that all phase maps behave this way or settle what happens at long times. The range of starting phases that passed the test also changed with time. For disturbance 1 the regular samples passing both cuts ran from −0.4 through +0.125 at time 40 and −0.525 through +0.375 at time 48. Reflected waves can affect later results.

## How to read a split

Picture a landscape where height is the power |v|². Mark everything at or above some height. A second hill can disappear from the marked area if its summit drops below that height. Or the two marked areas can join if the pass between them rises above that height. Both changes can look like two becoming one.

We apply this test to the full 3D array of power values. At every sample, the highest cell is 100%. We count face-connected regions at 10%, 25%, 50% and 75%. For direct comparison with [11](../11-phase/), we ask whether **both 25% and 50% show multiple regions** at time 40. This is a snapshot test. Experiment 11 also used three consecutive samples when dating the start of a split.

For each route on the grid, its dimmest cell limits how bright the connection can be. The **bridge level** is the highest such limit over all routes. A straight line between the peaks could miss a brighter route around a bend.

## From one starting phase to another

The coordinate s moves from negative curvature (−1) through the offset (0) to positive curvature (+1). Each value starts a new release. Time always runs forward from the same initial power and charge densities within each group. We do not change s during a release.

In [pathway.py](pathway.py), let O be the offset term tanh(x/2.4) [1.5 + 2.4 tanh(y/16)] and R = 0.0175 |r|²/2. With the same random field D₂ as in [10](../10-cloud/), we set

```text
θ = 0.35 D₂ + b·r + c₁yz + c₂zx + c₃xy
    + β [cos(πs/2) O + sin(πs/2) R].
```

This is one chosen path through the three original starts. At each s we solve for the six coefficients b, c and a positive scale β using the seven discrete constraints from 11. The initial energy and all components of linear and angular momentum divided by Q match the offset values within 2 × 10⁻¹¹ before rounding. We independently check the full energy, centered momenta, positive starting amplitude and nearest-neighbor phase steps below π/2. All releases start with Q = 500 and zero spatial winding.

## Measuring the change

[bridge.cpp](bridge.cpp) adds cells from highest to lowest power. When regions meet, the higher peak survives. Ties go to the smaller flat array index. A peak's **prominence** is its height minus the level where it joins a region with a higher peak. We choose the secondary peak with the largest prominence. This helps distinguish a separate hill from tiny bumps on the tallest hill. The selected hill can change between samples.

We track both its first merge level (`saddle`) and its connection to the global peak (`bridge`). For the most prominent secondary peak they coincide. Otherwise a higher peak on the same branch would merge later at a lower level and have greater prominence. The column `distance` uses peak cells, whereas experiment 11 measured centers of regions. These distances can differ.

We sample s at intervals of 0.1 for all eight disturbances, using 0.025 for disturbances 1 and 5 on the main grid. We repeat disturbance 1 at spacing 0.5 and separately with walls at ±39. All other settings follow 11. At each regular setting we measure at times 32, 40, 48 and 56.

On each side of s = 0, we locate the first sampled loss of the two-cutoff split at time 40. We then halve that interval six times, keeping the pair with different classifications. The extra releases stop at time 40. This finds one crossing in each starting interval. It cannot rule out a narrow reversal between samples.

For every pair we compare all cells. We divide each power array by its own sum and take half the sum of absolute differences (`tv`, total variation distance). A value of 0 means identical normalized distributions and 1 means no overlap. We also record the largest absolute difference in unnormalized cell power divided by the larger of the two maxima (`max_difference`).

## Reproduce

Run `python run.py 12` from the root. Use `WORKERS=1` for sequential runs. The build runs [synthetic checks](bridge.py) for flat peaks, ties, walls, detours and extra peaks. It compares both original region counts with the independent flood fill from 07 at time 40 on every release. Run `python verify.py` to check the saved measurements, including 120 repeated samples from 11.

There are 330 regular releases and 120 refinements. Charge stayed within 10⁻⁹ relative error at all saved times. The largest relative energy change at time 40 was below 0.027%. Our first run refined only disturbances 1 and 5 and the grid checks. Expanding the refinements to all disturbances reproduced every shared row and all regular integrated projections exactly on this machine.

- [starts.csv](starts.csv) gives each coordinate, refinement depth, maximum phase step, initial energy per Q, largest fit residual and seven fitted coefficients.
- [history.csv](history.csv) records 3D measurements. The peak is in absolute units. The secondary peak, saddle, bridge and prominence are fractions of the peak. Energy change is relative to release and recorded at time 40.
- [brackets.csv](brackets.csv) gives both coordinates and power differences at each refinement. Depth zero is the starting interval.
- Each build saves `sweep-1.npz` and `sweep-5.npz` for the main grid at time 40. The array `s` gives the phase coordinates. The arrays `power` and `maximum` give the integral and maximum along z, indexed by phase sample, x and y. The counts use the original volume.
