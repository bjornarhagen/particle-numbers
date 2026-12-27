# 61 · Does the cloud select the golden angle?

**No common angle appeared.** The cloud rotated about 57 to 85 times between successive maxima of its central amplitude. The fraction of a turn left over changed with the cloud. The closest mean in the [planned comparison](PLAN.md) was still 7.14° from the golden angle. A prediction using the cloud’s rotation frequency and breathing frequency came within 0.80° per cycle in every main test, including the two new profiles.

## What predicted the step?

A steadily rotating cloud has angular frequency Ω. Give it a small radial push and its center can brighten and fade with angular frequency σ. One breathing period takes 2π/σ, so the field should rotate Ω/σ times between peaks. For example, a predicted 61.332568 turns leaves a direction change of 119.72°. We computed Ω from the time step and σ from the linear equations in [37](../37-spectrum/) before the runs. The detector used neither number to find the peaks.

The table gives the last 144 intervals on each grid. The mean step uses the **total unwrapped phase change** divided by 144, then drops the whole turns. Predictions and measurements are in turns per interval. We kept the profile parameter w fixed across grids. The adjacent-layer charge Q changes slightly. Profiles at 0.983 and 0.985 were absent from the earlier frequency scan and were held out for this comparison.

| w | Grid | Q | Predicted turns | Measured turns | Mean step | Miss from a full return after 144 |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 0.982 | Main | 70.528 | 56.664643 | 56.664478 | 239.21° | 113.46° |
| 0.982 | Fine | 70.662 | 56.694404 | 56.693958 | 249.82° | 25.21° |
| 0.983 | Main | 69.780 | 61.332568 | 61.332449 | 119.68° | 45.85° |
| 0.983 | Fine | 69.912 | 61.361520 | 61.361296 | 130.07° | 9.59° |
| 0.984 | Main | 69.088 | 67.157457 | 67.157337 | 56.64° | 123.62° |
| 0.984 | Fine | 69.218 | 67.183924 | 67.183839 | 66.18° | 170.22° |
| 0.985 | Main | 68.459 | 74.673607 | 74.673491 | 242.46° | 6.22° |
| 0.985 | Fine | 68.587 | 74.694298 | 74.694232 | 249.92° | 11.02° |
| 0.986 | Main | 67.901 | 84.837343 | 84.837231 | 301.40° | 157.94° |
| 0.986 | Fine | 68.027 | 84.845239 | 84.845252 | 304.29° | 102.16° |

The fine-grid angles at 0.982 and 0.985 agree within 0.10°, yet the second cloud makes **18 more whole turns** per interval. On the main grid their angles differ by 3.24°. Dropping whole turns can hide a large change in the motion.

With all three detectors and both 144- and 36-interval windows, the prediction missed by at most 0.796° per interval and by at most 0.307° for the held-out profiles. Those 60 comparisons reuse ten trajectories. The standard deviation of individual steps over 144 intervals ranged from 3.65° to 6.73° on the primary detector. The prediction describes an average. The two frequencies come from the same discretized model as the trajectories.

The golden angle is (3 − √5)/2 turns, about 137.50776°. Its reverse missed by at least 16.04°. The smallest misses for 3/8, 5/13 and √2 − 1 turns were 4.63°, 8.10° and 18.75°. No one of these steps passed the common 2° test.

## Can the measurements separate 137.5° from the golden angle?

An exact 137.5° step is 55/144 turns. Both candidate sequences make progressively closer returns at several of the same lags. A new record means closer than **every** positive earlier lag from the same starting peak. We measured the actual phases at every lag through 144.

| Lag in cycles | Golden miss | 137.5° miss | Clouds setting a new record, out of ten |
| ---: | ---: | ---: | ---: |
| 8 | 20.062° | 20° | 0 |
| 13 | 12.399° | 12.5° | 3 |
| 21 | 7.663° | 7.5° | 0 |
| 34 | 4.736° | 5° | 0 |
| 55 | 2.927° | 2.5° | 0 |
| 89 | 1.809° | 2.5° | 0 |
| 144 | 1.118° | 0° | 0 |

All three detectors agreed on these counts. The 137.5° sequence ties its previous best at 89. The golden sequence improves at every listed lag.

The difference in step is equivalent to a peak timing change of about 0.000138 time units at the measured rotation rates, or about 0.0198 over 144 intervals. The plan required resolving half the difference. On synthetic sinusoidal traces, the accumulated phase error stayed below 0.205° over 144 cycles. But on the cloud trajectories the two grids changed the mean step by 2.89° to 10.61° and the mean period by roughly 0.22 to 0.30 time units. Even the largest **within-grid** change across detectors was 0.0264° per step over 144 intervals and 0.226° over 36. None of these profiles gave the grid agreement needed to distinguish the two close targets.

## Try to break the result

Reversing or quadrupling the initial push on the two held-out profiles moved the primary 144-interval mean by at most 0.045°. Widening the box moved it by at most 0.123°. We also gave both clouds a stronger push at time 42,000. We rotated both time layers by the same radius-dependent phase to preserve charge. The table reports changes **before** removing any full turns.

| w | First 8 intervals vs continuation | Last 36 vs continuation | Last 36 vs before push | Recovery |
| ---: | ---: | ---: | ---: | --- |
| 0.983 | +253.61° | +1.02° | +1.94° | Pass |
| 0.985 | +280.02° | +3.10° | +2.20° | Fail |

All detectors agreed on the planned verdicts. The first pass was marginal. After seeing the results we tried late windows of 24, 48 and 72 intervals. At 48 the first cloud missed its pre-push mean by 2.02°, outside the 2° cutoff. The immediate change also depends on the first peak after the push, when the signal is still adjusting. These two cases give weak evidence for consistent recovery. No stable common candidate qualified for the conditional collision test.

The unpushed control at w = 0.984 had a total excursion of just 1.21 × 10⁻¹³ in central magnitude. A local maximum finder still returned 139, 125 and 46 apparent peaks. None passed the required dip of 2 × 10⁻⁷. Counting local maxima without a signal threshold would assign a breathing period to roundoff.

## Measurement and reproduction

Run `python run.py 61` for the 19 launches. The [driver](golden.py) uses the spherical solver of [17](../17-radial/) on the compact profiles of [16](../16-profiles/). We used spacing and time step (0.25, 0.1) or (0.125, 0.05). The initial push changes the phase by 0.0002 r²/(100 + r²) in the main trials. We used 0.01 for the second push. A fourth-power damping layer starts at radius 240, with the outer wall at 448 or 704. Total charge plus absorption differed from launch charge by less than 1.6 × 10⁻¹¹ at checks every 100 time units.

The primary detector samples complex v at the center every two time units. It smooths |v| with a Hann window extending 80 units on either side of a sample, refines maximum times with three-point parabolas and reads the unwrapped phase by linear interpolation. Other detectors shorten the half-window to 48 or sample every eight units. In the latter case subtract a unit angular frequency before unwrapping and add it back afterward. Phase increments over two units stayed between 1.964 and 1.973 radians. The two unwrappings agreed within 1.7 × 10⁻⁸ radians at shared times. The plan rejects shallow dips and irregular intervals. It discards no individual peaks to improve a window.

Run `python experiments/61-golden/check.py --details` to inspect the results. [The checker](check.py) uses [trial data](trials.csv), recomputes the sparse detector from [250,019 complex samples](series.csv), and checks [all peak sequences](peaks.csv). Each dip belongs to the interval ending at that peak. The first dip is blank. The dense samples are regenerated by the driver.
