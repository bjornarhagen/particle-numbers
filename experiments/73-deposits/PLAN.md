# 73 · Does outgoing radiation remember how many times walls met?

In [29](../29-windows/) and [47](../47-escape/) the walls met at irregular intervals without external forcing. Some of the field energy left in traveling disturbances. Test whether the energy already present far from the collision, at a **single instant**, can tell us how many meetings occurred. The starting speeds and several meeting counts are known. The radiation measurements and the tests below are new.

## Competing explanations

* Each meeting leaves one repeatable deposit of energy. A single calibration should predict a staircase with one step per event and levels that persist between events.
* The steps vary but their energies remain ordered. One instantaneous measurement might then separate the counts, even if the steps are unequal.
* The energy depends on how the walls approach, distort and separate. The same number of meetings may leave different amounts, and more meetings may leave less energy. Unrelated radiation could also fool this readout.

Use the real field and numerical method of 47. Evolve to T = 180 in a box of half-width 224. Use h = 1/32 and d = h/5, with h = 1/48 for repeats. The continuum distance to the boundary exceeds the run duration for disturbances starting near the walls. Check the full discrete energy at saved times, requiring relative drift below 10⁻⁷. No damping, driving, separate clock signal or detector dynamics are added.

## Initial conditions

Launch walls from ±8 as in 47. Freeze their speeds before measuring the surrounding field.

| Cases | Speeds |
| --- | --- |
| Single calibration | 0.265 |
| Other broad windows | 0.267, 0.1988, 0.22645, 0.1884, 0.18841 |
| Narrow windows | The four main-grid center speeds and four +0.40 offsets from 47 for targets 4 through 7 |
| Stress cases | 0.213 and 0.240, which did not separate by 240 in 29 |
| Quiet control | Two walls at rest |
| Radiation control | One packet in each half of the vacuum, no walls |

Also change the half-gap to 10 on the main grid at 0.265 and the centers for targets 4 and 7. Repeat 0.265, 0.1988, 0.1884, all four centers and both controls on the fine grid with half-gap 8 for walls. This gives 30 launches. No speed or intended count enters the energy measurement.

For the packet control set z = |X| − 8, A = 0.15 exp(−z²/2.25), u = −1 + A cos(3z), u_T = √13 A sin(3z) − (3/√13) A′ cos(3z). This prepares a disturbance moving mostly outward. The linear vacuum equation has frequency √(k² + 4) at wave number k. A false reading from these data would limit any interpretation of the energy as a specific record of meetings.

## Independent measurements

Mark meetings by the rule of 29 at X = 0. Require a downward passage through zero, with recovery above 0.5 before marking another. Interpolate these times within the solver step. Check the classifications again from the central samples every 1/8 of a time unit. Save discrepancies. No measured count or time of a meeting is used to evolve the field.

Independently at every saved instant measure the energy E beyond X = R on the right only. Take R = 14 as primary and R = 18 as a second test. Use the energy density [u_T² + u_X² + (1 − u²)²]/2. Use a trapezoid sum for velocity and potential and the squared slope on each interval for the gradient. This positive spatial sum uses the field and velocity at that instant. It has no memory of earlier samples. Also record outward flux −u_T u_X and the maximum u over the same exterior. Stop scoring a detector from the first sample with exterior maximum above −0.6 to guard against including an escaping wall. Report all exclusions. This guard cannot exclude the wall's small tail.

Use **one energy unit** for every case and both radii. Take E at R = 14 from the calibration run 20 time units after its first meeting. Always round inspection times up to the next saved sample, including an exact match. Divide E by the unit. Compare this number to the actual count only for scoring. A reading within 0.25 of the count passes. Also report nearest-integer accuracy, leaving exact ties unresolved. No wrapping, peak detector, elapsed time, event labels or sums of flux enter the readout.

## Failure tests

1. Measure E at delays 20 and 22 after each meeting for R = 14, and 25 and 27 for R = 18. A later meeting could already have sent a signal. Require the next meeting to be at least 10 time units later for R = 14, or 11 for R = 18. This timing guard uses the approximate travel time from the origin. It does not guarantee separate packets. Keep crowded and truncated events in the record. Require both readings to pass for every eligible event. Test that the first reading increases by 0.75 to 1.25 units from the preceding event's first reading, when both events qualify. Use zero as the baseline for the first event.
2. For the final observed meeting require the reading to remain within 0.25 at **every saved sample** from delay 32 through delay 48. Test a common snapshot at T = 160 separately on runs whose last meeting occurred by 128 and with no later meeting through 180. This removes any need to know event times to choose different snapshots for different histories. Keep the calibration launch apart from the test totals.
3. For the wall launches with positive speeds, check whether all final readings in the delay 32 to 48 windows for count n fall below every reading at larger counts. Test the same ordering at T = 160. Give explicit reversals if present. This comparison even allows uneven steps and an arbitrary increasing scale. Compare the main and fine repeats and shifted starts. Require the quiet control to remain below 0.25 throughout. Report whether unrelated radiation at T = 160 yields a false nonzero reading despite zero meetings.

The delay windows are for evaluating arrivals and persistence. A finite exterior energy record cannot establish permanent storage or tell which source produced every wave. Failure of these tests concerns this observable, leaving open what information the full outgoing field carries.
