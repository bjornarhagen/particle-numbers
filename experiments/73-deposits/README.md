# 73 · Can the radiation count collisions?

**The energy grew in all 51 comparisons between consecutive meetings. Only four increases matched one calibrated step.** An instantaneous reading could show that more energy had arrived. It could not reliably tell us how many times the walls had met.

The clearest counterexample involved two nearly identical starting speeds. The pair that met **four** times left more energy beyond X = 14 than the pair that met **five** times. The order held at all 129 matched samples from 32 to 48 time units after their respective last meetings.

| Launch | Speed | Meetings | Exterior energy at T = 160, X ≥ 14 | X ≥ 18 |
| --- | ---: | ---: | ---: | ---: |
| 6 | 0.188048204 | 4 | 0.014775 | 0.014504 |
| 7 | 0.188060277 | 4 | 0.017392 | 0.017052 |
| 8 | 0.187992822 | 5 | 0.017308 | 0.015891 |
| 9 | 0.187993731 | 5 | 0.018084 | 0.016666 |

Moving the starting speed within the four-meeting window from its center to the +40% probe reversed the comparison with launch 8. At the second location, launch 7 also exceeded launch 8 at T = 160. In the matched delay window that order held for only 55 of 129 readings there. A simple increasing scale with unequal steps still fails.

## A record without a clock

We used the freely evolving walls of [29](../29-windows/) and the independent solver of [47](../47-escape/). We supplied a pair of initial velocities and let the walls move. A meeting is a downward zero crossing of the real field at X = 0 after recovery above 0.5. This rule also counts the first crossing. We kept these event times separate from the readout.

At a distant location R we measured the energy already present in the field between R and the right edge. The local energy density is [u_T² + u_X² + (1 − u²)²]/2. The readout needs one spatial snapshot of field and velocity. It has no access to the launch speed, event count, elapsed time or earlier field values. We used timing only to calibrate it and decide when to test it.

The [plan](PLAN.md) fixed one energy unit at **0.001641675**. This was the exterior energy at R = 14 in a one-meeting run at speed 0.265, measured 20 time units after the crossing and rounded up to a saved sample. Two time units later the same reading was already 1.433 units. The calibration run is excluded from test totals.

## Did one event make one step?

We tested 25 further moving-wall launches with 110 meetings in total. At R = 14 the two readings followed each meeting by 20 and 22 time units. At 18 we used 25 and 27. We excluded 21 and 27 crowded events, respectively, where a later signal might already have arrived. These travel-time guards cannot separate slow waves from earlier impacts.

| Check | R = 14 | R = 18 |
| --- | ---: | ---: |
| Both readings within 0.25 of the count | 0/89 | 21/83 |
| Both round to the count | 25/89 | 58/83 |
| First-event deposit within 0.25 of one unit | 25/25 | 4/25 |
| Later increase within 0.25 of one unit | 4/51 | 14/43 |
| Positive change between eligible adjacent meetings | 51/51 | 43/43 |
| All late samples within 0.25 | 0/24 | 0/24 |
| Correct nearest integer at T = 160 | 0/21 | 0/21 |

We compared first readings between consecutive eligible events. A positive change can include continued radiation from earlier events. At 14 the later increases ranged from 1.16 to 28.35 units. The stress case at speed 0.213 illustrates the danger. It met five times by T = 180 and left 0.19743 energy beyond 14 at T = 160, more than ten times the amount in either five-meeting example above.

We also tested how long the levels held. At each station, none of 24 completed final windows stayed within even half a unit of the count from delay 32 through 48. One launch at 0.240 ended too soon for the full window. The common T = 160 check required the last meeting by 128. It excluded the same case and three runs where the wall guard had fired. In these runs an escaping wall could itself dominate the reading. We stopped scoring a station when the maximum exterior field first exceeded −0.6.

**Could a better calibration rescue this?** After scoring, we allowed any positive unit and even let it depend on the whole test set. For a target count n, a set of positive energy samples fits within 0.25 only if the unit lies between max(E)/(n + 0.25) and min(E)/(n − 0.25). Count overlapping intervals. At either station the best possible common unit covered only **3 of 24** full late windows or **7 of 21** common snapshots. No choice of unit fixes the reversals.

## Controls and limits

* With stationary initial walls we saw no meeting. The largest normalized reading stayed below 10⁻⁷. A separate traveling packet on the vacuum also gave no meeting, yet its energy at T = 160 would round to 171 units at both stations on both grids. The energy alone cannot distinguish the source.
* Repeating the central six- and seven-meeting launches on a finer grid preserved a reversal at 14. After delay 32, the six-meeting run gave about 10.28 units against 10.21 for seven. By delay 48 they gave 10.61 and 11.58. Both orders repeated on both grids. Increasing the initial half-gap from 8 to 10 preserved the selected counts 1, 4 and 7. Their readings still failed the late test.
* Reading the central field only every 1/8 time unit reproduced 29 of 30 counts. At 0.240 it gave nine meetings against ten using every solver step. A sampled recovery reached 0.49975, just short of the 0.5 threshold. The tenth full-step crossing occurred at time 133.16. This sensitivity concerns the event detector itself.
* We measured a finite exterior region on one side. There is no test here of permanent escape, a persistent local memory device or the information in the full outgoing waveform.

## Reproduce

Run `python run.py 73`. The [driver](deposits.py) uses the [snapshot calculation](deposit.cpp) with the eighth-order spatial stencil and sixth-order time integrator of 47. We sampled every 1/8 through T = 180 on a half-line of length 224. The main and fine grid steps were 1/32 and 1/48, with time steps one fifth as large. The largest sampled relative drift of the full discrete energy was below 1.3 × 10⁻¹².

Each [launch](launches.csv) links to its [time series](signals.csv) and [meetings](meetings.csv). The two columns `first` and `second` are calibrated readings, including for excluded events. Exterior energy uses a positive sum of velocity, potential and squared nearest-neighbor slopes. The [checker](check.py) compares changes in this energy with a trapezoid integral of the separately sampled outward flux. That integral is used only for verification. The difference stayed below 0.6% of peak exterior energy with 10⁻¹² absolute tolerance. Run `python verify.py` at the root.
