# 49 · What if the walls were just slow?

**All 27 pairs that had reached X = 6 on the main grid went on to X = 12 without another meeting.** Seven had started outside the predicted intervals. Six of the seven separated after exactly the number of meetings associated with the neighboring interval.

This is an exploratory follow-up. We chose it after seeing delayed arrivals and unfinished excursions in [47](../47-escape/). The results of its original, time-limited test still stand.

## Same trajectories, different stopping rules

We repeated all 36 main and nine finer-grid launches from ±8. We changed the half-width from 256 to 448 and the stopping time from 420 to 800. We kept the speeds, solver and detectors of 47. The continuum travel time from a starting wall via the boundary back to X = 12 is 876 at speed one. This is a check on the box size, with no strict guarantee about discrete propagation.

Here are cumulative counts for the main grid, split by whether the **launch speed** was inside or outside the original predicted interval. Each column uses the same launches throughout. An arrival at 12 must occur on the same excursion as the first arrival at 6.

| Stop at | Inside at 6 / 20 | Outside at 6 / 16 | Inside at 12 / 20 | Outside at 12 / 16 |
| ---: | ---: | ---: | ---: | ---: |
| 240 | 20 | 0 | 3 | 0 |
| 250 | 20 | 2 | 3 | 0 |
| 275 | 20 | 6 | 4 | 0 |
| 420 | 20 | 7 | 14 | 0 |
| 460 | 20 | 7 | 20 | 0 |
| 480 | 20 | 7 | 20 | 2 |
| 575 | 20 | 7 | 20 | 6 |
| 800 | 20 | 7 | 20 | 7 |

The outside probes at ±52% of the full width for seven meetings illustrate the problem. They passed 6 at times 248.24 and 249.00, just past the original cutoff. They reached 12 at 477.82 and 478.33. Both made seven meetings. The exception among the seven late arrivals was the lower 52% probe for four meetings. It had **five** meetings, reached 6 at 365.31 and reached 12 at 636.45.

All six inside probes still short of 12 at time 420 arrived between times 430 and 452. As a diagnostic, extend the average speed from 5 to 6 over the remaining six units. The resulting estimate, t₆ + 6(t₆ − t₅), missed the actual arrival time by less than four units in every completed passage. The large delays are consistent with slow travel.

## Limits

By 800 we recorded no subsequent meeting after any passage at 6. The nine outside launches still short of 6 might separate later. Results on a finite interval cannot prove permanent escape or capture. We also changed both the box and duration. The larger box reproduced the common crossing times to within 0.000001 through time 420. On the finer grid the seven-meeting probes repeated the separation classifications, with arrival times at 12 changing by less than 0.1.

Run `python run.py 49` for [extended.csv](extended.csv). The columns follow [47](../47-escape/), with `hits800` counting meetings through the new endpoint. A zero time marks an event that was never observed. `python verify.py` also compares the common part of the two records and checks the arrival estimates.
