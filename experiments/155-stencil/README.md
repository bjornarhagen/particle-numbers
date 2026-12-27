# 155 · One switch controls seven late changes

**Turning on slot 1 changed permanent winding from −2 to −1 on each of three backgrounds.** After tick 1,688 all three switches produced the same seven signed changes at the same ticks and bonds. Moving that added pulse one slot farther away erased all seven in the location control.

## The edit behind a delayed split

[142](../142-hidden/) identified a pair with identical ideal powder scattering and equal cubic memory at one special retention. On 27 slots with six marks each, both rings reached −2 turns. All later changes happened in Y on the same short stretch of the ring. A first gain at **tick 1,840, bond 2,937** eventually led to −1 permanent turn for Y. X stayed at −2.

The shared marks are at slots **0, 16, 17 and 19**. In addition X has marks at 7,8. Y has marks at 1,9. It takes four bit edits in these coordinates to pass from one to the other.

We separated the four edits into the switch at slot 1 and three farther edits at slots 7 through 9. In each row of the table the right-hand ring differs from the left-hand one by just the switch. The background and every other marked pulse are held fixed. In particular an added mark changes the total launch energy. This is the deletion convention used in [124](../124-triples/).

| Distant marks | Switch off | Switch on |
| --- | --- | --- |
| 7 and 8 | X | XP |
| 9 | YM | Y |
| None | C | CP |

### Why a change at one slot can matter

The [plan](PLAN.md) lists the seven cells from the earlier measurements. For the first one, sites 2,937 and 2,938 border the affected bond. Slot 1 starts at site 3,584 when unwrapped across the seam, only 646 steps away. Slot 7 starts at site 4,352 by the same convention, 1,414 steps away. Sites in slots 8 or 9 are farther away by either route.


The [weighted comparison](../139-contact/PLAN.md#why-a-local-transfer-proof-might-work) bounds the field change when one or more of those farther slots change. Through each target tick it is small enough to preserve the sign of a zero or certify the absence of one. The same argument fails if we include slot 1. Failure alone would not show the slot matters. That is why we switched it on and off in fresh launches.

For an arbitrary choice of marks among 7,8,9, the comparison needs a squared amplitude ceiling of 16 up to the target tick. It gives a guarantee about each of the seven cells. It does not rule out additional zeros in other cells. The three rows of the intervention table test full rings, including those other locations.


## What the tests found

All six rings in the table had winding −2 at tick 1,688. With the switch off each stayed there. With the switch on each gained a turn at 1,840, lost it at 1,855 and gained it back at 1,868. The remaining four changes alternated in sign, ending with a gain at 2,136. The target cell predictions passed in all 42 cases. No extra zero appeared anywhere on those seven ticks. Both protection tests and the convergence test succeeded on every new launch.

The late pattern has limits. Before 1,688 the switch affected the winding on the 7,8 background at 165 ticks and on the empty background at 101 ticks. The background with distant mark 9 reproduced the original winding difference at every tick. Thus the seven changes explain the permanent difference on these backgrounds while some earlier changes cancel in time.

We also tested the four shared marks. Starting from CP, we deleted one at a time. In the final control we moved the pulse from 1 to 2, keeping the other four marks.

| Control | Matched signed cells of Y | Last occupied tick | Permanent winding |
| --- | ---: | ---: | ---: |
| Delete 0 | 0 | 1,606 | −2 |
| Delete 16 | 6 | 2,134 | +1 |
| Delete 17 | 0 | 1,688 | 0 |
| Delete 19 | 0 | 1,787 | 0 |
| Move 1 to 2 | 0 | 1,452 | −2 |

The first six signed cells survived deleting slot 16. The seventh disappeared. The first-cell and seven-cell control forecasts all passed even though the distance test guaranteed none of them. Among the four positions where X and Y differ, only slot 1 can account for the first event under the stated bound. Common marks also matter. This conclusion uses the given coordinates, calibration and choice of interventions.

## Verification

Run `python run.py 155` at the project root. Audit the comparisons with `python -B experiments/155-stencil/check.py --details`. Add `--replay` for reconstruction of the nine new launches. Verification from launch also requires the replay of [142](../142-hidden/). The [launch table](trials.csv) follows [119](../119-launch/) and [125](../125-limits/).

In the [cell comparisons](contacts.csv), “extra” counts all other zeros on that tick anywhere around the ring. The distance is to the nearest possible change relative to X when slot 1 is absent and relative to Y when present. A distance of −1 marks identical launches. The [change table](changes.csv) reports individual windings and the three within-background differences whenever any launch changes its winding. It includes tick 1,688 as a comparison point.
