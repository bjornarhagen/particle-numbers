# 146 · Why the missing turn returns at eleven slots

**The triple across the gap briefly changes the turn count, then gives it back.** At spacings 13 and 12, a reflected triple across the gap had contributed a lasting loss. At 11 the corresponding triple now has offsets 0,2,7. Its net changes consist of four gains and four losses on eight separate ticks. Once they cancel, the original 0,2,6 turn remains.

## Reading the marks in both directions

Repeat the group 0,2,6 every eleven slots. Across one join the marks are

    0, 2, 6     11, 13, 17.

Reading 6,11,13 from right to left, the offsets are 0,2,7. If this smaller pattern explains a gain in its own orientation, reversing it should create a loss. We tried this explanation **backwards**. Starting with the eight extra changes in [139](../139-contact/), we predicted the times, signs and grid locations of zeros in a fresh launch with only 0,2,7 on 27 slots. We also tried the triple 2,6,11 as an alternative source. Its offsets are 0,4,9. The [plan](PLAN.md) records the forecasts and which earlier results we already knew.

A zero marks a possible change in winding. Its sign tells us whether the change adds or removes a turn. Several zeros on the same tick can cancel. We therefore checked the signed events as well as their sum.

## What transfers from one ring to another?

The point halfway across slot 13 on the repeated group maps to the midpoint of slot 0 on the isolated triple. In grid coordinates, reflection sends a site j to 14·128−1−j. Bond j starts at site j and ends at j+1. After reflection it starts at 1,790−j. The symmetric pulse within each marked slot makes this alignment exact at launch on the common marks.

Other pulses are far enough away that the [weighted estimate](../139-contact/PLAN.md#why-a-local-transfer-proof-might-work) limits their influence throughout the relevant time interval. Check the distance to the closest other pulse separately at each event. The [contact table](contacts.csv) records this distance and the result of testing the bound. A successful transfer gives the same tick and reflected bond with reversed sign. It does not determine the location within that bond or exclude additional zeros elsewhere.

## Eight predicted zeros, all found

Each predicted event appeared at exactly the correct tick and reflected bond, with the correct reversed sign. Each was the only zero anywhere on the isolated 0,2,7 ring at that tick. All eight passed the weighted comparison, even though their distance to the nearest different source was **less** than the tick number in each case. Shifting predictions by one slot gave no hits.

| Tick | Bond on 11-slot ring | Bond on isolated triple | Winding of isolated 0,2,7 after this tick |
| ---: | ---: | ---: | ---: |
| 1,218 | 1,265 | 525 | +1 |
| 1,225 | 1,240 | 550 | +2 |
| 1,231 | 1,273 | 517 | +1 |
| 1,235 | 1,256 | 534 | 0 |
| 1,252 | 1,054 | 736 | −1 |
| 1,254 | 1,284 | 506 | 0 |
| 1,416 | 1,292 | 498 | −1 |
| 1,426 | 1,321 | 469 | 0 |

The second triple, 0,4,9, showed 40 gains and 40 losses, **all balanced on their respective ticks**. The 0,2,7 ring also showed 40 of each. Only the eight changes in the table affected a winding reading.

The result on all 6,001 ticks was

    W₁₁ = W₀₂₆ − W₀₂₇.

Adding W₀₄₉ made no difference. Omitting W₀₂₇ or giving it the opposite sign missed 29 ticks each. Both controls still got the endpoint right. This is why testing only the permanent answer would have missed the evidence for the orientation of the interacting triple.

Both isolated launches passed the two protection tests of [115](../115-protect/) and the convergence test of [125](../125-limits/) at time 150. All 1,443 candidate cells were resolved. The endpoint identity therefore persists forever for these exact launches. It concerns total winding. The individual event lists of separate launches need not superpose.

## Verification

Use `python run.py 146` at the project root. Run `python -B experiments/146-rebound/check.py --details` for the event comparisons, error budgets and terminal checks. Add `--replay` to reconstruct both launches independently. Verification from the original launches also uses the full replays of [124](../124-triples/) and [139](../139-contact/).

The [changes](changes.csv) give the winding at each tick with a change on any of the four rings. Each value persists to the next entry. The [launch records](trials.csv) follow [119](../119-launch/) with extra columns from [125](../125-limits/).
