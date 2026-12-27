# 155 · Which edit caused the first unequal impulse?

The hidden pair 127 in [142](../142-hidden/) agrees on every event count through tick 1,839. One ring then acquires a turn on **bond 2,937 at tick 1,840**. All seven later disagreements in event counts, including the first, occur between the same two marked slots. We use these known events to predict *new* interventions.

Keep 27 slots, the launch of 142, and its original coordinates. When marks are added or removed keep the reference density 2/9 in the velocity formula as in [124](../124-triples/). This holds every unedited pulse and background site fixed.

## The four edits

The shared marks are C = {0,16,17,19}. The other marks in X are {7,8}. In Y they are {1,9}. We suspect **slot 1** accounts for the first unequal impulse. The other three changed positions are farther from that bond. Try switching only slot 1 on three distinct backgrounds.

| Background added to C | Without 1 | With 1 |
| --- | --- | --- |
| 7,8 | X from 142 | XP |
| 9 | YM | Y from 142 |
| empty | C | CP |

This gives four new launches. Test the following cells for each of the six entries in the table.

| Tick | Bond | With 1 | Without 1 |
| ---: | ---: | ---: | ---: |
| 1,840 | 2,937 | +1 | empty |
| 1,855 | 2,937 | −1 | empty |
| 1,868 | 2,939 | +1 | empty |
| 2,037 | 2,979 | −1 | empty |
| 2,070 | 2,984 | +1 | empty |
| 2,082 | 2,980 | −1 | empty |
| 2,136 | 2,966 | +1 | empty |

Each nonempty prediction means one zero of that sign. Predict **no additional zeros anywhere on the ring on any of the seven ticks** in these four new launches. This last condition matters. Another compensating zero could remove the effect on winding.

### Which part could be guaranteed?

For a given entry, compare to X when 1 is absent and Y when 1 is present. Any differences occur in slots 7 through 9. For a target bond j, bound the distance of its two endpoints from **all** those slots, including across the seam. Thus

    m = min(j−1279, 4352−j−1).

Check [139's weighted bound](../139-contact/PLAN.md#why-a-local-transfer-proof-might-work) with the amplitude ceilings of both launches at most 16 in squared modulus and 2·2⁻ᵐ·(1289/711)^(tick/2) < 2⁻⁴¹. This would transfer the cell classification for **any** subset of {7,8,9} with the same ceiling through that tick. For each of the four changed slots separately, test the bound if that slot alone can differ. Predict only 1 escapes this exclusion at tick 1,840.

The guarantee is local to each listed cell. The direct interventions test three backgrounds, and any wider conclusion about arbitrary choices among the four edits is conditional on the amplitude hypothesis. We do not attribute the entire trajectory to one mark. X and Y differ at four positions in this alignment. A different alignment or a different intervention may change what “one mark” means.

## Do the common marks matter too?

Make five more launches. In four of them start from CP = {0,1,16,17,19} and delete just one common mark, recording D0, D16, D17 and D19. In the fifth move 1 in CP to 2 instead, keeping the number of marks fixed. Call it SHIFT.

Predict D16 keeps the first cell. Its deleted slot ends 762 sites from bond 2,937, a little outside the distance 1,840 × .4 = 736 associated with unit wave speed. Predict D0, D17, D19 and SHIFT lose that event. These are riskier forecasts. The grid can transmit effects beyond 736 sites and we do not assume a sharp front there. Predict none of the five controls keeps all seven signed events in place. Check every tick from the table for extra zeros and test the actual transfer bound wherever applicable.

For each of the three backgrounds, compare the difference between the two windings **relative to its own value at tick 1,688**. This was the last occupied tick of X. Predict only the seven specified changes in that difference after tick 1,688 through tick 6,000, giving a net increase of one. Also compare the unadjusted winding differences at all ticks. Earlier changes after a single edit are possible. The whole-ring hypothesis can fail even if every local event transfers.

## Verification

Use the [119](../119-launch/) exact procedure for all nine new launches. Try the 128-bit control followed by the first successful budget at 1,536, 2,048 or 2,560 bits. Require safe bits ≥80 and all cells resolved. Test both [115](../115-protect/) permanence routes and [125](../125-limits/) convergence at time 150. A single wrong sign, tick or location rejects the corresponding event forecast. Count successes and failures of the controls separately. Extra zeros on one of the seven ticks reject the no-extra claim for that launch. A failed bound is inconclusive. Any mismatch within a guaranteed comparison invalidates the calculation.

Save the five launch tables plus events at the seven ticks and all winding changes. Independently check the geometry, the nearest-site distances, error budgets, event comparisons and change records. Full verification reconstructs the new trajectories and also needs the replay of 142.
