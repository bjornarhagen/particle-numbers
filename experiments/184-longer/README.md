# 184 · The longer gaps keep the turn count, including with mixed signs

**For each common spacing from 15 through 18, count forward groups and subtract reversed groups. Multiply by the single-group winding U(t). This gives the winding at every tick through 6,000, whatever the order.** All arrangements with at most six groups keep their final winding forever. These results use the exact discrete recurrence with fixed calibration.

The prediction about **why** the extra events cancel only partly survived. The observed partners reflect across the gap exactly in tick and bond. Our distance estimate fell short of guaranteeing that reflection at three spacings.

## Which histories transfer?

Each group marks 0,2,6 for + or 0,4,6 for − relative to its start. Neighboring starts are g slots apart, including the wrap around the ring. Write k for the number of groups and m for the number with sign +. Use U(t) from [124](../124-triples/), the winding on 27 slots with just the forward group. Its 43 gains and 42 losses end at +1.

    W(t) = (2m−k) U(t),    0 ≤ t ≤ 6000,    t an integer.

The [four-sign comparison](PLAN.md#cover-every-order) uses a sector between two group centers, with one more group on each side. Every possible choice of the four signs occurs in the new examples, earlier alternating examples from [148](../148-mixed/), or their reflections. Keeping the four fixed makes more distant groups too far away to change the signed cell classifications through tick 6,000. Across all 64 [sector tests](sectors.csv) the **central two signs alone** predicted every event sign, tick and bond. There were no misses, extras or matches to the control shifted one slot.

Each sector contributes the average of its two central signs times U(t). A boundary bond counts for half in each neighboring sector, so this sums to the formula above. This extends the [shorter certificate](../148-mixed/) on these families. At fixed spacings it also extends how long the orientation measurement of [169](../169-probe/) can predict winding. [154](../154-patterns/) already gave this formula at 14 and a corrected version at 13. Here **each ring uses one spacing**. Mixing spacings calls for a separate proof.

## A closer look at the extra events

Separate the events of isolated groups from everything else. In every one of the 96 [comparisons](contacts.csv) at spacings 13 through 18 all isolated events were present. Their distances from other pulses were sufficient to prove that they transfer. None was at a sector boundary or occupied the reflected position of an extra event.

For a forward group followed by another forward group, these were the last events beyond the isolated history. Bonds are measured from the first group's start.

| g | Tick of last extra event | Gain bond | Loss bond | Reflection clearance in grid sites |
| ---: | ---: | ---: | ---: | ---: |
| 13 | 1,593 | — | 1,409 | −216 |
| 14 | 1,441 | 1,308 | 1,378 | +8 |
| 15 | 1,606 | 1,369 | 1,445 | −2 |
| 16 | 1,787 | 1,440 | 1,502 | −8 |
| 17 | 1,985 | 1,498 | 1,572 | −35 |
| 18 | none | — | — | — |

At 13, the like-sign sector has three extra events. The final loss in the table lacks a reflected partner. It is the missing turn of [139](../139-contact/). Opposite signs there give two or four extra events and zero unmatched. At 14 through 17 **every** sector has exactly two extra events, paired. At 18 every sector has zero, so there is no test of pairing there.

The clearance column uses a comparison with the launch's own reflection. At a bond j=447+r inside a sector of H=128g bonds, write s=min(r,H−r). The nearest possible difference from the isolated group is at least H−448−s sites away. The nearest possible difference from the gap reflection is at least s−192 sites away. Taking the larger leaves at least 64(g−5) sites. In the [weighted estimate](PLAN.md#is-the-extra-activity-symmetric) this supplies at least one comparison everywhere through ticks 1,095, 1,244, 1,393, 1,542, 1,691 and 1,840 for g=13,…,18 respectively.

After that, a positive or zero reflection clearance at an event still suffices for pairing. This worked at 14. At 15 through 17 the extra pair occurs later as the gap grows. The estimate of possible influence grows faster than the available distance. The negative clearances reject the stronger forecast of proof by this bound. Direct signed-cell verification still gives cancellation. At 13 a negative clearance occurs both with and without a partner, so a failed bound alone cannot determine the outcome.

## What persists

The twelve [new trajectories](trials.csv) tested +, +++− and ++−− at every new spacing. Their permanent windings are +1, +2 and 0 respectively. Every trajectory passed the [protection](../115-protect/) and [convergence](../125-limits/) tests at time 150. All 24,390 candidate cells were resolved, including 3,114 signed events. The single group at 15 exactly reproduced the two copies of [136](../136-approach/) in signs and locations, both rounded terminal layers and the doubled nominal energy. All four single groups matched the earlier [139 sector records](../139-contact/sectors.csv) through tick 2,100.

For the all-orders permanence test we maximized the sum of the sector energy bounds over cyclic sign arrangements with fixed (k,m). The [class table](bounds.csv) contains 560 classes per spacing through k=32.

| g | Classes certified | First k with an inconclusive class | Values of m then inconclusive |
| ---: | ---: | ---: | ---: |
| 15 | 65 | 7 | 2, 3, 4, 5 |
| 16 | 67 | 7 | 2, 3, 4, 5 |
| 17 | 67 | 7 | 2, 3, 4, 5 |
| 18 | 71 | 7 | 3, 4 |

This exceeds the forecast of every order through k=4. Inconclusive bounds leave the winding after 6,000 open unless another argument applies, such as exact repetition of a certified ring.

Run `python run.py 184`, then `python -B experiments/184-longer/check.py --details`. Add `--replay` to reconstruct all twelve waves independently. The archived inputs also require full verification of 124, 136, 139, 148 and 154.
