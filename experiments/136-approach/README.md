# 136 · Moving two groups closer together

**One slot changed the permanent winding from +2 to +1 without changing the count of any seven-bit word.** Moving the second group from slot 14 to slot 13 created a new triple across the gap. In isolation this triple supplied the missing turn at the predicted tick, in the predicted place and with the predicted sign after reflection.

The four spacings and their reflections need **eight bits** if the reader can combine counts freely. Summing one local score around the ring needs **ten bits**. The original seven-bit result still holds for its separated groups.

## A one-slot change

On [widely separated rings](../128-seven/) a group marked at offsets 0,2,6 contributed one permanent turn. We put two such groups on 30 slots. Only the second group's position changes. The [plan](PLAN.md) fixes the pulse, grid and predictions.

| Start spacing g | First group | Second group | Nearest marks from different groups | Permanent winding | Ticks missed by corrected forecast |
| ---: | --- | --- | ---: | ---: | ---: |
| 15 | 0,2,6 | 15,17,21 | 9 slots apart | +2 | 0 |
| 14 | 0,2,6 | 14,16,20 | 8 slots apart | +2 | 0 |
| 13 | 0,2,6 | 13,15,19 | 7 slots apart | +1 | 0 |
| 12 | 0,2,6 | 12,14,18 | 6 slots apart | +1 | 114 |

The first three rings have identical seven-bit counts. Each window sees marks of at most one group. At spacing 12 a new pair enters, but no seven-bit window sees a triple across the gap.

At spacing 13 the last mark of the first group and the first two of the next form **6,13,15**. Read backwards from 15 and the offsets become **0,2,9**. Spacing 12 gives **0,2,8**. The corrected forecast starts with twice the isolated 0,2,6 winding. At these two spacings it subtracts the extra triple's winding because reflection reverses the sign.

The 0,2,6 and 0,2,8 histories come from [124](../124-triples/). We verified 0,2,9 on a separate 27-slot ring, following a timing prediction from [111](../111-subsets/). In all cases the reference density for setting the speed is 2/9. Deleting a mark or adding blank slots leaves the velocity at each surviving pulse unchanged.

## Which event mattered?

At spacing 13 the discrete wave could first combine information from both groups at tick 385. All four rings first changed their winding at tick 967. The readings at spacings 13 and 14 still agreed at every tick up to 1,592. At **tick 1,593** a single negative zero on bond 1,409 took the spacing-13 winding from +2 to +1. The zero occurred at approximately time 39.818535, inside the step ending at 39.825. From that tick onward the two rings stayed one turn apart at every reading.

The isolated 0,2,9 ring had 69 zeros but only one tick with nonzero net change, a gain at 1,593. Reflecting this event placed it on the correct bond. A later pair of zeros at tick 1,985 on the spacing-13 ring cancelled.

### Where the prediction broke

At spacing 12 the reflected 0,2,8 triple correctly forecast a loss, gain and loss at ticks 1,373, 1,387 and 1,428. The forecast then held the winding at +1. The actual winding was **0 on ticks 1,858–1,877** and **+2 on ticks 1,987–2,080**. The permanent +1 was correct, even though 114 of the 6,001 readings were wrong.

**Retrospective check.** After seeing these misses we looked at marks 2,6,12, giving offsets **0,4,10**. Numerical run 2132 in [111](../111-subsets/changes.csv) suggested a match. A separate exact 27-slot launch and independent replay found 42 gains and 42 losses with permanent winding zero. Its four net changes reproduced the entire discrepancy, including the signs and translated bonds 961, 945, 973 and 980. Adding that history removes all 114 misses after the fact. The original forecast score stands.

Only three of the four zeros transferred within 2⁻²⁰ of a step and bond. At tick 2,081 the zero moved by about **.172482 step and .022583 bond**. The shared ticks and bonds therefore hide a measurable change within the cell. This comparison does not establish that the triple alone caused these four events.

## Why eight or ten?

An eight-bit reader can see both ends of a distance-seven pair. Let P₆ and P₇ count marked pairs separated by six and seven slots in the forward direction. The group's orientation is already visible in its seven-bit counts. Write c026 for the count of translated 0,2,6 triples minus the count of translated 0,4,6 triples. The two groups give c026 = +2 forward and −2 on reflection. All eight permanent windings follow from

    W = (c026 / 2) × (4 − P₆ − P₇).

Spacing 13 introduces a pair at lag seven which spacing 14 lacks. This counterexample applies to the seven-bit histogram alone. Extra long-range pair counts could distinguish the inputs.

A fixed local score summed over the ring must satisfy a stronger restriction. Through width nine the **difference** between the two histograms for spacings 13 and 14 is unchanged on reflecting both inputs. No window that short can see a triple across either gap. Internal triples occur equally often between the two rings, leaving only differences that are symmetric under reversal. A sum of local scores therefore gives the **same difference** in the two orientations. The required answers differ by −1 forward and +1 backward. Even a common monotone rounding step cannot reverse this order.

At ten slots we can see the new oriented triple across the gap. Counting each triple against its reverse gives the additive rule

    W = c026 + c028 + c029.

The new reversed triples each subtract one. Reflection reverses all three signed counts. These formulas cover the listed inputs. Repeating a ring m times repeats its whole trajectory by uniqueness, multiplying its counts and winding by m. The seven-bit counterexample persists at every length 30m.

### When do the widths change?

After scoring we checked the least widths needed to recover **all tick readings up to a chosen time** on these eight inputs. Each tick may use its own coefficients.

| Last included tick | Arbitrary use of counts | Sum of local scores |
| --- | ---: | ---: |
| 0–966 | 0 | 0 |
| 967–1,372 | 7 | 7 |
| 1,373–1,592 | 7 | 9 |
| 1,593 onwards | 8 | 10 |

Width six misses orientation at 967. At 1,373 spacing 12 separates, visible in P₆ at width seven. Its contrast with spacing 13 is reflection-even through width eight, forcing width nine for local scores. At 1,593 the spacing-13 contrast with spacing 14 adds the final requirement. For sufficiency, let a,b,c be the current forward windings at spacings 12,13,14. Spacing 15 always equals c. The two formulas become

    (c026 / 2) × (c − (c−a)(P₆−2) − (c−b)P₇)
    (c / 2)c026 + (c−a)c028 + (c−b)c029.

## How well are the locations protected?

At each tick with a net change in an isolated source we mapped every event at that tick onto the larger ring. **All 92 targets** had the predicted sign, tick and bond. No extra event cells occurred at the tested ticks. Shifting the predictions by one more slot missed every target. The measured position differences were bounded by 217 × 2⁻³⁶ of a step and 60 × 2⁻³⁶ of a bond, below the planned 2⁻²⁰ limits.

* In 66 cases the exact step-by-step reach of the grid already implies identical field values at all four corners of the cell.
* In the remaining 26 cases the two fields could differ. The [weighted estimate](PLAN.md#can-a-small-tail-alone-protect-a-prediction) limits how much the distant marks could affect the event cell. Using the certified amplitude ceilings, it puts **all 92** transfers within the 2⁻⁸⁰ error allowance. For example, the spacing-13 event has nearest differing source at distance 1,022 grid sites. Even at tick 1,593 the field difference is less than 2⁻⁴¹⁷. The original event's two-unit rounding box therefore covers the new cell as well. This argument guarantees a transferred zero there. It leaves open what happens in other cells.

The five new launches covered 112,896,000 cells in space and time. All 6,083 candidates were resolved, giving 392 gains and 385 losses. Both permanence tests and the uniform-twist convergence test passed at time 150 for all five. These statements concern the exact discrete update on this grid. [133](../133-mesh/) shows why a different grid needs its own check.

## Reproduction

Run `python run.py 136` at the project root. Run `python -B experiments/136-approach/check.py --replay --details` to reconstruct every reference trajectory. Independent replay passed for all five launches. Without `--replay` the checks rely on the stored trajectories. The two earlier sources require the [124 audit](../124-triples/).

For the retrospective 0,4,10 comparison and the width table, run `python -B experiments/136-approach/recheck.py --replay --details`. This separate audit works in memory and prints the observed differences.

The [trial table](trials.csv) includes the terminal tests from [115](../115-protect/) and [125](../125-limits/). Case 029 is the isolated triple. The other labels give the start spacing. [controls.csv](controls.csv), [envelope.csv](envelope.csv), [states.csv](states.csv) and [patches.csv](patches.csv) use the conventions of [119](../119-launch/).

In [changes.csv](changes.csv) each listed tick gives the winding after the step. Values persist until the next listed tick. `base` doubles the 0,2,6 record. `pred13` uses the earlier forecast and `observed13` uses the new 0,2,9 trajectory for the correction. [contacts.csv](contacts.csv) compares locations at ticks when an isolated group changed its winding. The bond positions are zero-based. Time and space intervals give fractions of a step and bond in units of 2⁻³⁶. Source intervals have their original orientation. The displacement bounds account for reflection.
