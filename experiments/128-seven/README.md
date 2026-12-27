# 128 · Exactly seven slots for a permanent answer?

**Yes, on a specified family of widely separated triples.** Every observation shorter than seven can miss a difference of six permanent turns. Reading seven slots at every starting position gives the correct answer on the entire family. Allowing one more kind of triple, 017, raises the minimum to eight. Another triple of the same width, 037, adds no permanent turns.

The rule on the narrow family is **W = c026**. On the wide family it is **W = c026 + c017**. Each c counts occurrences in one orientation minus those in the other. W is the winding at time 150 and every later time. On these grids it also fixes the limiting wave shape up to overall rotation.

## The two families

The [119 experiment](../119-launch/) found two pairs of rings whose seven-slot differences were the same, even though their permanent winding differences were unequal. Here we ask whether stronger restrictions on the initial patterns can make a seven-slot observation conclusive. We keep the same pulse and the same grid as 119. The reference density for the initial velocity stays at 2/9 even though the new rings are much sparser. Each group has three marks.

| Group | Marks relative to the first | Reversed marks relative to the first | Shortest window showing all three |
| --- | --- | --- | ---: |
| 026 | 0,2,6 | 0,4,6 | 7 |
| 017 | 0,1,7 | 0,6,7 | 8 |
| 037 | 0,3,7 | 0,4,7 | 8 |

Place each group in an interval of eight slots. Use the listed offsets for the forward orientation and reflect the entire interval for the reverse. Thus a reversed 026 starts one slot inside the interval. Use three intervals on the ring. Successive **interval starts** must be 106 to 180 slots apart, including across the seam. The narrow family allows only 026 in either orientation. The wide family allows any of the three groups in either orientation.

For each group count its triples at every possible position and subtract the count of the reversed triples. The marked taps need not be consecutive. For example, the test for 026 reads seven consecutive bits at a time. If the first and last bits are both one, it adds the third bit and subtracts the fifth. Otherwise it adds zero. Summing over all starting slots gives the signed count.

### Why an eighth slot can matter

Take intervals starting at 0, 106 and 213 on a 321-slot ring. Place 026, 017 and 037 in order. Compare with the ring obtained by reversing only the last two groups.

| Orientations | c026 | c017 | c037 | Permanent W |
| --- | ---: | ---: | ---: | ---: |
| + + + | 1 | 1 | 1 | 2 |
| + − − | 1 | −1 | −1 | 0 |

**Every seven-bit word occurs equally often on the two rings.** Even a nonlinear calculation on those counts must give the same answer. The eighth slot exposes both new triples, but the wave calculation assigns a nonzero contribution to only one. The separate lower-bound examples below preserve all pair counts as well.

## What the waves did

| Isolated group | Positive zeros | Negative zeros | Last zero at time | Permanent W |
| --- | ---: | ---: | ---: | ---: |
| 026 | 43 | 42 | 35.325 | +1 |
| 017 | 38 | 37 | 36.3 | +1 |
| 037 | 44 | 44 | 34.6 | 0 |

All three last event ticks matched the forecasts from earlier short rings. The first net change of 026 was **−1** at tick 967. The very next tick undid it. Its last change at tick 1,413 was also −1, this time taking the count from +2 to +1. The permanent contribution cannot be read off the sign of the first or last change.

The new 106-slot blocks reproduce all 248 zeros of the shorter launches, with no extras or matches in the one-slot-shifted control. In hindsight **all 248** transfers were forced by the grid reach argument in the [plan](PLAN.md#what-can-change-when-we-add-space). Every old event cell lay far enough from the nearest differing source to give identical patch corners. Even the smallest distance exceeded its time tick by 617 grid steps. The subcell match therefore gives a consistency check. The absence of new events elsewhere still needed testing.

The calculations covered 244,224,000 cells in space and time. All 2,125 candidates were resolved without subdivision. Starting with 1,536 fractional bits kept the pointwise error bound at most 2⁻³²¹. The 128-bit controls lost the requested bound at tick 212 or 243.

## What needs proof

1. **Which locations can affect a zero?** In the discrete wave a change can travel by at most one spatial site per tick. Many early zeros of a 27-slot launch in [124](../124-triples/) are therefore forced to occur in exactly the same cells after padding. We match the entire signed list including possible new cells, and use the [127 intervals](../127-sites/) to compare locations within each cell.
2. **What survives interactions?** At time 150 a disturbance has traveled at most 46.875 slots either way. There are 49 blank slots on each side of every group in its individual calculation. The exact field at that time on a longer ring consists of these blocks, possibly reversed, and extra uniform background. Winding adds at the joins. A [115 energy bound](../115-protect/) on the **whole assembled ring** can then exclude future changes even after the groups affect one another.
3. **Why can a shorter observation fail?** Take three copies of the same group at spacings 106, 107 and 108. Reverse each group and keep its start. The two rings have identical pair counts at every separation. This follows by counting differences between starts and differences inside the common group separately. Every shorter word sees at most two marks. Its count therefore follows from the pair counts and the number of marks. Yet a nonzero contribution from each group reverses sign. No processing of these shorter word counts can resolve that difference.

The [plan](PLAN.md) gives the complete criteria. The guarantee applies to this exact discrete recurrence. The time and space scales are part of the model. A guarantee from time 150 leaves the earlier history unconstrained, except where we directly verify it. Variable spacing does not imply that the groups have independent dynamics at late times.

Both permanence tests passed for all 446 decisions on the narrow family and all 892 on the wide family. These decisions cover 223 possible total lengths, each with two or four possible absolute windings. The total energy upper bound never exceeded .700. Even the direct test's larger upper bound stayed below .868, against barriers above .942. The separate [125 limit tests](../125-limits/) also passed for every row. For n **slots** the eventual angle step is 2πW/(128n) per spatial site. Nothing in this proof sets a common waiting time for reaching that shape.

## Reproduction

Use `python run.py 128` from the project root. Run `python -B experiments/128-seven/check.py --replay --details` to recompute the integer reference trajectories at every vertex. The independent full replay passed for all three blocks. Without `--replay` the checker relies on the saved trajectory ceilings and candidate lists. The comparison with earlier zeros also depends on the checks in 124 and 127.

The five trajectory files use the conventions of 119. [trials.csv](trials.csv) describes the individual blocks. [states.csv](states.csv) gives the final two layers in units of 2⁻⁴⁰. [envelope.csv](envelope.csv) records the per-step enclosures. [patches.csv](patches.csv) gives the candidate cells and [controls.csv](controls.csv) the precision attempts.

In [contacts.csv](contacts.csv), `source` is the old bond index and `target` its mapped position in the padded ring. `reach` is the first exterior distance in sites. A tick at most this distance makes the old cell's transfer exact. The time and space intervals and the displacement bounds use units of 2⁻³⁶ of a step and a cell, respectively. [classes.csv](classes.csv) records assembly decisions and [125](../125-limits/) convergence tests. The displayed coefficients are rounded. The decisions use rational comparisons.
