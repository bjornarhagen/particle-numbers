# 103 · Can local phase slips predict a later integer?

**Yes, within limits that depend on how far the waves have traveled.** At slot width 16, seven-slot counts predicted both final windings on all 248 comparisons that agreed across grids. Another 56 of 304 comparisons failed the grid test. The seven-slot rule anticipated all ten differences that changed after its short observation window. Ten examples and a gain of 3.29 percentage points fell short of our [planned](PLAN.md) minimums of twelve and five points.

At width 8, the rule corrected 32 of 51 changed differences and spoiled ten that had been right. Its 7.24-point gain cleared the same hurdles on this secondary test. Eight stable differences were impossible for the rule to see because the masks still matched through seven slots.

The reason seven worked so well at width 16 became clear **after scoring**. At the time we stopped the reference waves, every term spanning more than seven slots canceled out of the total signed count. With narrower slots some terms spanned eight or nine. The number seven depends on the launch, grid, slot width and observation time.

## What the forecast uses

Each launch starts at zero winding. At any resolved step we can count signed passages through zero in space and time to get the winding. We ran a different, much larger ring first, with all 2,048 possible eleven-slot neighborhoods appearing once. We recorded each neighborhood's contribution to the total. We then predicted the smaller target rings from their initial binary patterns, before launching them. This requires a substantial reference calculation at each setting.

On the middle grid the local update guarantees that the eleven-slot sum equals the actual target winding through time 4D, where D is the width of one slot. Every protected history agreed tick by tick. Predicting that same integer at 320 is a test of **persistence**. For seven slots the comparable protected time is 2.4D. We tested two rules.

* **Hold** the seven-slot reading at 2.4D.
* **Project** the reference response at 4D down to seven slots. Fill omitted bits independently with probability 2/9 of a mark. Subtract overlap contributions as in the [plan](PLAN.md#predict-beyond-the-short-window). This uses later information on the reference ring. It has no access to the target history.

The difference is X minus Y. Predict each integer and the difference separately by rounding the corresponding unrounded estimates. They need not be arithmetically consistent after rounding. This happened in six stable width-8 comparisons with the seven-slot projection.

## A correct forecast with a close counterexample

Take the sparse [pair 16](pairs.csv) from [100](../100-obstructions/). Set D = 8, damping .06 and strength 2.2 with the even pulse. This is setting 10 and [runs 4888–4899](trials.csv).

| Reading | X | Y | Difference |
| --- | ---: | ---: | ---: |
| Time 19.2 on the middle grid | 0 | 0 | 0 |
| Time 32 on **each** grid | 0 | 0 | 0 |
| Seven-slot projection before rounding | 2/9 | 7/9 | −5/9 |
| Seven-slot forecast | 0 | 1 | −1 |
| Time 320 on **each** grid | 0 | 1 | −1 |

The middle-grid windings first differed at 26.35 and later tied again. After 32 the last change on Y was a positive slip at 41.30. X changed from −1 to 0 at 43.10. There were several other changes in between. The eleven-slot hold missed the result.

**Why did the seven-slot estimate say −1?** Place the seven bits at each of five offsets inside the eleven-bit window, starting at zero. For each placement take the alternating sum on the eight words that distinguish this pair. The six-slot overlap terms cancel. In the recorded time-32 table only two placements contributed.

| Offset | Condition | Contribution |
| --- | --- | ---: |
| 2 | Immediate right neighbor empty / marked | −1 / +2 |
| 3 | Immediate left neighbor empty / marked | 0 / −1 |

All other omitted bits canceled. If both neighbors have completion probability p, the difference is exactly **−1 + 2p**. At p = 2/9 it just crosses the rounding threshold. At p = 1/2 it is zero. Even an all-empty completion would have predicted −1 here.

Now swap X and Y in **pair 19**. Its seven-word difference is identical to pair 16's. At the same setting its two final integers were both zero on all four grids. The seven-slot difference forecast therefore failed. In the original order this was a false +1. The same short contrast cannot predict both results with a common linear weight.

## Where the longer terms went

In the retrospective audit, write the eleven-slot response as a sum of products of occupied bits. For example a product at offsets 0, 4 and 6 counts starts where those three positions are marked, whatever happens in between. Inclusion-exclusion gives its coefficient exactly. On summing around the ring, translated copies count the same starts. Add their coefficients and discard those whose total is zero. The span of a surviving product includes both ends.

| Setting within each width | Pulse | Damping | Strength | Largest span at D = 16, time 64 | Largest span at D = 8, time 32 |
| --- | --- | ---: | ---: | ---: | ---: |
| 0 / 8 | Even | .06 | 1 | 0 | 8 |
| 1 / 9 | Even | .06 | 1.6 | 4 | 8 |
| 2 / 10 | Even | .06 | 2.2 | 7 | 8 |
| 3 / 11 | Even | .16 | 1.6 | 0 | 0 |
| 4 / 12 | Septic | .06 | 1 | 0 | 6 |
| 5 / 13 | Septic | .06 | 1.6 | 6 | 8 |
| 6 / 14 | Septic | .06 | 2.2 | 7 | 9 |
| 7 / 15 | Septic | .16 | 1.6 | 2 | 4 |

Zero means the whole sum vanished. A product of span at most seven survives the seven-slot projection intact. Translation cancellation also survives because each translated term is averaged with the same probability and then summed over all starts. Thus the projection at width 16 reproduced the time-64 total exactly, for any cyclic pattern using the same pulse and normalization. This conclusion concerns the computed tables. The later agreement at 320 still needs testing.

For pair 16 at setting 10 only three nonzero products occurred on either mask. Here is their complete contribution to the time-32 reading.

| Required marked offsets | Coefficient | Starts on X | Starts on Y |
| --- | ---: | ---: | ---: |
| 0, 1, 6 | +1 | 1 | 1 |
| 0, 4, 6 | −1 | 1 | 0 |
| 0, 6, 7 | −1 | 0 | 1 |

The last row cancels the difference produced by the second row. It spans eight slots. The successful projection averaged away part of a real cancellation. This calculation does not tell us which groups of marks caused the later changes.

## Scores and attempts to break the prediction

There were 38 pairs of 27-slot masks per setting. Each comparison matches every ordered pair count. Grid disagreements count as misses in each column. Equal final integers are common and favor predicting a zero difference. In the last column the denominators are stable unequal cases only.

| D | Rule | Both integers correct / 304 | Difference correct / 304 | Unequal difference correct |
| ---: | --- | ---: | ---: | ---: |
| 16 | Zero | 172 | 230 | 0 / 18 |
| 16 | Hold at seven | 222 | 238 | 8 / 18 |
| 16 | Project at seven, p = 2/9 | 248 | 248 | 18 / 18 |
| 16 | Project at seven, p = 1/2 | 248 | 248 | 18 / 18 |
| 16 | Hold at eleven | 248 | 248 | 18 / 18 |
| 8 | Zero | 128 | 219 | 0 / 58 |
| 8 | Hold at seven | 161 | 226 | 10 / 58 |
| 8 | Project at seven, p = 2/9 | 231 | 248 | 36 / 58 |
| 8 | Project at seven, p = 1/2 | 199 | 233 | 32 / 58 |
| 8 | Hold at eleven | 236 | 249 | 38 / 58 |

Eleven slots cleared the planned 80% and 75% hurdles at width 16, with 81.6% and 100%. No stable difference changed after time 64. At width 8 it missed both with 77.6% and 65.5%. There were 28 stable differences that changed after time 32.

* At width 16 the seven-slot projection corrected 45 of 45 changed individual integers, including both sides of 16 pairs where the difference held. It spoiled none. At width 8 it corrected 131 of 196, including both sides of 41 of 65 such pairs, and spoiled six previously correct integers. Individual errors were 28 low and 43 high. Difference errors were 20 low and nine high. Seven false gaps and one wrong sign were among them. In pair 10 at setting 14 the forecast difference was +2 and the result was −1.
* Among the 32 comparisons per width first distinguishable at seven slots, 26 and 28 were stable respectively. The projection corrected both changed differences at width 16. At width 8 it corrected all three changes and spoiled four ties. There were zero stable unequal outcomes at width 16 and eight at width 8 with first distinction beyond seven. All eight were missed as required by their matching seven-word counts.
* [Control pair 38](pairs.csv) on 36 slots has the same first distinguishing length but each mask is reflection symmetric. With the even pulse each signed winding stayed zero at every tick on every grid. The directional pulse allowed nonzero turns, including (+8,+8) at setting 7. Six of eight directional comparisons agreed across grids. None of those six retained a difference. We excluded these controls from all scores above.

### Resolution, pulse and strength

Each row gives 38 comparisons. Entries under seven and eleven count correct pairs of endpoints, followed by correct differences. Seven uses the 2/9 projection. The first four settings of each width use the even pulse. See the span table for strength and damping.

| Setting | Stable | Stable unequal | Seven | Eleven |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 38 | 0 | 38 / 38 | 38 / 38 |
| 1 | 38 | 8 | 38 / 38 | 38 / 38 |
| 2 | 38 | 6 | 38 / 38 | 38 / 38 |
| 3 | 38 | 0 | 38 / 38 | 38 / 38 |
| 4 | 38 | 0 | 38 / 38 | 38 / 38 |
| 5 | 12 | 3 | 12 / 12 | 12 / 12 |
| 6 | 8 | 1 | 8 / 8 | 8 / 8 |
| 7 | 38 | 0 | 38 / 38 | 38 / 38 |
| 8 | 38 | 4 | 38 / 38 | 38 / 38 |
| 9 | 38 | 12 | 35 / 36 | 35 / 36 |
| 10 | 33 | 16 | 12 / 19 | 16 / 19 |
| 11 | 38 | 0 | 38 / 38 | 38 / 38 |
| 12 | 38 | 4 | 38 / 38 | 38 / 38 |
| 13 | 36 | 13 | 26 / 27 | 29 / 29 |
| 14 | 18 | 4 | 6 / 14 | 4 / 13 |
| 15 | 38 | 5 | 38 / 38 | 38 / 38 |

### All window lengths

Entries give both endpoints / signed difference correct out of 304, including all grid failures. These lengths were reported descriptively. The primary choices were seven and eleven.

| Slots | D16 hold | D16 project | D16 flat | D8 hold | D8 project | D8 flat |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 172 / 230 | 188 / 230 | 173 / 230 | 128 / 219 | 146 / 219 | 140 / 219 |
| 2 | 134 / 230 | 211 / 230 | 211 / 230 | 122 / 219 | 148 / 219 | 140 / 219 |
| 3 | 133 / 230 | 211 / 230 | 209 / 230 | 124 / 219 | 157 / 217 | 145 / 219 |
| 4 | 166 / 222 | 223 / 238 | 219 / 238 | 116 / 218 | 179 / 228 | 170 / 225 |
| 5 | 209 / 230 | 224 / 238 | 228 / 239 | 108 / 214 | 184 / 228 | 157 / 222 |
| 6 | 200 / 223 | 238 / 242 | 229 / 235 | 143 / 218 | 226 / 246 | 213 / 239 |
| 7 | 222 / 238 | 248 / 248 | 248 / 248 | 161 / 226 | 231 / 248 | 199 / 233 |
| 8 | 227 / 239 | 248 / 248 | 248 / 248 | 184 / 230 | 236 / 249 | 236 / 249 |
| 9 | 236 / 242 | 248 / 248 | 248 / 248 | 205 / 242 | 236 / 249 | 236 / 249 |
| 10 | 248 / 248 | 248 / 248 | 248 / 248 | 194 / 235 | 236 / 249 | 236 / 249 |
| 11 | 248 / 248 | 248 / 248 | 248 / 248 | 236 / 249 | 236 / 249 | 236 / 249 |

## Checks and evidence

All 7,488 target trajectories and 16 references passed their individual checks. All grid failures above were disagreements in the final integers. Both triangulations gave the same signed changes throughout. The unsigned counts differed on at least one tick for 632 targets and three references. No ambiguous patch was flagged. Negating or reflecting the full sampled launch reversed each middle-grid winding history exactly.

On the 27-slot targets the latest net change and the latest event both occurred by 59.4 at each width. On the middle grid the corresponding maxima for both quantities were 58.05 at width 16 and 55.8 at width 8. On all targets the smallest late chord exceeded .918, the sparse phase check agreed in every run, and the relative launch power difference was below 1.15 × 10⁻¹⁵. Energy and charge accounting errors were below 1.65 × 10⁻⁹ and 8.71 × 10⁻¹¹ respectively on targets and 2.65 × 10⁻⁶ and 1.99 × 10⁻⁷ on references. These checks apply to the measured grids and finite times. The settings and masks are reused, so the scores are descriptive.

Run `python run.py 103` to regenerate the fields or `python -B experiments/103-neighborhoods/check.py --details` to verify the saved records. [pairs.csv](pairs.csv) gives masks and first discrepancies. [library.csv](library.csv) saves each reference word and its patch records, with tick, right-vertex offset and four signed triangle counts. [forecasts.csv](forecasts.csv) saves the holds, rational numerators and denominators and rounded forecasts. [trials.csv](trials.csv) gives the field readings. [changes.csv](changes.csv) packs the tick and four counts, positive and negative for each diagonal. [snapshot.csv](snapshot.csv) records phases at eight sites per slot in units of 10⁻⁸ radians.

## Pre-scoring correction

We stopped the first build before scoring the targets. The solver labels each bond by its **left** vertex. The first version of the library code treated that index as the right vertex, which misplaced the boundaries by one cell. A synthetic example with opposite signed crossings at changes of occupancy exposed the broken reflection symmetry. The corrected code adds one modulo the grid size before assigning the bond to a slot. The [plan](PLAN.md) and selection rules stayed fixed.

Run `python -B experiments/103-neighborhoods/check.py --boundary` for this test alone. It covers both widths and the boundary at the end of the array. The full checker also requires every signed event in the library to recur in every longer word that agrees on all the cells within reach of that event.
