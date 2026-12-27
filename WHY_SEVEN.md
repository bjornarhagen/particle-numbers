# Why did seven steps matter?

**Seven is the shortest window that reveals an extra group of three marks.** It explains when the memory experiment first sees a difference. The same window can miss the final answer when those marks launch waves.

## The difference you can see by hand

Draw two rings of 27 slots numbered 0 through 26. Put marks here.

| Ring | Marked slots |
|---|---|
| X | 0, 1, 6, 10, 12, 19 |
| Y | 0, 6, 7, 12, 16, 25 |

Read six slots clockwise. Write 1 for a mark and 0 for a blank. Repeat at every start. You get **the same strings in the same quantities** on both rings.

Why? Three marks never fit in six slots. The rings have equal counts of pairs at every separation, fixing how often each two-mark string occurs. Counting singles then fixes the one-mark strings, leaving the empty strings.

Now read seven slots. Keep the strings with both ends marked.

| Start | X | Y |
|---|---|---|
| 0 | `1100001` | `1000001` |
| 6 | `1000101` | `1100001` |

Cancel the common string. X has an extra triple at 6, 10 and 12. Its ends are **six gaps apart**. Counting both endpoints gives seven.

Our [memory rule](experiments/102-windows/) carries a fraction r of each reading to the next slot, adds the new bit and measures the average cube. Cubing counts the extra triple in six orders. Its delays are 0, 2 and 6 steps, giving 6r⁸ before normalization. Double the spacing and the first difference moves to thirteen. Let information [arrive from both directions](experiments/104-detectors/) and three updates can reach seven slots.

There is a second seven with a different cause. With six marks on 27 slots, [eighteen successive cubic readings](experiments/134-six/) at retention 1/7 identify any arrangement up to rotation. Base seven keeps counts from zero to six in separate digits. But when we [rounded each normalized reading](experiments/135-margins/), separating all 10,966 arrangements took 22 decimal places at 1/7 and only six at 0.9.

The [largest guaranteed gap before rounding](experiments/137-optimum/) occurs at a retention of about 0.897579. Even the two hardest pairs differ by about 0.000002607 in at least one reading. Using 0.9 keeps 99.66% of that guaranteed gap. But at the exact value where r⁴ + r⁵ = 1, one pair gives the same cubic reading forever. Here one weight equals the sum of the weights four and five steps later.

Try a [one-bit version](experiments/109-waits/). Light the marks at tick one. Each tick keep every lit slot and light its clockwise neighbor. Four gap lengths match. The others are 7 and 8 on X, 6 and 9 on Y. At tick seven the light crossing Y's six-slot gap reaches an already lit mark. Y now has one fewer slot lit than X.

## Which marks gave the wave its extra turn?

Use each mark to give a ring of arrows a smooth push. **Winding** counts complete turns of the arrows as you go around the ring, with opposite signs for opposite directions. A change requires the field to pass through zero.

In the [exact grid calculation](experiments/119-launch/), the strength is 2.2, the damping .06, the spatial step 1/16 and the time step 1/40. At time 32 X and Y both had zero turns. Later X had zero and Y had one. An [earlier seven-slot forecast](experiments/103-neighborhoods/) got that difference right. We [removed marks in every combination](experiments/111-subsets/) and kept the original pushes at the remaining marks.

| Three marks on their own | Slots needed | Turns at time 32 | Permanent turns on this grid |
|---|---:|---:|---:|
| 6, 10, 12 on X | 7 | −1 | −1 |
| 0, 6, 7 on Y | 8 | −1 | −1 |
| 25, 0, 6 on Y, across the seam | 9 | 0 | +1 |

The table leaves out groups that contribute equally on both sides. For example, a triple at offsets 0, 1 and 6 gave each ring +1 at time 32. A different shared triple at 0, 2 and 9 gave each +1 in the late measurements. In the table the first two contributions cancel. The third supplies the final difference.

The [isolated launches](experiments/124-triples/) confirm the turns in the table. This accounting compares separate launches. It cannot track an individual turn through time.

[Two other 27-slot rings](experiments/121-decks/) had identical counts of every eight-slot word and every pair distance, yet kept +1 and −1 turns. **No calculation using just those counts** can predict both answers.

## When seven does give the permanent answer

Take three groups with marks at offsets 0, 2 and 6. Allow each to face either way. Place each in an eight-slot interval with [106 to 180 slots between interval starts](experiments/128-seven/), so their waves cannot meet before time 150. Count +1 for each forward group and −1 for each reversed group. Seven slots reveal each orientation. Six can miss a difference of six turns, even with all pair counts.

Why stop at 150? Until then each isolated calculation describes its part of the ring. By then [bounds on energy and arrow lengths](experiments/115-protect/) for the **whole ring** rule out another change of winding under the specified update. The waves can still meet and change shape. Allowing another group at offsets 0, 1 and 7 raises the minimum width to eight.

Now put **two** forward groups on a 30-slot ring. [Move the second group one slot closer](experiments/136-approach/), from slot 14 to 13. Every seven-slot count stays the same. The permanent winding drops from +2 to +1. Testing the three marks that now bridge the gap, 6, 13 and 15, predicted the loss at tick 1,593. Moving closer again to slot 12 exposed the limits of this explanation. The prediction got the final turn count right but missed 114 intermediate ticks.

## Seven readings can use more than seven slots

Bring the group starts [11 to 18 slots apart](experiments/148-mixed/) and ask only for winding at grid tick 2,100. Here a reading averages a product of mark counts from two windows ending together. The observer can choose widths up to ten slots.

On sufficiently long rings [seven exact readings suffice](experiments/233-minimum/) and [six can fail even with adaptive choices](experiments/238-adaptive/). This seven counts how many averages we need to cancel the other pattern counts. The widest window still needs **ten slots**. With bounded errors, [extra readings improve the guarantee](experiments/243-feedback/). These results apply to this group family at that tick.

## A third seven in atomic orbitals

In a [pure d orbital](ATOMIC_VIEWS.md#how-many-directions-can-settle-it), follow the phase around a chosen great circle that avoids the zeros. Will it make two turns or none? Suppose each reading gives the mean current around a great circle. [Seven fixed directions](experiments/255-seven/) are necessary and sufficient. The mean varies as a cubic function of the circle's normal. The seven directions isolate the three coefficients that decide the answer.

These three counts have different units and different explanations. One counts slots in a word. One counts averages of window products. One counts directions. We have no evidence that the three sevens share a mechanism.

One more seven was picked out **after** comparing eight spin measurements. In [study 277](experiments/277-angles/), a tilt set by the golden ratio beat two alternative tilts only at spin 7/2. The [next comparison](experiments/284-minors/) also found a win at spin 5, and a small adjustment beat the golden ratio at 7/2. The seven here is twice the spin. It gives no evidence for a shared rule.

## Does the wave remember where the push was?

On this grid [X settles](experiments/125-limits/) to arrows pointing the same way everywhere. Y settles to a uniform twist with one full turn. Move every mark one slot clockwise. The wave at every step shifts one slot with it. At a fixed point on Y the final arrow therefore points **one twenty-seventh of a turn** behind the original. On X it points exactly where it did before.

With a common launch angle and a calibrated reference, one final direction distinguishes all 27 shifts of Y and none of X. Shuffling the input readings loses that information even at full width.

## Where do the other patterns come from?

* **Reconstruction.** For n ≥ 6, [identifying any binary ring up to rotation](experiments/129-recovery/) from shuffled words with repeats takes floor(2n/3) slots in the worst case. On 27 slots that means eighteen. [One wrong word](experiments/132-errors/) is then correctable, but two can make the answer ambiguous.
* **Primes.** For known n ≥ 3, [one exact reading mixing two harmonics](experiments/97-bispectrum/) identifies every nonconstant binary ring up to rotation exactly when n is prime. It uses the entire ring. At n = 19, twelve pairs tied under the uniform 32-bit conversion.
* **Fractals.** At a moving boundary in a [binary update rule](experiments/112-fractals/), neighbors add modulo two. Plotting the results across different input rings reveals part of Pascal's triangle with only the odd entries marked.
* **The Riemann hypothesis.** Insert blank slots and try every jump length. Return periods to the old slots depend on a greatest common divisor. Counting jumps by period introduces Euler's totient function and, through its series, the reciprocal of the zeta function. A [bound on weighted waiting times](experiments/109-waits/#a-statement-entirely-in-waiting-times) over all sizes is equivalent to the Riemann hypothesis. The waiting-time calculation alone does not establish the bound.

## How to check the claims

The [wave proofs](experiments/119-launch/) bound rounding error from the first push, count changes and check that no further change is possible on that grid. To audit the original X and Y from launch, run `python -B experiments/119-launch/check.py --replay` from the project root. The [project instructions](README.md#run-on-macos-or-linux) list the other replays.

The grid is part of the model. In a [separate test](experiments/133-mesh/) we sampled one fixed physical push on two grids, keeping the time step at 1/40. Both lost a turn after time 42. Only the coarser grid regained it. The permanent answers were zero at spacing 1/8 and −1 at 1/16. The same split remained after keeping only the marks at 17, 24 and 0, equivalent by rotation to 0, 7 and 10.

Does the answer eventually stabilize as both steps shrink? On a fixed grid, how close can the three groups start before the seven-slot rule fails?
