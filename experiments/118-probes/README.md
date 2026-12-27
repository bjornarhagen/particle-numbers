# 118 · Why the wave can forget its longest interactions

**At two settings, seven slots were enough for the total winding for different reasons.** In one case the individual events already used at most seven. In the other, eight slots mattered at separate locations and the changes canceled at the same tick. On narrower slots we also found a nine-slot effect that lasted just **0.10 units of time**.

These are properties of the finite tables computed in [103](../103-neighborhoods/). We replayed them on 1,013 new pairs of patterns. Each pair has 24 marks on each of two 108-slot rings, with identical counts at every pair separation. No new waves were simulated. The guaranteed interval for the original tables ends at time 64 for slots of width 16 and at 32 for width 8. The [later winding](../111-subsets/) can still change.

## Three ways a long interaction can disappear

Each recorded patch has an integer signed count of passages through zero. Sum over all patches for the winding. Alternatively, count passages without signs to measure how much activity took place. The latter count can depend on which diagonal divides a patch into triangles.

The table gives the **longest interaction span** in consecutive slots. For example a product of bits at offsets 0, 5 and 6 uses three bits, with a span of seven. All four settings below use strength 2.2 and damping .06.

| Setting | Pulse | Slot width | Stencil at an active signed patch | Actual signed patch | Ring change in one tick | Final signed sum | Final unsigned sum |
|---|---|---:|---:|---:|---:|---:|---:|
| 2 | Even | 16 | 9 | 7 | 7 | 7 | 7 |
| 6 | Directional | 16 | 10 | 8 | 7 | 7 | 8 |
| 10 | Even | 8 | 11 | 9 | 9 | 8 | 9 |
| 14 | Directional | 8 | 11 | 9 | 9 | 9 | 9 |

The stencil column uses the latest and widest intervals that could influence actual nonzero signed patches. The underlying library allows eleven slots. We measured which subsets actually affect the reading by switching the inputs on and off in the recorded table.

After scoring, we inspected the time and location of a few exact examples. Each is X minus Y, summed over all starts with the indicated offset inside a slot. A location here is the right vertex of a bond, numbered from zero. One tick is .05.

* **Short at the source.** At setting 2 no patch needed an interaction longer than seven. [Probe 26](pairs.csv) ties through six-slot word counts. Its only net change in the difference was −1 at tick 1,122. The two sums finished at −1 and 0. Thus six slots are insufficient.
* **Canceled in space.** At setting 6 probe 88 ties through seven. At tick 1,124 it gave −1 at offset 20 and +1 at offset 22. Those were the only nonzero differences by tick and offset. The ring sums stayed equal. The unsigned differences were −4 and −2 on the two diagonals. Probe 28, which ties only through six, finished at −7 and −6.
* **Canceled in time.** At setting 10 probe 174 ties through eight. The difference changed by +1 at tick 628, offset 66 and by −1 at tick 630, offset 64. It vanished again at time 31.50. Both unsigned sums retained a difference of −2. An eight-slot effect did survive in the signed reading on probe 57.
* **Survived.** At setting 14 probe 152 also ties through eight. Its difference changed by +1 at tick 638, just .10 before the cutoff. The final readings were −2 and −3. A ninth slot is necessary here.

To reproduce these details, take the difference of eleven-word counts on the chosen [pair](pairs.csv). For each word multiply its [103 events](../103-neighborhoods/library.csv) by that difference. Group by tick and offset before adding the two signed triangle counts, or their absolute values for the unsigned test.

## How we made a seven-slot effect impossible to fake with six

Suppose a local measurement sees eleven binary inputs and sums its values over all starts. A product of bits counts starts where some chosen slots are marked, with no restrictions on the others. Every local function is a linear combination of such products, since a required zero at input x contributes the factor 1−x. Translated products give the same total. Merge them. Counts involving at most two bits cancel on pair-matched inputs.

To isolate the interaction at 0, 5 and 6, the [construction](PLAN.md#make-exactly-one-group-of-interior-positions-matter) places six fixed marks and a background that repeats twice. The sole close pair of fixed marks sits at 0 and 6. Shift the background by eighteen slots. Every fixed mark taken alone sees the same collection of surroundings across the ring. When the two appear together, only the mark at 5 changes. This is probe 26. Its difference reads **exactly the coefficient of that one triple**, even if the measurement has other terms spanning eleven slots.

For several interior marks we obtain the sum of the coefficients for all their nonempty subsets, with both endpoints required. Subtract the known smaller terms to recover each coefficient. In this way 1,013 paired readings recover every merged interaction involving three or more bits. For arbitrary real-valued local sums we also proved this many **scalar differences** are necessary in the worst case. Each new query supplies only one linear equation. If the signed ring response reverses under reflection, only 465 are needed. All eight even-pulse signed tables passed this reduced test.

The longest surviving interaction span is sharp on this family. Whenever a coefficient of maximal span is nonzero, at least one probe gives different sums while preserving both shorter word histograms and pair counts. Even an arbitrary function of those shorter histograms must fail on that probe. This is an existence result. The same coefficient can be invisible on a specific smaller pair.

## Attempts to break the conclusion

* An eleven-way AND saw a difference on only one of 1,013 pairs. Omitting that last probe would have hidden it completely. It must vanish on the sparse six-mark example of 103. Conversely, parity used every available interaction coefficient.
* A product at offsets 0, 4, 9 minus the same product at 1, 5, 10 gave local span ten and ring span zero. Adding up translated copies cancels exactly. Counting a boundary bond entirely on one side or splitting it equally also made no difference to any merged coefficient.
* A pure endpoint pair has span eleven and cannot distinguish any of the matched pairs. The same loss occurred at setting 7 where the signed ring response depended only on terms of order at most two.
* The other diagonal gave identical signed contributions on every wave patch. The unsigned coefficients can change. The difference on probe 88 above shows why the distinction matters.

All 61,793 comparisons passed on 16 signed tables, 32 unsigned tables and 13 synthetic controls. The independent checker reconstructs the patch spans with first-bit differences and fixed-zero prefixes. It tests each lag and shorter histogram and the full translated contrast. The exact recovery concerns these tables. Access to a local table containing all possible words is much richer than one scalar difference per run.

Reproduce with `python run.py 118` or audit with `python -B experiments/118-probes/check.py --details`. The [plan](PLAN.md) gives the proof and control definitions. In [pairs.csv](pairs.csv), w counts gaps, so the first different word has width w+1. [responses.csv](responses.csv) contains the sums and compares the recovered and direct coefficients. [spans.csv](spans.csv) includes results for every setting. The columns `position` and `tick` sum over time at one position and over positions at one tick, respectively. `slot` sums over both. `merged` combines translated products around the ring and `matched` also excludes terms of order below three. `mirror_error` measures the failure to negate on reversing the interior. `sparse` is the original 27-slot comparison.
