# 120 · Local observations and permanent winding

**Eleven slots are necessary and sufficient for every separated class we tested.** Count the triples at offsets 0,7,10 and subtract the count at 0,3,10, wrapping around the ring. This one signed count gives the winding at time 150 and every later time for the exact discrete launches below. Shorter word counts can give identical readings for two rings that settle three turns in opposite directions.

These are deliberately sparse rings. Use three groups with consecutive start spacings from 209 through 464 slots, including the spacing across the seam. Each slot has width 4. The [plan](PLAN.md) specifies the pulse, its fixed background and the discrete update. Both tested grids allow the original four-mark group in either orientation. The coarser grid also allows any of its one-mark deletions and their reflections, in any combination.

## Which marks matter?

| Group | Marks | Grid spacing | Positive zeros | Negative zeros | Last zero at time | Permanent turns |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| B | 0,6,13,16 | 1/8 | 13 | 12 | 22.35 | +1 |
| T | 6,13,16 | 1/8 | 13 | 12 | 34 | +1 |
| U | 0,6,13 | 1/8 | 4 | 4 | 16.85 | 0 |
| V | 0,6,16 | 1/8 | 5 | 5 | 16.85 | 0 |
| Z | 0,13,16 | 1/8 | 12 | 12 | 29.05 | 0 |
| B | 0,6,13,16 | 1/16 | 15 | 14 | 22.475 | +1 |
| Three close B groups | starts 0,27,55 | 1/8 | 39 | 36 | 22.35 | +3 |

Only deletion of the first mark retained the turn. Even that deletion changed the history. Comparing signed changes after scoring, B and T first differed at time 32.75 on the coarse grid. T lost one turn there and regained it at 34. The count of the shortest asymmetric triple predicts the **permanent** answer without predicting every intervening change.

All seven calculations reached time 150 from the specified exact pulses. Their reference trajectories used 1,152 initial fractional bits and a decreasing precision schedule. The pointwise error bounds stayed at or below 2⁻³⁸⁶. The fixed 128-bit controls lost the requested 2⁻⁸⁰ accuracy guarantee at ticks 160, 161 or 284. Across 205,920,000 space-time cells, 2,304 required closer examination. Every candidate was resolved, giving 101 positive and 95 negative zeros.

## What a window measures

Look at a fixed number of neighboring slots. Write down their exact binary pattern. Repeat at every starting position and keep only the counts. A rule of width k receives these counts for length k. It may use them in any way.

For the test rings the marks occur in groups. The four-mark group is B = (0,6,13,16). Its mirror B′ is (0,3,10,16). A window of ten slots sees at most two marks. For a pattern with three identical copies of B, replacing them all by B′ preserves the number of pairs at **every lag**. Their individual ten-slot counts therefore agree. Three distinct spacings between groups rule out a global reflection.

An eleven-slot window can see three marks of B together for the first time. Their offsets from the start of the window are 0,7,10. For B′ the offsets are 0,3,10. Count the first triple and subtract the second. Call this signed count c_T. If the isolated block gains one turn and the energy test protects the sum, the permanent winding in the B,B′ class equals c_T. The sign has to come from the wave calculation. Geometry alone gives the first available orientation test.

### What the deletions test

Delete one of the four marks. Keep the pulse on every other mark and the same empty-slot background. This changes both the energy and the total charge. For each surviving triple j let Wⱼ be its winding after the isolated calculation. Let cⱼ count occurrences of its three taps minus occurrences of the reversed taps, without checking other bits. Define c_B similarly for four taps.

The only group that contains all four triples is B, with their orientations reversed for B′. The correction for B is whatever its winding adds beyond the four triples. Consequently the rule for the larger class, conditional on the common energy test, is

    W = W_T c_T + W_U c_U + W_V c_V + W_Z c_Z
        + (W_B − W_T − W_U − W_V − W_Z) c_B.

These counts are all linear functions of a sufficiently long word histogram. The [plan](PLAN.md#a-sharp-length-if-protection-succeeds) gives pairs that have identical shorter histograms but different results whenever the corresponding coefficient is needed. The minimum width argument therefore applies even to nonlinear processing of those counts. It assumes the specified group family and separation.

The table gives W_T = W_B = 1. Every other term in the rule vanishes. In particular, the correction for including all four marks is zero. The eleven-slot test is exact on the stated classes. We have no comparable claim for arbitrary rings.

## What makes a local calculation decisive

The [119 error bound](../119-launch/PLAN.md) starts at the exact algebraic pulse. It encloses every real and imaginary component of the exact **discrete** wave on the stated grid. In the reference calculation each update is a single rounding of a rational expression. We compute the spatially uniform exterior only once per step and update the entire expanding region that could have seen a mark. The independent replay recomputes every vertex of the full reference ring.

By time 150 an influence can travel at most 93.75 slots on this stencil. The marks begin inside a 17-slot region with 96 blank slots on each side. Both final layers therefore still have uniform ends. Joining three such blocks and inserting more blank slots gives the exact layers on the longer ring. Analogous assembly applies to the two controls in the [plan](PLAN.md#launch-groups-and-tests).

At this stage the code checks a second condition. It tests the [115 all-future bound](../115-protect/PLAN.md) using the **total** energy, the winding and the minimum chord on the entire assembled ring. The local calculation must have left so little energy that the whole ring cannot make a future crossing of zero. This part still matters after the signal from one group reaches the next. The method tests all allowed total lengths and signed sums. It does not interpret different placements of the same groups as independent trials.

Both sufficient tests passed in all **6,130** assembled decisions. The two classes using B alone each contributed 766 lengths times two possible absolute windings. The mixed class contributed 766 lengths times four absolute windings. The final two checks were separate challenges. Across all assemblies, the minimum chord lower bound exceeded .980, the direct energy upper bound stayed below .778 and the barrier exceeded .942.

* **More groups.** The six-group pattern B,T′ repeated three times and its comparison T,B′ have identical pair counts at every separation and equal word counts through thirteen. The width-fourteen counts differ. The two patterns both give zero turns because B and T carry the same turn.
* **Less space.** The selection rule from [117](../117-assemble/) found no stable miss and used the fallback, three B groups on a 1,344-slot ring with starts 0,27,55. The shorter gaps invalidate the three-block proof. The direct calculation treating the three groups as a single cluster still gives +3, matching the widely separated counterpart. In fact the net changes at every tick through time 150 are three times those of the isolated coarse B. The separation in the theorem is a sufficient hypothesis. This example shows why it cannot be read as a necessary threshold.

## Reproduction

Run `python run.py 120` to regenerate the tables. Run `python -B experiments/120-exact/check.py --replay --details` for the independent integer replay. Both checks passed for the archived results. The full replay evaluated the recurrence at every vertex and verified all seven terminal boxes and 6,130 assembly decisions. Omitting `--replay` checks the conclusions conditional on the recorded trajectories and their amplitude maxima.

[trials.csv](trials.csv) summarizes the local calculations. [controls.csv](controls.csv) records the precision attempts. [envelope.csv](envelope.csv) gives the bounds at each step. [patches.csv](patches.csv) contains the bilinear cells needing further examination. [states.csv](states.csv) records the two layers in units of 2⁻⁴⁰. [classes.csv](classes.csv) gives the assembled decisions. Its displayed coefficients are rounded. The checker recomputes the strict comparisons with rational bounds.
