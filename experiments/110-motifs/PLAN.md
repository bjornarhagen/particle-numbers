# 110 · Does a third pulse or a neighboring group choose the turns?

This test was designed before inspecting the outcomes of [103](../103-neighborhoods/). It changes the spacing of groups of pulses while keeping the overall density, energy and pulse shape fixed. A single group gives an exact **even** prediction for the difference in winding during the first interval. We want to know whether the same rule survives longer, whether the groups interact, and whether the interaction survives a change of launch strength or damping.

## Build two pairs

Number 160 slots from zero. Place a group of three possible taps at each of

    40j, 40j + a       for j = 0,1,2,3.

Use a = 20 for uniform gaps and a = 13 for alternating gaps of 13 and 27. In each group the taps are at offsets 0, q, 6 for q = 2,3,4. Use a three-bit label in that order, so 4 means 100. For pattern X place the following labels around the ring.

| j | 0 | 1 | 2 | 3 |
| --- | ---: | ---: | ---: | ---: |
| At 40j | 4 | 2 | 1 | 7 |
| At 40j + a | 7 | 1 | 4 | 2 |

Pattern Y replaces each label b by 7−b. Unused slots stay empty. Each column of possible tap positions modulo 40 has exactly two occupied sites among four. For any pair of such columns and any cyclic offset between their indices j, complementing both bits changes the number of occupied pairs by Σ(1−x−y) = 0. Summing over columns proves that **every pair count matches within each X,Y pair**. The two spacings themselves need not have the same pair counts.

No seven-slot word can intersect two groups. Each odd label appears twice in X, each even label twice in Y. Any one or two taps have matching counts, but all three together give the first discrepancy. Check for each q and spacing that the seven-word difference X−Y consists of just eight entries, +2 on the odd labels and −2 on the even labels, with zeros at all other taps. Check that no two of the twelve target masks agree up to reflection and translation.

## Launch conditions

Use the [72 wave](../72-slips/PLAN.md) with [95 chords](../95-chords/). Use exactly the two centered pulses of [103](../103-neighborhoods/PLAN.md), including the half-cell offset, and use the same formula for the mean and gain with p = 12/160 = 3/40. Every target has zero mean launch speed up to rounding. The reference rings use this same normalization even though they have fewer marks. Their charge and energy can differ.

Use slot width D = 4 or 8, the even or septic pulse, damping γ = .06 and strength A = .8, 1.2, 1.6 or 2. This gives 16 anchors. Each has two new settings. Add .02 to A at fixed γ, or add .004 to γ at fixed A. The **only reference used to forecast** either new setting is the original anchor.

## Two transfer rules

For each anchor use independent 112-slot reference rings on the middle grid h = 1/16, d = .05 through time 120. Launch each single group and each directed pair of adjacent groups with their specified separation. Keep one copy per translation, including the empty mask. Verify there are 63 reference masks. Use the signed winding histories Fᵢ(t) of the single groups and Hᵢ(t) of adjacent groups i, i+1. Forecast each target with

    one group      U(t) = Σ Fᵢ(t)
    two groups     V(t) = Σ Hᵢ(t) − Σ Fᵢ(t).

Sum over all eight starts around the target. For both rules use the value at 120 as the prediction at 320. Write all forecasts before any target runs. For each anchor the forecasts are applied unchanged to all three settings and all target grids. Only after all targets, run the reference masks at both changed settings to diagnose any errors.

The one-group forecast for X−Y is twice the alternating sum over the eight possible labels. For the even pulse, every isolated one- or two-mark group is reflection symmetric up to translation. Its winding must be zero. Thus **only the three-mark group can contribute**, the q = 2 and q = 4 isolated predictions must have opposite signs or both vanish, and q = 3 gives zero. Check these claims tick by tick.

### What times does locality guarantee?

At step b a signed space-time patch depends on at most 2b consecutive speed samples. If B = D/h, two marked sites in slots g apart need at least (g−1)B+2 samples to be seen together. Thus through step (g−1)B/2 they cannot both affect that patch. All bounds below are inclusive, on the middle grid.

* The first difference between X and Y needs at least seven slots. The winding difference must be zero through time 2D. Check this on each mesh at its own step ratio.
* The nearest taps from distinct groups are in slots g = a−6 apart. Through T₁ = .4D(a−7), every patch sees at most one group. Its signed change is therefore counted exactly in U. At a = 13 this protects 2.4D. At a = 20 it protects 5.2D.
* Taps two groups apart have g ≥ 34. Through T₂ = 13.2D a patch sees at most two adjacent groups. A change seeing just one group appears twice in the first sum of V and once in the subtraction. A change seeing two groups appears just once in the adjacent sum. Patches with no relevant marks give zero on the spatially constant background. Thus V is exact on this interval. There is no interaction with periodic copies on a reference ring through 120 because even its widest pair spans only 33 slot intervals, leaving at least 79 to the next copy.

These are properties of the discrete update at identical settings and resolution. Verify them at every protected tick for each middle-grid target against its own reference. Record the first discrepancy, its direction and the final error. A failure inside a protected interval challenges the implementation.

## Decisions

Measure Δ = winding(X) − winding(Y) at 320. The primary observable is the **effect of spacing**

    C = Δ at a = 13 − Δ at a = 20.

Any rule using only the seven-word difference, including U, predicts C = 0. The adjacent rule V can predict a nonzero effect without observing a target. Score exact signed integers.

1. Primary transfer. On the 96 changed-setting comparisons (32 settings × 3 tap locations) require V to improve on zero by five percentage points overall for C. Require at least 12 stable nonzero C and at least half of those predicted exactly. Report the two changes separately. Count unstable comparisons as misses for every all-comparison score. Reused anchors, meshes and masks make these counts dependent.
2. Separate the physical explanations. Score both U and V on the 48 anchor comparisons, including whether at least 12 stable nonzero C occur with 70% or more predicted exactly. Score the changed-setting reference replays diagnostically. Compare anchor transfer to simply using the measured final integer on the original anchor targets. Separately compare with holding the actual middle-grid windings at T₁ and T₂. Use each spacing's own T₁. Report corrections when the later value changed, damage where it held, and errors of both signs. Agreement after a protected time may be persistence of an already determined count.
3. Report both endpoint integers and Δ at each spacing. Count odd gaps, changes of sign, the q = 3 control and the q = 2 versus q = 4 reversal for the even pulse. For disagreements distinguish first timing from final signed error. Compare widths and pulses. Isolate loss due to a parameter change, loss from truncating to two groups, and mesh disagreement without assuming they add independently.
4. Launch the 12 targets at each of the 48 settings through 320 on (h,d) = (1/8,.1), (1/16,.05), (1/32,.025) and (1/16,.025). Require matched sorted launch velocities and power discrepancy below 10⁻¹¹ of peak within each X,Y pair. On all 2,304 targets and all 3,024 references check winding at every step against signed crossings on both diagonals, ambiguity at 10⁻⁸, final angle sum, and half-step and charge accounting within 10⁻⁶ absolute. Charge accounting measures the discrepancy between the maximum absolute charge and its initial magnitude. An unresolved contributing reference counts as a forecast miss. Require a stable target pair to have all eight runs resolved, grid agreement on each signed endpoint, no events after 120, and minimum late chord ≥ .7. A stable C requires both pairs stable.
5. For each target save a sparse terminal reading. Try 1, 2, 4 and 8 samples per slot in order. Choose the first with the intervening half-plane margin above 10⁻⁴, using the criterion of [96](../96-triples/). Otherwise retain eight and flag an uncertified reading. Check the reconstructed phase turns independently. This is a terminal measurement only.
