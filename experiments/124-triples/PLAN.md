# 124 · Can we predict an unseen triple's first change?

[111](../111-subsets/) measured what groups of marks contributed to the winding. Some three-mark launches carried turns that canceled on a whole ring. Here we use two six-mark comparisons to predict an **unmeasured** three-mark launch. The signed event times give this explanation many opportunities to fail.

## Launch and previous evidence

Use the exact [119](../119-launch/PLAN.md) update, launch and arithmetic on the time mesh, including the same constant background, strength 11/5 and damping 3/50. Keep the reference density **2/9** when deleting three of the six marks. This gives launches with nonzero total angular velocity. It preserves the pulse on every remaining mark. The total input energy and charge change.

For example 038 denotes the set {0,3,8} on 27 slots. Let W₀₃₈(t) be its signed winding after t ticks, each of duration 1/40. Use the following seven launches.

| Triple | Gaps in clockwise order | Previous winding at 320 |
|---|---|---:|
| 026 | 2,4,21 | +1 |
| 017 | 1,6,20 | +1 |
| 028 | 2,6,19 | +1 |
| 037 | 3,4,20 | 0 |
| 038 | 3,5,19 | unmeasured |
| 014 | 1,3,23 | unmeasured |
| 015 | 1,4,22 | unmeasured |

The first four outcomes are from [111 trials](../111-subsets/trials.csv), setting 0, mesh time. The last three have no counterpart there even after reflection. We checked this and the mask formulas below before the new launches. The earlier six-mark event data come from [103](../103-neighborhoods/changes.csv), rows 4894, 4895, 4931, 4930 and 5002, 5003, 5026, 5027. The first four are A through D of 119 and the last four are A through D of [121](../121-decks/). All these comparisons reuse selected cases. No population inference is intended.

## Why five triples suffice for a particular question

For any launch set M and any tick let W(M) be winding, assigning zero by convention to an undefined winding for this bookkeeping step. This convention preserves reflection symmetry. A prediction about an actual winding requires a verified, nonzero polygon. Define each group's contribution K by inclusion-exclusion.

    K(S) = Σ_{T⊆S} (−1)^(|S|−|T|) W(T),
    W(M) = Σ_{S⊆M} K(S).

For width k retain only S fitting into k consecutive slots, including the end slots and allowing wrap. Call that sum Wₖ(M). Translation preserves K and reflection negates it because the pulse is even. All sets of size zero, one or two are their own reflections up to translation. Thus K vanishes on them and K(S) = W(S) on a triple.

For each pair compare X minus Y at the **same** tick. Count the subsets of each shape in the two masks, subtract and combine reflected shapes with opposite signs. Through width nine every coefficient of order four or higher cancels. Only the following terms remain. The first column gives the whole width-seven prediction. Each later column is an addition.

| Comparison | Through seven | Add at eight | Add at nine |
|---|---:|---:|---:|
| 119 A−B | −W₀₂₆ | +W₀₁₇ | −W₀₂₈ |
| 119 C−D | −W₀₂₆ | +W₀₃₇ | +W₀₂₈ |
| 121 A−B | 0 | 0 | W₀₂₈−W₀₃₈ |
| 121 C−D | 0 | 0 | W₀₂₈−W₀₃₈ |

These identities describe Wₖ. Whether they reproduce the actual winding differences is a separate test. For example, W₀₂₆ enters with a negative sign in the first comparison because the triple at 6,10,12 on X is the reflection of 026. The nine-slot term on Y is 25,0,6 across the seam.

## Predictions and ways to break them

1. Compare each width in the table with the signed winding differences inferred from the certified cells in 119 and 121 at every tick from 0 through 6,000. Require exact agreement on the first nonzero tick and both endpoint differences for the two 119 comparisons at width nine. Record all intervening failures as well. Earlier numerical data put the first failures of the nine-slot sums at ticks 1,451 and 1,605. The corresponding seven-slot sums first failed at ticks 1,204 and 1,157. Compare independently at times 32, 120 and 150.
2. **Infer 038 from larger launches.** Both 121 differences were equal through tick 1,590, then diverged at tick 1,591 in the earlier wave data. If subsets through nine slots explain that whole common history, subtracting either old difference from the measured W₀₂₈ must give W₀₃₈. With the earlier data this predicts exactly these signed changes through tick 1,590.

   | Tick | 1,384 | 1,390 | 1,454 | 1,506 | 1,542 |
   |---|---:|---:|---:|---:|---:|
   | Change | −1 | +1 | −1 | +1 | −1 |

   Require all five at precisely these ticks and no other nonzero increments through the cutoff. Count a single missed increment as a failure. Also report how long the prediction lasts. Two opposite zeros on the same tick give a zero increment. After the two comparisons disagree, a single prediction cannot fit both.
3. **Test the final labels separately.** At setting zero on the time mesh, 111 gave zero final turns for every tested triple with all three gaps at least three. There were 33 distinct unordered gap lists of this kind. Up to translation and reflection the only missing asymmetric one was 3,5,19. Predict W₀₃₈ = 0 by time 150 with a guarantee thereafter. Test the four previously measured labels too. Together they predict endpoint differences −1 and 0 on 119, +1 and +1 on 121. The second 121 comparison previously ended with a difference of +2, so this explanation predicts its own failure there.
4. **Fill two other gaps.** All unordered lists of three positive gaps summing to 27 represent rotation and reflection classes. There are 61. For a canonical orientation place the two shortest gaps first in increasing order. A repeated gap makes a shape reflection-symmetric, forcing zero whenever winding is defined. Of the asymmetric classes only the three listed as unmeasured above were absent from 111. The adjacent pair controls 013 and 016 previously gave −2 and 0. Test the tentative local interpolation −2 ≤ W₀₁₄ ≤ W₀₁₅ ≤ 0. This is a deliberately limited guess. The later 017 already gave +1.

## Exact checks and files

Use the identical reference rounding, pointwise error ceiling, precision fallback, bilinear cell test and terminal certificates of [119](../119-launch/PLAN.md). The ordinary audit verifies the saved error propagation conditional on the input maxima. Require independent `--replay` with the checker using a fresh integer pulse encoder at fixed density. Use the signed changes from exact cell certificates for all trajectory comparisons. A transient failure to resolve a cell precludes a history claim. A permanent winding needs an enclosed terminal state and at least one of the [115 tests](../115-protect/). These are exact discrete claims at the specified launch and mesh.

Save the same five trajectory files as 119. In `catalog.csv` group the old results by sorted gaps and mark which classes are tested here. Keep old numerical labels and symmetry consequences separate from the new certified results. In `contrasts.csv` record the subset predictions and every change of a measured triple winding. The independent checker compares these predictions with the six-mark records after the separate studies finish. Verify the geometry by explicit subset counts and by counting translated products at every start. A correct total does not identify a particular traveling zero.
