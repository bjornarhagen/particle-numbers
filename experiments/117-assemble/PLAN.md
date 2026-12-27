# 117 · Can a local winding survive when the rest of the ring arrives?

[110](../110-motifs/) found a four-mark group that gained a turn. [115](../115-protect/) gives a sufficient test that no turn can be lost or gained after a checkpoint. Try to join these results before signals from the other groups can reach the local calculation.

We distinguish three statements.

1. The finite stencil of [72](../72-slips/) gives an exact identity between an isolated calculation and many larger calculations **at the same arithmetic** while the active regions remain separate.
2. Observing the value in the isolated calculation through time 320 is a numerical experiment. Save two consecutive layers rounded to multiples of 2⁻⁴⁰. Verify selected full calculations separately.
3. Starting anywhere inside the specified boxes around the assembled layers, test whether the **exact discrete update** protects winding forever. The box does not itself prove that the original exact launch entered it. We do not infer a continuum solution.

## Fixed launch and new predictions

Take a slot of width 4, with cells centered at half-grid offsets. At fractional position x within a slot use

    t = 2 min(x,1−x),     v = t³(10−15t+6t²).
    p = 3/40,     μ = p mean(v),     σ² = p mean(v²) − μ².

Start with constant field 1 and imaginary speed A (b v−μ)/σ in a slot with bit b. Means use one slot on that mesh. Use (h,d) = (1/8,.05), (1/16,.025), (1/32,.0125) for spatial and temporal steps. Use four settings in this order.

| Setting | A | Damping γ |
| ---: | ---: | ---: |
| 0 | 1.20 | .060 |
| 1 | 1.22 | .060 |
| 2 | 1.20 | .064 |
| 3 | 1.22 | .064 |

The first three settings use the parameters from the 110 witness. There the four-mark group was tested on one reference grid through time 120. The simultaneous change in setting 3 is new. Here the rings are much longer and sparser. We keep exactly the pulse and background of 110. The parameter p is a reference density. It is **not** the density of these launches. This gives nonzero total charge. Speed histograms, energy, charge and power spectra must still match within each pair.

Make a 433-slot block, with a copy of B = (0,6,13,16) starting at 208. Its reflection has C = (0,3,10,16) at 208. The pulse and lattice centering make the complete launch of C the spatial reversal of B. Run B once per setting and grid through 320. Predict a terminal winding of +1 on every block. Also record, on a five-unit grid, the first time the block half-step energy is below .27. That statistic is for a possible shorter calculation later.

## A family of comparisons

Take every triple 0 ≤ a < b < c ≤ 31. Form three blocks in order with a, b and c extra blank slots after the respective blocks. X uses only B and Y only C. Length in slots is n = 1299+a+b+c. Equivalently use three group starts separated cyclically by 433+a, 433+b and 433+c. The first mark is at slot 208. These 4,960 comparisons share the same template and are highly dependent.

The ordered difference counts of the marks are the circular convolution of the ordered differences of starts with those of the four-mark group. Reflection preserves the latter counts, so X and Y have equal counts at every lag. The same holds for the sampled pulse arrays, since the same pulse is applied at each mark and the same constant is subtracted. The three long gaps locate the groups uniquely. A translation cannot reverse the order of the internal gaps 6,7,3. A reflection reverses the order of the three distinct long gaps. It cannot match it by rotation. Thus the two entire rings are distinct even up to translation and reflection.

Each ten-slot word can contain at most two marks. The equal one- and two-site counts therefore give equal ten-word counts by subtraction. At eleven slots there are triples of shape (0,7,10) on X and (0,3,10) on Y. The oriented eleven-word counts can distinguish X from Y even though every pair statistic agrees. Check these features for the entire family.

## Exact spatial decomposition

One time step uses at most one neighboring grid cell on each side. The initial previous layer is a pointwise function of the pulse. The set of cells that could differ from a uniform blank launch therefore grows by at most one cell on each side per time step. At time 320 this is 200 slots on each side. The initial 17-slot interval has 208 blank slots on each side. Thus at least eight slots at either end remain exactly uniform on both final layers. This works in exact arithmetic, and in deterministic numerical arithmetic when each local operation is the same at all sites. The two neighbor differences in the implemented stencil are added symmetrically.

The complete numerical layers at time 320 are obtained by joining three copies of the reference layers and inserting uniform slots. Reverse each block for Y. The common endpoint values make the winding three times that of B on X and its negative on Y. The minimum chord stays the same. For the two rounded layers the half-step energy is exactly

    H = 3 H_block + (a+b+c) H_slot,

where the last term uses one additional slot of uniform background. At each join a uniform edge is replaced by another identical edge. Apply the [115 box error](../115-protect/PLAN.md#tests) using the block's maxima and the **full length**. The upper estimates cover all inserted slots, joins and independent errors on every copy. Use exact integer coordinates to count winding, find the least chord and compute energy. Apply both rational 115 tests with their stated margins. Cache decisions by the total number of extra slots, since the distribution of these slots does not enter the tests.

Require all 4,960 comparisons at each setting and resolution to have a resolved block, a valid rounding box and a certificate for +3 and −3, respectively. Count a failure on any required grid as a miss for a joint prediction. Compare the two sufficient bounds. Check the result with independent code using explicit concatenations at the smallest, representative and largest lengths.

## Direct challenges

1. **Recovery.** Use the representative (a,b,c) = (0,14,31), n = 1344. Launch both full patterns on all grids at setting 0 and on the first two grids at the other settings. Require exact array agreement with the assembled displacement and previous layer at 320, before rounding. Require the signed histories to agree on every tick. Repeat through time 960 at setting 0 on all grids and at the other settings on the middle grid. This is beyond the first possible stencil interaction and beyond the unit-speed meeting times across these empty gaps. Require agreement through 320, unchanged winding and no subsequent events. The numerical continuation is a separate check on a theorem stated for exact arithmetic.
2. **Compress two gaps.** At setting 0 keep n and the speed histogram fixed. Change the three start spacings to g, g+1 and 1343−2g. Use both X and Y and both coarser grids through 320 at every value below. Add the finest grid at g = 17,23,27,31.

       g = 17,…,32, 34,36,40,48,56,64,80,96,120,160,216,300,416,417,432,433.

   With the same isolated launch the predicted winding on a full pattern remains ±3 times the signed history of B through time min(320,.8(g−17)) in the sense of the sum of the three copies. Here .8 = (d/h)·4/2. Require this identity at every protected tick, including the boundary g = 417 at time 320. Record the first mismatch and its sign when the isolated prediction fails. Require the same individual seven-word counts as the large-gap inputs for g ≥ 23, and the same eleven-word counts for g ≥ 27. Test whether even one grid-stable failure survives these restrictions. Report the last sampled failure and the smallest sampled g above which every observed endpoint is stable and correct. These bounds need not be sharp. Report changes of winding, equalities and opposite-sign failures separately.
3. **Remove the charge.** At setting 0 on the representative pattern use μ = (12/1344) mean(v), keeping the gain A/σ fixed at its original value. Test both sides on all three grids to 320. This centers the speed at the true density while holding the pulse above background fixed. It changes the launch energy. Report whether the original forecast survives.

For every trajectory require agreement with both patch diagonals at every tick, no ambiguity at 10⁻⁸, final angle agreement, and absolute energy accounting and charge errors below 10⁻⁶. Check paired input powers within 10⁻¹¹ of peak. Stable comparisons require all scheduled meshes to pass and agree on both terminal windings, no event after 120 and minimum late chord at least .7. Report every missing or unresolved case. Store signed and unsigned event data and separate the prediction of the entire history from simply holding the observed winding at first possible contact.
