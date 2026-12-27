# 122 · Can a short fit on 27 slots explain the winding?

A short formula can have enough freedom to fit **any** list of answers. We want to measure exactly when this happens. We will also check which interactions of [118](../118-probes/) disappear on reducing the test rings to 27 slots with just six marks.

This is a retrospective test. We use only existing [111](../111-subsets/) data, with no new wave launches. All fitted weights may use the very answers they are fitted to. A fit at one setting or one time makes no prediction at another.

Before this plan a pilot grouped the 59 complete masks of 111 and their reflections by the first differing word counts. The longest match between different masks was through ten slots. At setting 2 masks 724 and 726 gave +1 and −1 consistently across the five grids. These two have different pair counts. The inverse problem and the rank and time tests below precede the full calculations.

## Definitions

Orient each ring and identify rotations. Write Hₖ(M) for the vector of counts of every k-bit word on M, with wraparound. It determines all the shorter counts by summing extensions to the right. Use width zero for a constant reading. The lag counts P(M) are the numbers of ordered pairs of marks at every directed distance modulo 27, including distance zero.

We compare three ways to assign an answer.

1. **Lookup** allows an arbitrary real function of Hₖ. This works exactly when all masks giving the same row have the same answer.
2. **Lookup with pair counts** allows an arbitrary real function of Hₖ and P together. This tests whether long-range pair information helps beyond the words.
3. **Sum** allows a single set of real weights on the k-bit words. Sum over the ring once. Every setting, grid and tick can use different weights. We require exact equality before any rounding.

For the wave test use the even pulse and centered mesh from 111. Reflecting an input reverses the sign of its winding. Include the reflections as dependent examples, removing duplicate rotations. A symmetric input must give zero and both measured orientations of the same shape must agree after sign correction. The sign condition allows us to subtract the reflected prediction and divide by two. Thus we may use only differences between the count of a word and its reversal. The unrestricted linear problem on this reflection-closed sample admits exactly the same signed answer vectors as requiring this odd symmetry.

### A small family of columns

For a binary string s that begins and ends with 1, let Pₛ(M) count starts with marks wherever s has 1. The positions of zeros are unconstrained. The corresponding local function is a product of bits. Every word indicator expands into a sum of these products and the constant by replacing each required zero with one minus that bit. When summing over starts, leading and trailing untested slots disappear by translation. The constant and every product with fewer than three factors cancel under reversal. Products with more than six factors always vanish here.

The signed columns are therefore

    Pₛ(M) − P_reverse(s)(M),  |s| ≤ k,   3 ≤ number of ones ≤ 6.

Use one s per distinct reversal pair. Alternatively use exact counts of the substrings s including the internal zeros. The two column spans coincide by expansion in both directions, since Pₛ is also a sum over all exact fillings of those zeros. Subsets yielding fewer than three ones disappear in either odd projection.

## First separate the geometry from the dynamics

1. Generate every six-mark pattern on 27 slots up to rotation. Use all orientations, including mirrors. Count unordered pairs tied in Hₖ at k = 0,…,23. Within the ties give the counts matching all lags too, and separate distinct reflected copies. Report the shortest width that identifies every orientation, with and without P, and give explicit longest ties. At 23 unique identification must hold. The six circular gaps sum to 27, so at least one gap has length five or more. The other arc covers all six marks in at most 23 consecutive slots. A word seeing all six determines the entire pattern. The same observation gives an indicator product for each individual orbit, possibly divided by its rotational multiplicity.
2. For each k = 3,…,11 measure the rank over the rationals of **all differences** Pₛ(X)−Pₛ(Y) for P(X)=P(Y), using the product columns of lengths through k. Do this separately for the parts even and odd under reversal. The rows are closed under reflection, so the two ranks add. On the odd part every M minus its own reflection is already an allowed difference, and these rows span the whole odd comparison space. On the even part comparing with a reflection gives nothing. Compare one representative of each rotation-and-reflection class against a fixed representative within each lag group. These differences span the even part.
3. Compare these ranks with the available [118 coefficients](../118-probes/PLAN.md#sharpness-and-cost), before and after excluding terms of order above six. If a rank loss remains, exhibit a nonzero weighted sum of terms of order at most six that is invisible on every matched pair on 27 slots. Then use 118's 108-slot construction to make it visible, preserving both the density and the pair equalities. Use the highest span with a nonzero coefficient, then an interior with the fewest marked positions among those nonzero terms. No smaller subset of those positions contributes at that span. This is a control on claims of recovering a detector, separate from the winding data.

## How many slots does the wave sample require?

Use the 59 complete masks of 111 at all thirteen settings and five numerical resolutions. Check all 65 endpoint vectors separately. For each setting also keep just the masks whose five trajectories were individually resolved, had no event after 120, had a late minimum chord at least .7, and agreed on the two-sided signed integer at 320. This produces thirteen additional stable selections. Do not pool different numerical resolutions as if they were independent repetitions.

For each of these 78 vectors find the minimum width for all three assignments above. For a given mask selection let d be the number of distinct non-reflection-symmetric shapes up to both rotation and reflection. There are exactly d free signed labels. At the first fitting sum width record its rank r. Exactly d−r independent constraints remain. Also record the first width at which the rank is d. At and above this width **any** sign-compatible assignment fits. In particular, a successful fit there provides no evidence for a special local law.

Use two exact certificates of the minimum for a sum.

* **Upper bound.** Give rational weights on the signed columns that fit the recorded endpoint vector on every mask and its reflection. They can be evaluated on Hₖ by summing all completions of each product. This tests representation only.
* **Lower bound.** At one slot less give an integer linear combination of the mask rows that gives zero on every available signed column and a nonzero value on the answers. No exact linear sum can fit these answers. The absolute value of the mismatch divided by the sum of the absolute row weights is also a lower bound on worst-case absolute error, by the triangle inequality. This single bound need not be the largest possible. No claim about rounded predictions follows unless the bound is strong enough for the chosen rounding convention.

For the arbitrary lookup tests give two masks with the same shorter information and different answers when a shorter width exists. An answer vector of all zeros needs no samples.

### An entire signed history

On each of the 65 individual settings and grids reconstruct the signed changes at every tick from the first patch diagonal of 111. A fit with freely time-dependent weights at width k exists for every winding vector if and only if it exists for every increment vector. This follows by subtraction and summation, since the initial winding vanishes. Find the minimum width over the entire history. Compare it with the endpoint width and the width giving arbitrary assignments. Verify the upper bound on every increment. For a lower bound give an integer dependence at one slot less and the first tick at which any dependence at that width fails. Include the sign and size of the exhibited discrepancy.

Check causality at this first tick. On a mesh with 8/h cells per slot, k ≥ 1 slots suffice for each signed winding through tick (k−1)(8/h)/2 by [103's stencil argument](../103-neighborhoods/PLAN.md#learn-once-on-a-different-ring). Any obstruction at that width must occur strictly later. The timing checks are properties of the recorded discrete launches. Unlike [119](../119-launch/) we have no rigorous enclosure of an entire trajectory.

## Additional retrospective check on the late errors in 111

The [three misses of the proper-subset rule](../111-subsets/README.md#why-did-order-five-work-so-often) involve masks 693, 695, 696 at setting 11. A separate inspection of 111 after scoring found the following pattern. Recheck the signed sixth-order contribution by inclusion-exclusion at every recorded tick for all 59 masks on the four principal meshes at each of thirteen settings. For the three exceptional masks look at the last event tick of the isolated symmetric triple (0,3,15), separately on each mesh.

For each of the 64 ways to keep or delete the six marks write bⱼ for the bit at slot j. Write x,y for the two side marks, at (7,13), (9,11) or (17,21) on these masks respectively. Set σ to −1,−1,+1 in the same order. Verify on both diagonals that at the chosen tick

    signed change = σ b₀ b₃ b₁₅ (1−b₁) (x+y−xy)
    total events  =   b₀ b₃ b₁₅ (1−b₁) (2−x−y+xy).

Record the nonzero sixth-order changes with tick and sign, including earlier transients. Compare the last correction with the last activity of the full input. This looks for an explanation in the deletion experiment. A signed increment alone does not identify the location or individual trajectory of a zero.

## Evidence

Use `universe.csv` for the full collision counts and examples. In `rank.csv` record both symmetry sectors, available terms, exact ranks and the controls on invisible detectors. Use `fits.csv` for the empirical thresholds and ranks and `witnesses.csv` for the constructive upper and lower certificates. The checker will generate the full geometric set independently and verify ranks with the alternative exact-word columns. It will read `masks.csv`, `trials.csv` and `changes.csv` from 111 and recompute the lookup, sum and history tests with independent linear algebra. Keep the distinction between finite-table fitting and extrapolation explicit.
