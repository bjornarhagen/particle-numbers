# 130 · Break the two surviving winding relations

[122](../122-visibility/) found two relations that held at every tick on every one of 65 numerical histories. They were the only two restrictions left by a thirteen-slot sum, in addition to the known reflection sign. Do they survive if we reduce the damping and give distant marks more time to interact? If they fail, which groups of marks carry the first error?

This plan follows the analysis of the 111 endpoints, a review of the geometry below and selection of the twelve control pairs by their bits alone. It precedes the new wave runs. We will reuse the [111](../111-subsets/PLAN.md) launch and solver with the same grid checks.

## Two exact tests on the original 59 masks

Use the six-mark inputs of [111](../111-subsets/masks.csv). Write Wᵢ for the signed winding on mask i after a given tick, starting from zero. Always include the reflected inputs as dependent examples. A reflected winding must negate the original. Define

    U = W729 − W744 − W743 − W737
    V = W734 + W724 + W714 + W689 − W732 − W726 − W712 − W690.

If W is a cyclic sum of **any** function on at most fifteen consecutive bits, and the predictions obey the sign rule on the reflection-closed sample, then U=V=0. This is an algebraic identity on the selected masks. In contrast, asking whether the **measured** windings obey these equations at later times is an empirical test.

Here is a short certificate of both necessity and sufficiency. Replace any local function by half the difference from its reversal. This leaves its signed predictions unchanged on the sample. Let Hₖ(X) count all cyclic k-bit words and R denote reflection. For the rows H₁₅(X)−H₁₅(RX), test that both contrasts are identically zero. Shorter counts follow by summing extensions. Of 59 measured rows there are two reflected pairs and one symmetric row, leaving 56 independent signed assignments. U and V use disjoint masks, neither is forced by reflection, and they are independent even after those identifications. Check that the signed rows at width 13 have rank at least 54 and those at width 16 have rank at least 56 by integer elimination modulo 101. A nonzero minor there remains nonzero over the rationals. The matching upper bounds make the ranks exact.

Consequently any sign-compatible list with U=V=0 can be fitted at width 13. A violation requires exactly 16, even with arbitrary real weights. This statement is about **sums** on the fixed family. The result allows a different fit at every tick and makes no claim for a nonlinear function of the count vector. The weights need not transfer.

## Which marks can change the result?

Hold the launch normalization fixed at 2/9 when deleting marks. For a set S define its contribution K(S) by the alternating sum of windings over all subsets of S, as in [111](../111-subsets/PLAN.md#exact-bookkeeping). For each contrast and each j=3,…,6 let

    Dⱼ = contrast of Σ W(S) over all j-element subsets of each full input
    Rⱼ = contrast of Σ K(S) over those same subsets.

At every tick D₆ is U or V. Reflection forces W and K to vanish on sets of size at most two. Each term K(T) of order ℓ occurs in exactly C(6−ℓ,j−ℓ) of the W(S) making up Dⱼ. Thus

    R₃ = D₃
    R₄ = D₄ − 3D₃
    R₅ = D₅ − 2D₄ + 3D₃
    R₆ = D₆ − D₅ + D₄ − D₃.

For a test that uses no full-mask readings, combine the measurements on proper subsets into the forecast D₅−D₄+D₃. Its error, actual minus forecast, is exactly R₆. No assumption about summing time increments or apparent stability enters these identities.

Compare shapes up to cyclic translation and combine mirrored shapes with opposite signs. A spanning length counts both ends and may wrap. Count occurrences with multiplicity. The same signed occurrence weights apply to the sums of W and of K. The preliminary geometry gave the following first possible spans.

| Contrast | Three marks | Four marks | Five marks | Six marks |
|---|---:|---:|---:|---:|
| U | None | 16 | 16 | 18 |
| V | 16 | 18 | 18 | 18 |

All triple terms cancel in U at **every** distance. Hence any nonzero U rules out an explanation by arbitrary sums of contributions involving at most three marks, even across the entire ring. On V, the triple contribution is exactly

    R₃ = 2 W({0,7,15}) − W({0,7,16}).

Only 65 distinct smaller shapes have nonzero coefficients in either contrast. They comprise two triples, 26 four-mark shapes and 37 five-mark shapes. They suffice to measure all four orders in aggregate, without identifying each individual K. A zero aggregate can conceal internal cancellations.

With B=8/h sites per slot, any term of span s≥2 must vanish through tick (s−2)B/2. This follows from the [111 stencil argument](../111-subsets/PLAN.md#exact-bookkeeping). Test these lower bounds on every Rⱼ. In particular through tick 8B, V must equal its two-triple reading, U must have no sixth-order part, and the proper-subset forecast must work on both. An earlier discrepancy is a failed check. Once the bound expires we have no such guarantee.

## Fresh histories

On 27 slots of width 8 use the centered even pulse of 111, strength 2.2 and damping .05, .04, .03 and .02. The earlier thirteen settings had minimum damping .054. Use (h,d) of (1/8,.1), (1/16,.05), (1/32,.025) and (1/16,.025). Run to time 320. At each setting and grid simulate the 65 smaller shapes and all 59 complete masks. Reuse translated and reflected orientations of the smaller shapes with the indicated sign. This gives 1,984 trajectories.

1. **Try to break the fit.** At damping .03 predict a nonzero U or V on every grid at some tick. Separately test whether any nonzero U or V remains at 320 and whether the endpoint violation is stable across grids. Report each damping and both relations. Call a contrast stable only if every full input with nonzero coefficient is individually resolved on all four grids, agrees in winding at 320, has no event after 120 and has minimum late chord at least .7. An unstable violation still bears on that one grid.
2. **Predict which order matters.** For every contrast and grid that breaks, predict the first violating tick and signed value from D₅−D₄+D₃ alone. Count a mismatch in either as a miss. For histories that never break, test whether the forecast ever becomes nonzero. Predict at least half the breaks will be forecast correctly, requiring at least four breaks for the test. As a stronger challenge try D₃ alone on V. Report R₃,…,R₆ at each first violation and at 320, plus the first nonzero tick in each order even if the sum vanishes.
3. **Challenge a shortcut.** At 320 compare the proper-subset forecast at 120 and at 320 with the observed contrast. Test whether the two differ. The forecasts are known formulas in advance. Scoring them uses the full inputs only as targets.

## Twelve unseen pairs at the earlier high damping

At strength 2.2 and damping .066, [122](../122-visibility/README.md#a-retrospective-deletion-check) found a nine-slot rule fitting every earlier endpoint after adding two terms. For a list of offsets s write P(s) for the number of starts where all specified slots are marked, leaving others unconstrained. Write D(s) for P(s) minus its reflected count. In this section D is a tap count, distinct from Dⱼ above.

    Old = −D(0,1,3) + 2D(0,2,5) + 2D(0,2,6) − D(0,1,3,7) + D(0,2,8)
    Added = D(0,2,7) + D(0,1,6,8).

Reindex the positive four-mark count to start at its second mark. The addition counts occurrences of 0,2,7 with 8 vacant minus occurrences of 0,5,7 with −1 vacant. In this precise formula an adjacent mark switches off a triple.

For each row below take X={0,2,7,i,j,z} and Y={0,2,7,i,j,8}. In each pair all five old terms vanish separately. X has one 0,2,7 occurrence, at start zero, and none of its reflection. Y has the same one, with the neighboring slot 8 marked. The addition is +1 on X and zero on Y. All 24 shapes are distinct and outside the 111 data even after reflection and rotation.

| Pair | i | j | z |
|---:|---:|---:|---:|
| 0 | 1 | 21 | 19 |
| 1 | 6 | 15 | 23 |
| 2 | 6 | 17 | 23 |
| 3 | 6 | 18 | 23 |
| 4 | 6 | 19 | 23 |
| 5 | 6 | 20 | 23 |
| 6 | 11 | 21 | 19 |
| 7 | 12 | 21 | 19 |
| 8 | 13 | 21 | 23 |
| 9 | 14 | 16 | 1 |
| 10 | 19 | 25 | 17 |
| 11 | 20 | 21 | 19 |

An initial search moving slot 8 only to 9 produced too few controls. We allowed any vacant z, scanned (i,j) in increasing lexicographic order and took the first z with the stated signed features and no previously used shape. From fifteen candidates we kept indices floor((2r+1)15/24) for r=0,…,11. There was no wave selection.

Use the same four grids, a further 96 launches. Predict (+1,0) on all twelve pairs, against the old (0,0). Count every failure, including unstable results. Also report signed differences alone. This targets the extra terms. It does not isolate the physical influence of slot 8, because one mark moves and the other bits can have additional effects.

## Evidence and limitations

Use the [95 chord test](../95-chords/) and the original [111 solver](../111-subsets/subsets.py). Require no ambiguous patch at 10⁻⁸, agreement of signed counts on both triangulations and of the final angle with the signed winding, and energy and charge errors below 10⁻⁶. Test the mirror and symmetric full-mask controls at every tick. Save issues in the individual records and distinguish any unresolved results. Report grid dependence. A finite-grid history is neither an exact enclosure nor a continuum result.

Keep the masks and their roles in `masks.csv`, the surviving coefficients in `terms.csv`, all trajectory summaries and events in `trials.csv` and `changes.csv`, and the nonzero changes of Dⱼ and Rⱼ in `responses.csv` with explicit start and end rows. Rebuild the signed occurrence weights, rank bounds and trajectories of the two contrasts independently from these records. No new simulation is required by the checker.
