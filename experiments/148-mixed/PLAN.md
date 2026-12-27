# 148 · Can we reverse individual groups?

[139](../139-contact/) covered any number of identically oriented groups. Allow each individual group to face either way. Keep the same sampled pulse and exact recurrence as 139. Place a forward group at slots 0,2,6 relative to its start, and a reversed group at **0,4,6**. This convention keeps both endpoints fixed. Allow each forward spacing between starts, including the closing spacing, to be any integer from 11 to 18.

The prediction at tick 2,100 is

    W = Σᵢ (σᵢ+σᵢ₊₁)/2 · [gᵢ ≠ 12 and gᵢ ≠ 13],

where σᵢ is +1 for a forward group and −1 for a reversed group, gᵢ leads to the next group, and brackets give one for a true statement. Predict more generally, at every tick from zero through 2,100,

    W(t) = Σᵢ (σᵢ+σᵢ₊₁)/2 · H(gᵢ,t),

using the forward sector histories H of 139. No claim about later ticks on arbitrary rings follows from this formula.

## What's different when the groups face each other?

Cut each group halfway across the slot at offset 3. In grid indices relative to its start, this is the midpoint of **bond 447**, with endpoints 447 and 448. Count the signed zeros on each bond from here to the next cut. Give both boundary bonds weight one half and interior bonds weight one. When sectors are combined every zero contributes exactly once.

1. For ++ take the 139 reference for this gap. Its old sector counted the left boundary zero times and the right one once. To keep H unchanged it suffices that the two boundary bonds have identical signed histories. Test this through 2,100. The fields near these two bonds begin with the same central group, and the closest possible differences are at least 960 grid steps from their endpoints. The [139 bound](../139-contact/PLAN.md#why-a-local-transfer-proof-might-work) therefore also predicts the equality.
2. For −− reflect a ++ sector, exchanging the boundaries and reversing every sign. The half weights give −H.
3. For opposite orientations use a reference ring of size 2g. Put a forward group at 0 and reversed group at g. It has both ordered sectors. Reflection of the infinite periodic extension about the midpoint of either sector preserves the initial data and therefore the entire trajectory. For the first sector, a vertex j goes to 128(g+7)−1−j, a bond j to 128(g+7)−2−j. A hit away from the axis pairs with one of opposite sign. A hit on the axis could not be an isolated transverse zero inside that bond, since the endpoints have identical histories. Check explicitly that all cells are resolved. With equal boundary weights the signed contribution of either sector must vanish every tick.

Compare each sector, individually, with the corresponding sector on an arbitrary new ring of the stated family. The earlier group can end no later than slot −5. The next one can start no earlier than g+11. Relative to the first group the nearest possible differing sites are thus at −513 and 128(g+11). The endpoints from 447 through 448+128g are at least **960** sites from these two. Through tick 2,100 the same transfer and amplitude induction as in 139 applies if all the reference caps are below 15 in squared modulus. Use the bound 2·2⁻⁹⁶⁰·(1289/711)^1050 < 2⁻⁵⁶. This permits changes inside a cell while still transferring all signs and exclusions. A failed hypothesis withdraws the guarantee. A wrong prediction within a proved interval rejects the calculation.

## A sharper lower bound on memory

For these mixed orientations predict **ten** slots are necessary and sufficient, even with arbitrary processing of the counts of consecutive words. In 139 such processing needed eight.

For necessity choose five groups on 69 slots with spacing sequence 13,14,14,14,14. The starts are 0,13,27,41,55. Use two orientation strings in this order.

| Case | Orientations | Predicted winding through tick 1,592 | Tick 1,593 onwards |
| --- | --- | --- | --- |
| A | +++−− | U | U−1 |
| B | −−+++ | U | U+1 |

Here U is the isolated 0,2,6 history from [124](../124-triples/), equal to one from tick 1,413 onwards. Both rings have three forward and two reversed groups. At width nine the only type of cross-group subset that fits is the pair of nearest endpoints, at distance seven or eight. The nearest possible third mark is two steps farther, making a span of at least ten slots. Every marked subset within the window has the same translated count on both rings. By inclusion and exclusion so does each complete word. Verify the first difference at ten. The forecast concerns **every tick through 6,000 and the permanent answer** on these two rings. The differing absolute values should also rule out accidental reflections.

For sufficiency write cⱼ for the signed count of triples 0,2,j minus 0,j−2,j at every start. Predict

    c₆ = Σᵢ σᵢ,
    cⱼ = −Σᵢ (σᵢ+σᵢ₊₁)/2 · [gᵢ = j+4]     for j = 7,8,9.

Test the second identity on each of the 32 ordered two-group configurations by counting starts at marks of the first group. No tap at distance at most nine can reach the second following group. All H(g,t) for g≥14 equal U(t) through the horizon, so the answer at each tick becomes

    W(t) = c₆ U(t) + Σ_{j=7,8,9} cⱼ (U(t)−H(j+4,t)).

These are fixed sums of scores assigned to ten-slot words, one scoring rule per tick. At tick 2,100 this reduces to c₆+c₈+c₉. This result, if successful, would cover the whole specified family. It cannot establish sufficiency for other shapes or shorter spacings.

## What to test

Launch all eight alternating two-group references and the two five-group tests using [119's reference and error proof](../119-launch/) with the fixed 2/9 density of 139. Use the 128-bit precision control and then the first successful precision of 1,536, 2,048 and 2,560 fractional bits. Require all event cells resolved. Test [115 protection](../115-protect/) and [125 convergence](../125-limits/) at time 150. For each alternating reference predict winding zero at all ticks and all signed-event matches under reflection.

Assemble the **exact predicted list** of signed occupied cells on each of the two longer rings using the reference sectors, without double-counting shared boundaries. Require identical tick, site and sign with no extras through tick 2,100. Test the same prediction through 6,000 separately, and shift targets by 128 sites as a negative control. Score mismatches and extras separately. The claim that boundary signed histories agree is needed within the proof interval. Any agreement beyond it is a separate observation.

Save the five launch tables, boundary and transfer comparisons, and changes. Verify every placement, count identity, reflection and geometry test independently. Full checking requires the new integer replays and earlier trajectory replays in 124, 136 and 139.
