# 154 · Can signs vary all around a ring, forever?

Use [148's](../148-mixed/) fixed reference launch with marks at offsets 0,2,6 for + and 0,4,6 for −. Let **every spacing** between starts be g=13 or let every spacing be g=14. Keep these two studies separate. Allow an arbitrary cyclic list of orientations. Write k for the number of groups, m for the number facing forward and U(t) for the [124](../124-triples/) history of 0,2,6.

## Predictions before launch

1. For **every** number and order of signs predict, at each tick through 6,000,

       W(t) = (2m−k) · H(g,t),
       H(13,t) = U(t)−[t≥1593],   H(14,t) = U(t).

   The earlier proof through 2,100 in 148 tests the same formula on a wider family. Test the stronger event prediction that each sector retains the signed tick-and-bond list from its corresponding 148 reference using only the two facing groups. The proof below allows four groups.
2. Predict permanence of the terminal value **for every order through k=6** by [115](../115-protect/). Test all k,m through k=32 using an upper bound for the worst terminal energy in each class as in [150](../150-chains/). A failed bound rejects the forecast of a certificate. It cannot establish a later winding change.
3. Compare the energy at time 150 of **++−−** and **+−+−**. At g=14 predict lower energy in the alternating case. At g=13 predict disjoint intervals, leaving the sign of the difference open. These arrangements have the same predicted winding at every tick.

Use four new rings, all four groups long.

| Spacing | Signs in order | Predicted permanent winding |
| --- | --- | ---: |
| 13 | +++− | 0 |
| 13 | ++−− | 0 |
| 14 | +++− | +2 |
| 14 | ++−− | 0 |

Follow [119](../119-launch/) beginning with the 128-bit control and then the first success at 1,536, 2,048 or 2,560 fractional bits. Check every cell. Apply 115 and [125](../125-limits/) on each new ring.

## Covering every local arrangement

The four signs needed around a sector are those at starts −g, 0, g, 2g on the periodic extension. Take references from these cycles and the result of reflecting each cycle.

* One + from [139](../139-contact/).
* Two alternating signs from 148.
* Four signs in each new ring.

A sector consists of the bonds with relative left site from 447 through 447+128g, **including both ends**. Give each end bond weight 1/2, the others weight 1. Reflection takes bond j to 128(g+7)−2−j and site i to 128(g+7)−1−i. It reverses the sign of each zero, reverses the sequence of four signs and flips all four. Check that every four-sign word is represented, including its reversed and flipped image. Where there are duplicate sources compare their full lists, terminal energies and distance bounds. For the two-group prediction take the ++ sector from 139, its reflection for −−, and the alternating ring of 148 for +− and −+. Shift the predictions by 128 sites, wrapping within the spacing, as a negative control on the list including only the left of the two boundary bonds.

The previous possible source outside these four groups ends no later than site 128(−2g+6)+127. The next one starts no earlier than 128·3g. All sector sites, from 447 through 448+128g inclusive, have distance at least 2,880 from any difference. Require reference amplitude caps at most 15 in squared modulus. Then the [same comparison as 150](../150-chains/PLAN.md#why-a-triple-can-suffice) gives field error below 2⁻³⁰⁰ through 6,000 for any number or order of groups. This transfers every signed cell including both ends. Failed amplitude, distance, resolution or transfer checks withdraw the corresponding claim.

Test the net change on each sector with its boundary weights at **every tick** against the mean of the two central signs times H(g,t). Each sign contributes half to either neighboring sector, giving the first formula if the test passes. A signed location mismatch can reject the stronger forecast even when this sum agrees.

## Open-sector energy with reflection symmetry

Use the [150 energy and error bound](../150-chains/PLAN.md#energy-and-distance-on-an-open-sector), with one adjustment. Assign to this sector the full kinetic and potential at sites from 448 through 447+128g. Assign full gradient pairing to bonds interior to the sector and **half the gradient pairing** to each boundary bond. This accounts for each site and bond exactly once when assembled. It also makes reflected sectors have identical energy, because reflection permutes the included sites and preserves the weights of all bonds. Take the rounded maxima of A, D, X over the entire sector including both boundary endpoints. Each of the three terms has total weight 128g so the same error allowance applies. Require a common current chord lower bound of 1/2, using the smaller proved bound if necessary.

Maximize the sum of upper energy endpoints over cycles of length k containing m positive signs. The graph states are ordered sign triples. An edge abcd takes abc to bcd, charges that sector's upper energy and counts one forward group exactly when b is positive. Require a closed walk. Independently verify all maxima by a second method, including direct enumeration at least through k=6. Verify that reversing and flipping a word preserves the energy bound and negates the winding.

Apply both 115 protection routes at L=8gk with the target winding when verified. This tests a sufficient bound for every order at fixed g,k,m. Save the five trajectory tables, sectors and bounds. Use an independent checker and full reconstruction of the new trajectories. Verification from launch also requires the earlier replays of 124, 139 and 148.
