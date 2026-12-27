# 150 · Can patching short rings prove the permanent turn count of a chain?

Keep [139's](../139-contact/) exact sampled wave, fixed reference density 2/9 and forward groups marked at slots 0,2,6 relative to each start. On any periodic sequence of spacings g between starts, allow **13 and 14 only**. Let k count the spacings and m count the 14s. The length is L = 8(13k+m) in spatial units.

## Predictions

1. Through **6,000 ticks**, for every k and every order, the winding equals kU(t)−(k−m)[t≥1593], with U the isolated history in [124](../124-triples/). More strongly, on each sector the individual signed event list, with ticks and grid locations, is identical to that on the one-group ring of size g in 139. Test both claims separately.
2. For every k from 1 through **8**, all orders have **permanent winding m** by applying [115's protection test](../115-protect/) to an upper bound on the worst terminal energy among those orders. Look for the first failure and report all guarantees for k through 32. A failed protection test rejects our forecast of a certificate. Alone it leaves the winding undecided.
3. Two rings with spacing sequences 13,13,14,14 and 13,14,13,14 have different terminal half-step energies. Predict disjoint energy intervals computed by patching. This challenges an explanation in which the energy is also a sum of terms depending only on the individual spacing. Predict no difference in the winding history.

## Four reference rings

Keep the one-group rings g13 and g14 from 139. Launch two additional rings with spacings **13,13,14** and **13,14,14**. Predict final winding 1 and 2 respectively. Use [119](../119-launch/) with the same 128-bit control and first successful precision of 1,536, 2,048 or 2,560 fractional bits. Require all cells resolved and safe bits at least 80. Test 115 and [125](../125-limits/) on the two new launches.

Each reference sector starts at a group and consists of all bonds whose left endpoint j relative to that start satisfies

    448 ≤ j < 448 + 128g.

Classify this sector by (a,g,b), the preceding, current and following spacings. Taken together the four rings contain every triple once. Reference sectors may wrap across the storage boundary. Compare each signed event list to the shifted one-group list, including cancelling pairs, and the cumulative sector sum to the prediction using U. Shift the predicted events by one further slot as a negative control.

### Why a triple can suffice

On periodic extensions align the groups starting at −a, 0, g and g+b. The nearest possibly different marked slot on the left is −20 or farther, so its rightmost site is at most −2433. On the right the nearest possible difference starts at site 128(g+26) or later. Every site from 448 **through** 448+128g has distance at least 2880 to any difference.

Use [139's weighted comparison](../139-contact/PLAN.md#why-a-local-transfer-proof-might-work). With squared modulus ceiling 16, through tick 6,000 the field error at either endpoint on either layer is below

    2 · 2^(−2880) · (1289/711)^3000 < 2^(−300).

If each reference squared modulus cap is at most 15, induction as in 139 closes the bound for the unseen ring at every site. The same cell classification argument transfers all signs and zero exclusions to the corresponding sector for any number or order of spacings. If this step fails we lose the new guarantee. Even if the one-group forecasts fail, test the transfer from the matched triples.

### Energy and distance on an open sector

Read each reference pair of terminal layers rounded to the nearest multiple of e = 2⁻⁴⁰. The Euclidean rounding error is at most e/√2. Including the launch error and transfer error still leaves the distance below e at every site. Check that every rounded current chord has modulus greater than 1/2+e everywhere, giving a uniform true lower bound of 1/2. If this fails, report the smaller verified bound.

For each bond use the left site j for the kinetic and potential terms and both endpoints for the gradient term. Write u and v for current and preceding layers and Δ for the forward spatial difference without division by h. Sum

    h |uⱼ−vⱼ|²/(2d²) + Δuⱼ · Δvⱼ/(2h)
        + h (1−|uⱼ|²)(1−|vⱼ|²)/4

over these bonds only, with h=1/16 and d=1/40. Do not close an individual sector on itself. The last gradient uses the shared endpoint *in the same reference*. The unseen field at this site need only lie within e of the corresponding value on each side. The sum of the true sector energies gives precisely the half-step energy H required by 115.

Take A, D, X to bound respectively the rounded modulus on both layers, the rounded interlayer distance and the rounded neighbor distance on both layers. Use the least upper multiples of e for each sector. Put δ = e(2A+e). As in 115 the magnitude of the energy error is at most

    8g [ 2e(D+e)/d² + 2e(X+e)/h² + (2(1+A²)δ + δ²)/4 ].

The two differences can each change by at most 2e, the squared modulus by at most δ. This also gives a lower energy endpoint for the order comparison.

### Testing every order

Assign each edge (a,g) → (g,b) its sector energy upper bound and count one long spacing exactly when g = 14. For each starting pair use dynamic programming to maximize the total over walks of length k with count m. Require closure at the starting pair. This covers exactly the cyclic spacing lists, including k=1 and k=2 by periodic extension. Retain a maximizing word for each k,m. Independently verify the maxima by counting runs of the two spacings. If a word contains both letters there are equally many runs of each, and its triple counts depend only on those run counts, the total number of each letter and the numbers of singleton runs of each letter.

For each k,m use the worst upper endpoint as H in the sufficient energy test of 115, with the common lower radius and the predicted winding if verified. A certificate for this upper bound applies to each actual trajectory, since the proof needs only an upper bound on its energy. Test both the direct and midpoint routes. Save the five launch tables plus sector comparisons and bounds. Verify the rational inequalities independently. Full verification uses integer replays of the new launches and the source runs in 124 and 139. The arbitrary-length conclusion stops at tick 6,000. Any proved permanent result extends by exact periodic repetition.
