# 103 · Can local phase slips predict a later integer?

[101](../101-contact/) predicted a small difference in a spatial mean. That reading survives reflection, whereas winding changes sign. Here the measurement counts signed slips in a wave. We ask when a **short list of local neighborhoods** can forecast the turns remaining at time 320.

The selection below uses known geometry, before any of these strong launches. In [96](../96-triples/) the latest event on the middle grid was by 52.75 for the 16-unit slots, 50.35 for the 8-unit slots. Those masks had density 1/2. Here the fraction marked is 2/9. We use that prior timing to choose how long to watch a separate reference ring. This is a numerical transfer test and involves substantial extra simulation.

## Target rings

* On 27 slots enumerate all six-mark subsets up to rotation and reflection. Use the lexicographically smallest sorted tuple of marks as each representative. Within each group sharing every ordered pair count, compare every distinct pair X,Y in lexicographic order. This gives 189 pairs. For each record the first length m for which their counts of consecutive binary words differ, including words crossing slot zero.
* Keep up to four pairs per m. First reserve one place at m = 7 for the [sparse pair of 100](../100-obstructions/). X marks 0, 1, 6, 10, 12, 19. Y marks 0, 6, 7, 12, 16, 25, a rotation of the representative. From each remaining sorted list of N candidates take r up to the remaining places with zero-based indices floor((2j+1)N/(2r)) for j = 0,…,r−1. This gives 38 pairs, with lengths from 3 through 13. This balances some of the lengths and is not a random sample.
* Add a separate negative control with m = 7 on 36 slots. X marks 0, 2, 4, 6, 9, 20, 22, 33 and Y marks 0, 2, 4, 7, 13, 16, 18, 20. Each has reflection symmetry, about 3 or 10 respectively. For an even pulse on a centered grid the corresponding fields have a symmetry reversing winding. Require each winding to be zero whenever resolved. A directional pulse challenges the symmetry.

Use the [72 wave](../72-slips/PLAN.md) and [95 corrected chord test](../95-chords/). Start at u = 1, uₜ = i s. Use slot width D = 16 as primary and D = 8 as a stress test. In each slot multiply its bit by the [89 pulse](../89-homometry/PLAN.md#inputs-and-controls), either the symmetric quintic or the asymmetric seventh degree with rise fraction 1/4. Use samples (j+1/2)h so reflection of an even pulse agrees exactly with reversing its entries. For the pulse v, averaging on a single sampled slot, take

    p = 2/9
    μ = p mean(v),    σ² = p mean(v²) − μ²
    s = A (bit × v − μ)/σ.

Use for **each** pulse and width the combinations (γ,A) = (.06,1), (.06,1.6), (.06,2.2), (.16,1.6). The two patterns in each comparison match in energy, mean, sorted speed samples and every Fourier power. Test the relative power discrepancy against 10⁻¹¹ of peak power.

## Learn once on a different ring

Before running the 27- or 36-slot targets, use one [binary de Bruijn sequence](https://debruijnsequence.org/db/greedy) of order 11 per setting. Start with ten zeros, append the largest bit giving a new 11-bit word until no further step is possible, then remove the seed. Check all 2,048 cyclic words appear once. The library includes every possible target neighborhood and many others. Use the **target** μ and σ even though half the library slots are marked. Its mean speed and energy therefore differ from the targets.

Take h = 1/16 and time step d = .8h. Put B = D/h cells in a slot. After b ≥ 1 steps each vertex j depends on initial speeds from j−b+1 through j+b−1. This follows by induction from the local stencil and the fact that the first step uses only its own speed. Thus a space–time patch with left vertex j depends on speeds from j−b+1 through j+b. Count its signed events with the two triangulations of 72. Assign an interior bond to its slot and split the bond on each boundary equally between the two slots.

Through step 5B, all such patches assigned to a slot depend on its 11-bit neighborhood alone, including its endpoints. For example the leftmost shared bond has j = −1 relative to the first vertex of the slot, and needs no speed left of −5B. Let g be the cumulative signed slips assigned to a slot at

    T₁₁ = 5Bd = 4D.

Summing g over the target's neighborhoods recovers its winding at T₁₁ exactly for this discretization, since the initial winding is zero. This holds tick by tick using the appropriate truncated history. Test the entire protected interval for each middle-grid target. Any disagreement challenges the implementation, independent of later forecast errors.

For other lengths k let Tₖ = (k−1)Bd/2. Through Tₖ a patch depends on at most k slots, since it needs at most 2b consecutive samples. Counting starts at each relative position in a slot then proves the whole winding is determined by the k-word histogram. Equal counts through length m−1 force equal windings through Tₘ₋₁. Check this bound at the corresponding step on **each** target grid. With a smaller d/h the protected physical time is shorter.

## Predict beyond the short window

The first forecast simply holds the library sum through Tₖ fixed until time 320. For the second, use the long library response g but allow the forecast access only to **counts of k-slot words**. Fill missing bits independently with mark probability p. For each contiguous interval I in an 11-bit window let f(I) be the mean of g over these completions, keeping the bits in I. For k = 1,…,11 use

    Gₖ = sum of f(I) over all intervals of length k
       − sum of f(J) over intersections of successive such intervals.

For k = 1 the intersections are empty. The subtractions avoid repeated use of interior contributions. For example, any term depending only on slots 3 through 5 is reproduced at k ≥ 3. More generally write g as a linear combination of products of centered bits (bit−p), including the constant. This is a basis by multiplying the two independent one-bit functions 1 and bit−p. Averaging kills every product using an unknown bit. A retained product with span ≤ k appears once more in the first sum than the second. Any product of longer span appears in neither. The expansion is exact at k = 11. This projection uses independent completions, whereas target masks have a fixed count. Repeat using p = 1/2 for completion only.

Sum Gₖ over the target. Each position of a retained interval sweeps all starts once, so the total needs only the k-word histogram and its marginals. Predict the nearest integer for each total and separately for the unrounded X minus Y difference. Use exact rational arithmetic, rounding any half away from zero. For the score on a difference use the rounded difference, which can differ from the difference of individually rounded answers. Compare with the hold forecast and the null prediction of zero. At k = 11 the first two methods are identical. Any success then amounts to **persistence of an already selected winding**. The smaller k comparison tests whether a response learned on other neighborhoods can anticipate a change after Tₖ.

For the sparse 27-slot pair the first unequal histogram has exactly eight nonzero entries. Only bits at offsets 0, 4, 6 vary. The signed multiplicity of a word with j of these three present is (−1)^(3−j). For the 36-slot control replace offset 4 by a joint switch turning on both 2 and 4. At k = 7 check that the eight signed contributions alone reproduce the unrounded predicted difference. This tests the specific information that escaped the six-step description. It does not force a nonzero slip.

## Decisions fixed before the launches

Use the 38 pairs and eight settings per width as 304 comparisons. Report the 36-slot control separately. The primary judgements are for D = 16. Repeat at D = 8 without changing the rule.

1. At k = 11 require both signed integers at time 320 correct on at least 80% of all comparisons and the signed difference correct in at least 75% of stable unequal cases. Require at least 12 such cases for the latter claim. Report outcomes by strength, pulse and damping, and the last net change and last event separately.
2. At k = 7 require the p = 2/9 projection to improve on holding the observed T₇ difference by at least five percentage points over all 304 cases. Among **stable** cases whose final difference differs from the middle-grid T₇ difference, require at least 50% exactly correct and at least 12 such cases. Report losses when holding was correct, and both directions of error. Repeat the comparison for individual integers, including cases where both waves change but their difference holds. Report how often the k = 7 rule helps when m = 7 and how many stable differences occur when m > 7. The latter must be missed. Report k = 1,…,11 descriptively without selecting the best as a new primary test.
3. For each target use (h,d) = (1/8,.1), (1/16,.05), (1/32,.025) and (1/16,.025) through 320. On the middle grid also reflect the complete velocity array and separately negate it. Check the full winding histories under both sign reversals. These controls have exact array symmetry and need no extra normalization. This gives 7,488 trajectories plus 16 library rings.
4. A stable pair requires all 12 trajectories resolved, sign-corrected endpoint agreement for each mask, no events after 120 and minimum late chord ≥ .7. Count failures as misses in the all-comparison scores. Require every step's winding to equal both accumulated signed counts, no ambiguous event at 10⁻⁸, absolute energy accounting and charge excess errors below 10⁻⁶ on the target rings and below 10⁻⁴ on the larger library. Check terminal winding by angle sum and store a separate sparse reading as in 96. Disclose unresolved evidence, all library failures and any disagreement of the two diagonals. Claims stop at the measured time.
