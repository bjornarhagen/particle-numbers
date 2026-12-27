# 132 · Can one bad reading hide the ring?

**On 27 slots one whole reading can be wrong and the original ring is still unique up to rotation. Two mistakes can make two different rings look equally plausible.** Read eighteen consecutive bits at every starting point, including the windows across the seam. Keep all 27 words with their multiplicities, then shuffle them. One mistake replaces any one of these words by any other eighteen-bit word.

This is the same width that guarantees [identification with perfect readings](../129-recovery/). The result concerns uniqueness. It assumes that the number of readings is correct and says nothing about the speed of finding the right answer.

## A concrete ambiguity

Mark positions 0, 8, 17 around the ring and compare with the reflection 0, 10, 19. The two rings have the same pair counts at every lag. They agree on every seventeen-bit count. At width eighteen they still have **23 of 27** readings in common, counting multiplicities. Keep those 23, then take two of the remaining four from each ring. This collection is only two substitutions away from either source.

Why exactly four? An eighteen-bit word can finally contain all three marks. In the word with both ends occupied the middle mark shifts from offset 8 to 9. But just exchanging that word would spoil the counts of shorter words. To preserve the shorter counts, each fixed interior must balance the differences between its four possible pairs of endpoint bits. Moving the middle mark affects two interiors, each costing two substitutions. [The endpoint calculation](PLAN.md#two-upper-bounds-and-a-sharp-result-with-pair-counts) makes that precise.

## Worst case over all rings

For length n ≥ 6 let K = floor(2n/3). Let dₖ count how many readings of width k remain on **one** side after canceling common words between two rings. The minimum d_K over distinct rotation classes is

    D = min(4, 2K−n).

A reflected three-mark pair reaches four at every size. Comparing a single run of floor(n/2) ones against one extra adjacent one reaches 2K−n. If the observer also has exact pair counts at every lag, only comparisons with matching pair counts qualify and the minimum is always four. A substitution can close the distance by at most one, so correcting t mistakes for every possible input is equivalent to 2t < D.

| Length | Minimum distance | Whole readings always correctable |
| --- | ---: | ---: |
| 7 | 1 | 0 |
| 6, 8, 10 | 2 | 0 |
| 9, 11, 13 | 3 | 1 |
| 12 and every length from 14 onwards | 4 | 1 |

The [plan](PLAN.md) compares how discrepancies grow as a window widens. A small positive discrepancy that fails to grow forces its unmatched readings to spell short periodic patterns. When the overlap gets long enough these patterns become incompatible. The original argument covers all large n and calls for exact checks on the small sizes. Below we give a second argument covering the small sizes too.

## Tests

The [exhaustive check](distances.csv) covered every binary rotation class at each length from 6 through 19, **58,810 classes** in all. Exactly one pair had distance one, fourteen had distance two and 57 had distance three. Of these 72 pairs, only two had the same number of marks and none agreed on all lag counts. All minima matched the formula. The [54 controls](controls.csv) include examples through length 137. All upper bounds, midpoint ambiguities and ten even-length cases where the distance stayed at one passed.

The [main search](errors.py) keeps a possible partner only if each tested group of four readings has at least one reading occurring on that partner. Losing three readings cannot destroy every member of any such group. The [independent checker](check.py) numbers repeated copies of each word and requires at least four matches among seven of the least frequent numbered words, or three among six at length six. Both then compute exact distances. Both account for all 2ⁿ labelled strings by the orbit sizes.

In the [small-case table](distances.csv), `d0` through `d3` count unordered pairs at each distance. The `equal_marks` and `equal_lags` columns count those among all pairs at distance at most three. Examples are two integer masks with bit j for slot j. In [controls.csv](controls.csv), `midway` gives one ambiguous multiset, with bit zero the first bit of a reading. The two midpoint distances can differ by one when the full distance is odd.

Use `python run.py 132` from the project root and `python -B experiments/132-errors/check.py --details` to audit the saved tables. The [plan](PLAN.md) relates this error model to prior work on distances between word counts and errors in substring readings.

## Further argument found after the plan

Here is an alternative proof that removes the reliance on finite enumeration at short lengths. Let m = ceil(n/2). For **binary** rings with n ≥ 6 and m ≤ k ≤ n,

    dₖ > 0    implies    dₖ ≥ min(4, 2k−n).

This is a lower bound when the readings differ. At k = K the [identification result](../129-recovery/) guarantees that all distinct rotation classes differ. The two examples then give the exact minimum. We do not claim the lower bound is sharp at every k.

**If dₘ = 0**, all lag counts agree, so any positive distance is at least four by the [endpoint argument](PLAN.md#two-upper-bounds-and-a-sharp-result-with-pair-counts).

**If dₘ = 1**, the total mark counts differ by one. Otherwise the first differing width is at least two, where the same endpoint argument gives distance at least two even without matching lag counts. Put the ring with more marks first. Each of the m one-position projections has excess one at bit 1. Thus the excess m-words are all ones in X and all zeros in Y. The first ring has at least m marks and the second has at most n−m. Their totals differ by one, so either X has exactly m marks or Y has exactly m blanks. At least one ring consists of a single run of ones and a single run of zeros. Both do, because their counts of the word 10 agree, and those count the runs. This is the balanced-run construction up to exchanging the symbols and the rings. It gives dₖ = 2k−n at k > m. The bound at k = m already holds.

**If dₘ ≥ 2**, monotonicity leaves just two cases. At m+1 we need two for even n and three for odd n. At m+2 we need four. We show that

* dₘ = dₘ₊₁ = 2 requires even n and forces dₘ₊₂ ≥ 4.
* dₘ₊₁ = dₘ₊₂ = 3 is impossible.

Use the positive and negative cycles from [the plan](PLAN.md#why-a-small-distance-must-increase). An unchanged distance d at widths h and h+1 decomposes the excess words of each sign into periodic cycles of total length d. The signs have disjoint sets of h-words. Reading the ring repeatedly gives a sequence indexed by the integers. Two blocks of lengths L and M with L+M ≤ 2n+1 have at most two nonempty overlaps when we fix one and shift the other by all multiples of n. Indeed the number of possible integer displacements giving overlap is L+M−1 ≤ 2n. If both lengths are at most n their total overlap is at least L+M−n by reducing both intervals modulo n. If one is longer than n, its full lap alone gives at least the shorter length. These overlaps are consecutive within each linear block, even at the seam.

### An unchanged distance of three

Here h = m+1. The excess words have length m+2. Any two from the same ring overlap for at least two consecutive positions. Consequently a constant pattern and an alternating pattern cannot both occur among the excess cycles there. Different constant patterns are impossible too. Thus the three excess words of one sign all follow one periodic pattern of period dividing three. Either there is a cycle of length three, or all cycles are constant. The two signs give different patterns up to translation.

Choose the three positive occurrences in X. Two starts have a shortest circular separation between 2 and floor(n/2). Lift them at that separation. They agree for at least two consecutive positions. In a nonconstant word of period three the three adjacent ordered pairs are distinct, so two symbols fix the phase. Joining the occurrences gives a segment of the positive pattern of length at least m+4.

Some negative h-word occurs in X. Indeed Y has an excess negative (h+1)-word immediately followed by a common (h+1)-word, by following the cycle of starts on Y until leaving the selected excess occurrences. The h-symbol overlap is negative and the common word also occurs on X. For n ≥ 8 its overlap with the first m+4 symbols of the positive segment totals at least 2m+5−n ≥ 5 positions. For n = 7 the same lower bound of five follows from a full lap in the positive segment and the negative length of five. Since 2m+5 ≤ 2n+1 there are at most two overlaps. One has length at least three. For n = 6 the positive segment covers the entire ring and its period divides six, so the negative h-word lies entirely in the positive pattern. Each case identifies the two periodic patterns, a contradiction.

### An unchanged distance of two

Here h = m. Each sign gives one pattern of period dividing two, since two cycles of length one must agree wherever their words overlap. Two excess (m+1)-words of the same sign overlap in at least one position, fixing the phase. Their union therefore contains a segment of that pattern of length m+2 on the corresponding ring.

No positive (m+1)-word occurs anywhere in Y. It would overlap the negative segment for at least three positions in total, hence at least two consecutive positions, identifying the patterns. Likewise no negative (m+1)-word occurs in X. Yet a positive m-word does occur in Y by the common-word argument above with signs exchanged. For odd n the same overlap estimate gives at least three positions in total, again impossible.

For even n take that positive m-word in Y and include the two flanking symbols. It cannot extend the positive pattern at either end, since **every phase** of the positive (m+1)-pattern occurs among the excess words. The resulting (m+2)-word is absent from X. Indeed any copy of its central m-word on X would overlap the positive segment of length m+2 in at least one position. One symbol fixes the phase of a given period-two pattern. The longer segment extends across at least one boundary of the shorter one, forcing one flanking symbol to continue the pattern.

Y also has at least three (m+2)-word occurrences containing a negative (m+1)-word, since the two negative starts and their immediate predecessors give at least three starts. None occurs in X. The additional occurrence above is different from these three, as both of its (m+1)-subwords contain a positive m-word. So dₘ₊₂ ≥ 4. This completes the proof.

### Other alphabets

The lower bound also holds for any finite alphabet. Write Cₐᵦ(t) for the number of starts with symbols a and b at separation t. Knowing all m-words gives every ordered pair count, since Cₐᵦ(t) = Cᵦₐ(n−t) and the sum over all t is the product of the two symbol totals. This fills the only possibly missing lag n/2 at even n. At a first differing width ≥ 2 the matrix of changes in the two endpoint symbols for each fixed interior has zero row and column sums. Any nonzero such integer matrix has at least two positive units. If pair counts agree, the matrices sum to zero, so at least two matrices change. The same four-reading bound follows. The arguments with cycles of total lengths two and three used no restriction on the alphabet.

At dₘ = 1 the excess words must be aᵐ and bᵐ for two different symbols. This accounts for at least m copies of a and m−1 of b in X, and the other way round in Y. A third symbol is possible only for n = 2m, when it occurs exactly once on each ring. Align this symbol. All its m-words agree at every position, forcing agreement everywhere except the opposite slot. At k ≥ m exactly 2k−n windows contain both the unique symbol and its opposite. These readings cannot match across rings since the unique symbol fixes the starting point. That gives the required distance. The two-symbol examples still attain the stated minimum at K.
