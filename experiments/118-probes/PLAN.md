# 118 · What is the shortest memory a detector actually uses?

At slot width 16 the [103 wave library](../103-neighborhoods/) needed at most seven slots to reproduce total winding at time 64. The numerical stencil allowed eleven. A long-range effect might be absent at every patch. It might instead cancel when counting over space, time or translated inputs. We will measure where the cancellations occur.

There is a converse question. If we see a seven-slot term in a formula, can we **force** the detector to need seven? We will use pairs whose density, ordered pair counts and all six-slot word counts match. This also gives a way to recover the relevant coefficients from readings on the two rings alone.

The final signed spans reported in 103 are already known. The separation by patch, location, time and measurement, and the recoveries from these new pairs, are new tests. We use the saved local tables as detectors. We do not run new waves or predict persistence to 320. Before this plan we tested the construction below on the first singleton, last singleton and full interior at L = 3, 4, 5, 6, 7 and 17.

## What can pair-matched comparisons measure?

Let g assign a real value to each L-bit word, L ≥ 3. At every starting point on a binary ring apply the same g, wrapping as needed, then sum. Expand g as a multilinear polynomial. The coefficient of a set S of positions is

    a(S) = Σ_{T⊆S} (−1)^(|S|−|T|) g(1_T).

Here 1_T has ones exactly on T. Substituting into the polynomial at the word 1_U sums a(S) over S ⊆ U. Every g(1_T) with T strictly smaller than U cancels by pairing choices that differ in one extra element. This also proves uniqueness by solving from small sets to large. For context on finite differences and interactions see [Marichal and Mathonet](https://arxiv.org/abs/0912.1547).

For nonempty S, shift its smallest index to zero. Add coefficients with the same shifted shape. Do this on ordinary integer offsets, before evaluation on a ring. Translation never affects a product's sum over all starts. For two rings of equal length with matching ordered pair counts at every lag, constants, singletons and pairs all cancel. Such pairs of sets are called homometric, also studied as [Z-related sets](https://arxiv.org/abs/1304.6608).

Every remaining shape has two endpoints 0,w and a nonempty subset U of the interior positions 1,…,w−1. Write c(w,U) for its merged coefficient. Its span is w+1 slots. For any two pair-matched inputs, the largest span k with c(w,U) ≠ 0 gives an upper bound on the memory needed. The counts of all words of length k on each ring determine every retained sum. If there is no such coefficient, every pair-matched comparison ties and we record zero.

## Make exactly one group of interior positions matter

Fix L. Put

    K = 3 max(ceil((L+1)/2), L−5),    n = 6K,    b = 2K/3−3.

All rings below have n slots and mark fraction 2/9. Choose 2 ≤ w ≤ L−1 and any nonempty subset I of positions 1,…,w−1. Use six fixed marks

    A = {0, w, K+w, 2K+w, 4K, 5K}.

Make a background B with period 3K. In a period of three K-slot blocks put the marks I in the first block. Leave the third blank. In the middle block take the first b−|I| positive offsets up to K−L+w inclusive, omitting w. Use positions K plus those offsets. Repeat the period twice. Compare

    X = A ∪ B,     Y = A ∪ (B+K).

This is possible since b ≥ L−2, and K−L+w−1 ≥ b−1 by K ≥ 3(L−5) and w ≥ 2. Neither background can meet A because both omit offsets 0,w modulo K. Each ring has 6+2b = 4K/3 marks.

The six marks of A visit every residue congruent to 0 or w modulo K once modulo 3K. Adding K permutes these six residues. Shifting B by K therefore preserves both cross counts with A at every lag. Pairs wholly in A or wholly in B give identical counts as well.

For a length-L window split g into its reading on the background, the sum of separate changes from individual A marks and the remainder. The background sums match by translation. The single changes also sum equally because the six residues see the same collection of length-L surroundings at each relative position.

The gaps in A are w,K,K,2K−w,K,K. Since K ≥ L, the remainder is possible only for windows seeing **both** 0 and w. Their union ranges from −(L−1−w) through L−1. In this interval the only background marks are I in X and none in Y. The bound on the middle-block offsets ensures that even the latest possible shifted filler mark lies at most at −(L−w). Thus in each contributing window only products using both endpoints and a nonempty subset of I survive subtraction. The L−w placements include each allowed translation of the marked shape once. The entire measured difference is

    D(w,I) = Σ_{∅≠U⊆I} c(w,U).

All counts of words through length w match since no such window sees both endpoints. At length w+1 the word with just the two ends marked has difference −1. This word reads the same backwards, so the two rings cannot be reflections of one another. The construction generalizes the background permutation of [104](../104-detectors/PLAN.md) while keeping the same density and length for every question asked of one detector.

### Sharpness and cost

Recover c(w,I) by subtracting from D(w,I) the already recovered coefficients at proper nonempty subsets of I. This works independently at each w. If some c(k−1,U) is nonzero, at least one D(k−1,I) is nonzero. These particular rings defeat **every** rule receiving only the two shorter word histograms, even with all ordered pair counts. This proves that the upper bound is sharp on the fixed-density family. The existence of a witness need not imply a distinction on a preassigned pair or ring size.

There are

    Σ_{w=2}^{L−1} (2^(w−1)−1) = 2^(L−1)−L

measurements. They form an invertible triangular system with ones on the diagonal. This many scalar **differences** are necessary in the worst case for arbitrary real-valued g if one wants to recover every c. Any values of c can be realized by using only the shapes starting at zero. Each paired query is one linear equation in these unknowns. Even if the next question depends on prior answers, the path of all-zero answers leaves a nonzero kernel when too few questions are asked. The argument assumes exactly one scalar sum difference per query. It gives no lower bound for reading many separate events on a reference ring.

For a cyclic response that reverses sign under reflection on every ring, the merged c must negate under reversal. Apply the recovery to the sum of the detector and its reflection. Palindromic interiors then give zero, and one interior per other reversal pair suffices. This count is also sharp on that class, by taking arbitrary differences of reflected monomials. At L = 11 this uses 465 comparisons instead of 1,013. At L = 7 the numbers are 21 and 57. Test both counts by enumeration. Check that a detector using all eleven marked positions defeats the omission of its one necessary query.

## Test the saved wave measurements

Use [103's library.csv](../103-neighborhoods/library.csv) at L = 11. This table has one eleven-bit word of each kind per setting. The recorded events run through T = 4D, with D = 16 or 8 and ticks of .05. B in this paragraph denotes **cells per slot**, 16D. For each event use the offset x of the right vertex, 0 ≤ x < B. Assign the boundary x = 0 entirely to that slot. It depends on at most the first ten bits of the word, since a patch at tick t reads initial sites from x−t to x+t−1. Hence moving part of it to the preceding slot changes local bookkeeping but leaves cyclic totals unchanged. Verify this against 103's half assignment.

Use three local tables per setting. Sum the two signed triangle counts on the first diagonal. Also sum absolute triangle counts on each diagonal separately. Require the signed counts to agree for the two diagonals at every patch. The unsigned observables can differ. All table readings are integers.

For each observable measure the following spans. A constant has span zero. A singleton has span one. For a local table on eleven inputs, the span is the largest distance between the leftmost and rightmost variables of a nonzero monomial plus one. For cyclic totals, merge translations first. All maxima use the whole library at a setting.

1. Record the widest stencil allowed at a nonzero patch by the tick and its position. Measure the largest actual span on one patch with a fixed tick and position.
2. Sum over time at each position, and separately over positions at each tick. Also sum over both within the slot. Record the largest raw span in each case.
3. Measure the largest merged span around a ring at a single tick and over the entire interval. Finally ignore all terms of order below three and measure the sharp span for the pair-matched comparison. These distinctions allow temporal and spatial cancellations to be separated. They identify dependence on inputs, without attributing an event to a physical object.
4. Apply each of the 48 total tables on all 1,013 pairs at n = 108. Require exact recovery of every merged coefficient of order at least three. At each nonzero sharp span, give a pair attaining it. On the even pulse require the signed cyclic coefficients to negate under reflection and the reduced protocol to give identical results. Treat any disagreement as a failure. Report directional pulses separately.
5. Replay [the sparse 27-slot pair](../103-neighborhoods/README.md#a-correct-forecast-with-a-close-counterexample) on every total table. Compute the difference both directly and from recovered coefficients. Products of order above six vanish identically on a ring with only six marks. A test on that ring alone cannot recover arbitrary eleven-slot interactions.

### Controls and files

Test thirteen synthetic tables as well. Use a constant, the first bit, a product of the two ends, the difference and the sum of the products at offsets (0,1,10) and (0,9,10), a product at (2,4,8), AND, OR and parity of all eleven bits, and the product at (0,4,9) minus that at (1,5,10). The last difference must telescope on any ring despite raw span ten. Add the cube of the sum with weights 2ʲ at offset j, and the center output of [rules 90 and 146](../108-fronts/) after five updates. The AND control needs order eleven and can distinguish one probe pair but no six-mark pair.

Save the inputs and checks in `pairs.csv`, the two sums, differences and coefficients in `responses.csv`, and the span and control results in `spans.csv`. Check every lag and every shorter word histogram on each pair, and verify the signed differences at full length from the endpoint construction. Independently verify merged and raw spans using finite differences on the truth tables. Keep failures visible. Comparisons of these exact tables cannot establish continuum accuracy or later winding.
