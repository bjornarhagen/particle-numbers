# 132 · What happens when a whole reading is wrong?

Take all n contiguous k-bit words of a binary ring, including every starting position and wrapping across the seam. Keep their multiplicities, discard their order and allow one or more readings to be replaced by arbitrary k-bit words. The replacement need not resemble the true word. The question is whether a unique rotation class is still determined among all length-n binary rings.

[129](../129-recovery/) gives the exact worst-case width K = floor(2n/3) for identification without errors, n ≥ 6. We test the distance at **that same width**. This plan grew from a small pilot at n = 6,…,11, where the minimum was 2K−n. It precedes the remaining enumerations.

Write Hₖ(X) for word counts and

    dₖ(X,Y) = ½ Σ_w |Hₖ(X)[w] − Hₖ(Y)[w]|
            = n − Σ_w min(Hₖ(X)[w], Hₖ(Y)[w]).

The second equality follows by canceling common readings. This is the minimum number of substitutions of **entire readings** needed to turn one histogram into the other. It is half the cyclic version of the count distance in [Ukkonen's work on q-grams](https://profs.sci.univr.it/~liptak/ALBioinfo/2011_2012/files/UkkonenTCS92.pdf). [Ota, Kamiya and Manada](https://www.jstage.jst.go.jp/article/transfun/E109.A/5/E109.A_2025EAP1078/_article/-char/en) consider a bit flip, insertion or deletion within a substring. Here the number of whole readings stays fixed. This is a mathematical worst-case test and makes no assumption of independent errors or a physical source of noise.

## Predictions

* For non-equivalent binary rings of n ≥ 6 slots the minimum d_K is **min(4,2K−n)**. In particular one bad reading is always correctable at n ≥ 12, while two may defeat unique recovery at any length.
* If the exact pair counts at every lag are also available without error, the minimum among pairs sharing those counts is **four** at every n ≥ 6. This covers the reflected three-mark examples that force the width in 129.

Minimum distance D permits correction of t substitutions exactly when 2t < D. Necessity follows by taking a shortest sequence of substitutions between closest histograms and stopping midway. The intermediate histogram is a valid multiset of readings and lies within ⌈D/2⌉ of both. Sufficiency follows by the triangle inequality. We ask about uniqueness, without a claim that exhaustive lookup is efficient.

## Two upper bounds and a sharp result with pair counts

Use [129's three-mark construction](../129-recovery/PLAN.md#lower-bound-with-three-marks) and its reflection. They agree through K−1. At width K each orientation has one word containing all three marks, with both ends occupied. Its interior mark occupies a different position on the two rings. Every other word with both ends occupied has empty interior and those counts agree by equality of the pair counts.

Here is why these two changes give distance four. Whenever two histograms first differ at width w ≥ 2, let δ(s) be the change in count of 1s1, for each binary interior s of length w−2. Summing out either endpoint gives zero change since the shorter histograms agree. Thus the four entries for that interior have changes δ, −δ, −δ, δ. If the pair counts agree at lag w−1, then Σ δ(s) = 0. A nonzero integer vector summing to zero has absolute sum at least two. The distance is twice this sum, giving at least four. In the three-mark example the nonzero δ are +1 and −1. Projection to a shorter width cannot increase d, so this also proves the lower bound for any two pair-matched inputs at K. The first differing width exists by 129.

For another control compare a single run of M = floor(n/2) ones with a run of M+1 ones. The other slots are zero. Every common K-word has exactly one transition. A word containing two transitions specifies the full length of the enclosed run, different for both symbols. A constant word cannot be common because K>M. A common word of the form ones then zeros may contain a ones, with

    K−(n−M−1) ≤ a ≤ M.

Both parts are nonempty. Each choice occurs once per ring. There are n−K such choices, and the reversed words give the same number. The distance is 2K−n. This pair does not have equal mark counts.

## Why a small distance must increase

Write m = ceil(n/2). The key claim is that for any two cyclic words,

    0 < dₕ = dₕ₊₁ = d   implies   h < m+d−1,    for h < n.

The proof of this claim allows any finite alphabet. Suppose to the contrary that h ≥ m+d−1. Cancel the common (h+1)-words. Call the d excess readings from X positive and the d from Y negative. These are multisets.

1. Draw the positive words as directed edges from their h-symbol prefix to their h-symbol suffix. Draw the negative words separately. The prefix and suffix multisets each give the length-h histogram on projection. Equality dₕ = dₕ₊₁ means neither projection cancels any excess term against the other sign. Consequently on either graph the in-degree equals the out-degree at every vertex. The two graphs also have disjoint vertex sets.
2. Partition each balanced graph into directed cycles by following edges and removing cycles until none remain. A cycle of length p spells a periodic sequence with period p. All its edges are (h+1)-words of this sequence, since every following vertex shifts the window by one place.
3. All cycles of one sign spell the same infinite periodic word up to translation. To see this, take cycles of lengths p,q on that side. If they are different cycles, p+q ≤ d. Take one (h+1)-word from each and place it at an actual occurrence in the corresponding ring. Their intersection has at least 2(h+1)−n ≥ 2d positions, in at most two arcs. Hence they agree on a consecutive block of at least d positions. Two periodic sequences of periods p,q agreeing for p+q steps agree forever. Indeed the first sequence agrees with its q-shift on p consecutive positions, so everywhere. The two sequences now share period q and one whole period.
4. Each sign therefore has one periodic pattern. Its least period divides every cycle length on that side and hence divides d. The two periodic patterns are different, since a cycle traverses every phase of its pattern and the vertex sets are disjoint.
5. No positive (h+1)-word can occur anywhere in Y. If one did, its overlap with a negative word there would contain at least d consecutive positions. This would identify the two periodic patterns, both of period d. The same holds with the signs exchanged.
6. Since d<n, there is at least one common reading. On X move around the ring to find a positive reading immediately followed by a common one. The latter's prefix of length h belongs to the positive pattern. In Y this prefix and a negative reading overlap in at least 2h+1−n ≥ 2d−1 positions, in at most two arcs. Thus they agree on at least d consecutive positions, again impossible.

This proves the key claim. A shortest positive discrepancy cannot keep the same small size indefinitely.

At width m the pair counts are already known from the word counts. For odd n every lag is covered in one of the directions. For even n only the antipodal lag might be missing, and the sum of all ordered pair counts equals the square of the mark count. Thus if dₘ = 0 then all pair counts agree and the earlier four-reading result applies. If dₘ ≥ 1, monotonicity and the key claim imply successively

    dₘ₊₁ ≥ 2,    dₘ₊₂ ≥ 3,    dₘ₊₃ ≥ 4

whenever these indices exist. This gives the desired lower bound once K ≥ m+3, including all n ≥ 20. More generally dₖ ≥ k−m+1 for k≥m whenever dₘ > 0, by the same induction.

## Exact small cases and attempts to break the conclusion

1. Generate all binary necklaces for each n=6,…,19. At K enumerate all pairs with d_K ≤ 3, including any zero distance. Count by distance, give an example at each nonempty distance, and check whether any such pair agrees in mark count or in all lag counts. Require the proposed formula for the global minimum. The finite checks form part of the argument for sizes where K < m+3.
2. For the search, four chosen readings on X must include at least one shared reading if d_K ≤ 3. This remains true with repeated readings. Index possible partners by word. Intersect the resulting sets over several disjoint groups of four and evaluate exact distances of every surviving pair. A separate checker uses different candidate selection. Verify the necklaces cover all labelled strings with their rotation multiplicities.
3. Test both upper constructions at every size in the preceding range and at 20, 21, 24, 27, 31, 64, 97 and 137. Check exact distance, shortest-substitution midpoint ambiguity and equal lags for the reflection case. Preserve failed predictions.
4. On even lengths n ≥ 6 in this list, compare the two balanced runs again at h=n/2−1 and h+1. Expect the distance to stay one, attaining the first boundary of the key claim. This challenges any attempt to flatten its dependence on the available overlap.

Record the complete small cases in `distances.csv` and the constructed examples in `controls.csv`. Use no precomputed measurement files or floating-point comparisons.
