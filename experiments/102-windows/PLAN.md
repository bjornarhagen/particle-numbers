# 102 · Why step seven?

In [100](../100-obstructions/) a pair of marked rings looked identical to the one-way cubic memory through step six. It distinguished them at seven. In [101](../101-contact/) the corresponding local arrangement also predicted a small difference in a wave. Here we ask which features force the first step and which measurements can miss it.

## What the history contains

Number the slots around a ring of known size n. Use a fixed binary input x. A window of t consecutive slots has width w = t−1, measured in **steps between slots**. Write

    C(w)   = Σ_i x_i x_{i+w}
    T(j,w) = Σ_i x_i x_{i+j} x_{i+w}
    P_t(r) = Σ_i (Σ_{a=0}^{t−1} r^a x_{i−a})³

where indices wrap around. The [normalized sensor of 99](../99-memory-ring/) divides P_t by n(1+r+…+r^{t−1})³. This known divisor is common to both inputs. Compare polynomials exactly, including every coefficient. Knowing one such polynomial is equivalent to knowing its value at [an exact transcendental r](../99-memory-ring/PLAN.md). A rounded sample has no such guarantee.

**Claim.** The history of cubic polynomials through tick t gives exactly all counts of one, two and three marks fitting inside t consecutive slots. A single late reading can lose information.

P₀ = 0 and P₁ is the mark count. At t ≥ 2 form

    Q_t = P_t − (1+r³)P_{t−1} + r³ P_{t−2}.

Expanding the cube gives three ordered delays. Subtract terms missing the oldest delay and then terms missing the newest. The latter sum is r³ P_{t−1} because increasing all three delays by one changes the weight by r³ and leaves the occurrence count unchanged. Add back the terms missing both. The remaining triples touch both ends. For 1 ≤ w = t−1 < n this gives

    Q_t = 3 C(w) (r^w + r^{2w}) + 6 Σ_{j=1}^{w−1} T(j,w) r^{2w−j}.

The endpoint powers give the pair count. Every interior power gives one distinct triple count. Running the same recurrence backwards from the counts reconstructs the entire history. These are local parts of the cyclic three-point data studied by [Jaming and Kolountzakis](https://eigen-space.org/ps/triples.pdf#page=1). For t = n all offsets have been covered.

Thus for inputs with matching pair counts at **all** separations, the first unequal polynomial must occur at one plus the shortest width of an unequal marked triple. At a particular gain a weighted sum can cancel, delaying the distinction. The first unequal value of Q occurs at the first unequal P even at that gain, by the recurrence with equal past. Reflection sends j to w−j. Adding the reading for the reversed mask to the forward one recovers the sums of the corresponding reflected triples. Setting r = 1 instead retains only the total over j at each width. These two tests lose different information.

## Why a different local measurement can be faster

Let H_t(v) count every occurrence of the specific t-bit word v around the ring. It includes zeros. The histogram determines every sum of a function of t consecutive inputs. If two histograms differ, a function that is one only on a word with differing counts suffices to separate them. These are **cyclic** occurrences, related to the factor counts used for [k-abelian equivalence of finite words](https://doi.org/10.1016/j.tcs.2016.06.010).

Suppose all shorter histograms agree. For each fixed interior word s, the difference in the count of words as the endpoints vary is

                          last bit
                          0     1
    first bit        0    δ_s  −δ_s
                     1   −δ_s   δ_s

where δ_s = ΔH_t(1s1). Each row and column must sum to zero by the shorter histograms. Consequently ΔC(w) = Σ δ_s and ΔT(j,w) = Σ s_j δ_s. At this first word difference the cubic history detects exactly the constant and one-bit sums of the vector δ. For equal-pair inputs the constant term vanishes. If the one-bit sums vanish too, the difference is invisible to every polynomial of total degree at most three in these local bits. At t = 3 vanishing of both sums forces δ = 0. At t = 4 there is room for a nonzero contrast (1,−1,−1,1) on the two interior bits.

## Constructions and controls

1. **Vary the seven-step example.** X marks 0,1,6,10,12,19 and Y marks 0,6,7,12,16,25 on 27 slots. These are the known inputs from 100. Replace each index i by di on 27d slots, inserting zeros, for d = 1,2,3,4,6,9,12. Predict the first unequal word and triple at 6d+1 with ΔP = 6r^{8d}. Every shorter window samples at most six original slots. Also replace i by mi modulo 27 for every m coprime to 27. This preserves agreement of all pairs while changing the spatial order. Test if seven persists under each relabeling. Test the six unit shifts of a common origin 1 through 6 as controls.

2. **Separate word length from cubic onset.** Place these eight rows at the first three slots of successive blocks of B slots.

       000  010  110  001  011  100  101  111

   Put a mark at offset three in the even-numbered blocks of X and odd-numbered blocks of Y, starting at block zero. All other slots are empty. The rows have alternating parity. Both parities contain each of the first three bits twice. Hence at every block lag the pair count between any one of these columns and column four agrees. The fourth column alone merely shifts by one block. All pair counts agree.

   Inside one block every choice of up to three bits at the active positions has the same counts in X and Y. Four adjacent marks occur once in Y and never in X. A triple crossing blocks can first differ when it includes the alternating column and two other bits from different blocks. A single block's two bits jointly have equal counts in the two parities, at any fixed distance from the alternating column. At width B−2 the only new triple of the required kind uses the third and fourth slots of a block and the first slot of the next. Its count differs by two. Predict first word difference at four and first cubic difference at B−1 with ΔP = 12r^{2B−5}. The prediction applies for every B ≥ 6. Test B = 6,7,8,9,11,13,17,23,31,43,61. These pairs differ even with reflection allowed.

3. **Place a gap on prime rings too.** Fix L ≥ 5. Form a finite motif of sixteen blocks, each with five active positions followed by padding. On the offsets {0,1,2,4} take all eight even subsets, and on {0,2,3,4} all eight odd subsets. Use each subset in a separate block. Put {0,3,4} first, {0} second, {0,4} last and the remaining subsets in lexicographic order. Leave the empty subset in the list. Space the block starts L+4 apart for the first pair and L+6 thereafter. Write d for the position of the last mark, counted from zero, and E = 2d+1.

   On n ≥ 6E slots put three copies of the motif at 0,E,3E for X. Use the same starts but reverse each motif by sending internal position a to d−a for Y. All pair counts agree by adding the differences between copy starts to the internal pair differences. The gaps between copies are the three longest gaps and are distinct, so no reflection works. A translation would need the motifs to match.

   Inside a block all proper subsets of the four varying bits have uniform joint counts in either parity. Hence reversing the motif preserves the totals for every local marked triple contained within one block. At five slots, word 11101 occurs in X and its reverse in Y. The shortest inter-block gap is L and cannot itself contain an interior mark. At width L+1 a window first reaches a triple crossing a block boundary. Its offsets are 0,1,L+1 in X and 0,L,L+1 in Y. All other boundaries are farther. Predict first word distinction at five and first cubic distinction at L+2, with ΔP = 18(r^{2L+1}−r^{L+2}). Reflection folding and equal weights must both miss this first cubic distinction. Test L = 5,7,11,17,29 with n the first prime above 6E and also with n = 6E. This construction permits arbitrarily long delays even for prime-sized rings.

## Enumeration and audit

Compare every unordered pair of distinct nonconstant binary masks up to rotation with identical pair counts at all lags, at every n from 3 through 19. Keep mirror pairs as their own group. For each pair record the first unequal word length, the first unequal cubic polynomial, the first unequal sum of forward and reflected cubic polynomials, and the first unequal cubic at each of r = 1/2, r = (√5−1)/2, and r = 1. Compare through n and retain failures to separate. No finite detector threshold is used. The value 1 tests equal weights at finite windows only.

* In `onsets.csv` group by n, mirror status and these six lengths. Predict that the cubic history agrees with the first unequal triple, always at least as late as the word distinction. Test the stronger conjecture that they coincide whenever the triple appears, and separately that the two specified gains below one always retain the first available distinction. Assess the symmetry and equal-weight losses separately. A single counterexample rejects a universal claim.
* In `witnesses.csv` retain the first example at each n of each type of delay or permanent tie, together with its offsets and endpoint contrasts. Use increasing integer masks with slot zero the low bit. In `controls.csv` check the constructed families above, including exact predicted coefficients. For large synthetic cases evaluate through the predicted first cubic tick and record a longer required length as unobserved within the test.
* The driver uses bit masks and endpoint counts. The checker builds the memory by passing integer state around each ring at a gain large enough to pack the coefficients without carries. It recovers the individual counts independently and confirms the small-ring histograms, selected counterexamples, gain reductions and geometric controls. For large padded examples it may exploit the sparsity of the marked sets. Use only exact integer operations. This is a test of the stated sensors. No priority claim or inference of a physical constant is intended.

The 27-slot example and the general span formula at the first difference were already known from 100 and 101. The endpoint identity and control constructions preceded the enumeration. We selected the eight-row order by checking its parity and one cross-column sum.

## Independent formal target

Use a standalone Lean 4.28 file `Seven.lean` with only core and Std. For the two specified 27-slot inputs, prove the counts of consecutive words agree through length six and differ at seven. Independently count ordered triples of delays by total exponent, with repeated delays allowed. Prove that the first six polynomials agree and the only excess at tick seven is six copies of degree eight. Extend the coefficient check to arbitrary integer weights per degree. This target covers the specific sparse example, separate from the general mathematical argument and the simulations.
