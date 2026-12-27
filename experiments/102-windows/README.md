# 102 · Why seven slots?

**The first extra triple spans six gaps. It takes seven consecutive slots to contain it.** No spatial average of a function of six consecutive bits can distinguish these two rings. A cubic average can do so at seven. Doubling the spacing moves the first difference to thirteen. Even keeping all 27 slots and the agreement of every pair count, changing their order can move it to four.

## The extra triple

The two inputs from [100](../100-obstructions/) share marks at 0, 6 and 12. X adds 1, 10 and 19. Y adds 7, 16 and 25. Why do pair counts agree? The added marks shift as a unit by six. For pairs between the two groups, the added marks repeat every nine slots. Shifting by six simply permutes the shared marks' residues 0, 6 and 3 modulo nine. So the number of pairs at each distance stays the same.

The shared marks are at least six steps apart and the others are nine steps apart. A window of six slots can contain at most two marks. The single and pair counts therefore fix the same counts for **all** such words, including the empty ones.

At seven slots there are two windows with both ends marked in each input. Read from left to right.

| Slots | X | Y |
| --- | --- | --- |
| 0 through 6 | `1100001` | `1000001` |
| 6 through 12 | `1000101` | `1100001` |

Cancel the common word. The difference is one extra mark at offset 4 between marked ends at offsets 0 and 6. Measured backwards from the right end, their delays are 6, 2 and 0. The cube counts all six orders of these delays. Their sum is eight. This gives **6r⁸** more in X at retention r, before dividing by the common normalization from [99](../99-memory-ring/). Every positive r works for this pair at this tick. A full lap erases the difference again.

The [52 controls](controls.csv) include three ways to change this example.

* All six common shifts kept seven. Spacing the original slots d steps apart gave the predicted first tick 6d+1 and excess 6r^(8d) for d = 1, 2, 3, 4, 6, 9, 12. Shorter windows see at most six original slots. At the first difference, stretching the triple multiplies every delay by d.
* Replacing each position i by mi modulo 27 with m coprime to 27 keeps the two rings matched in pair counts. It permutes the distances. The 18 choices split evenly. For m congruent to ±1, ±2 or ±4 modulo 9, the first ticks were respectively **7, 5 and 4**. Adding nine to m fixes the shared marks and permutes each set of three added marks. Negation reverses the rings.
* For example, m = 4 puts the shared marks at 0, 21 and 24. X adds a mark at 22. Only X contains the triple 21, 22, 24, and neither input has any triple in three slots. The first difference is at four.

## What a history of cubic readings measures

Let x be the binary signal around a ring of n slots. Write C(w) for the number of marked pairs at offsets 0 and w, and T(j,w) for the number of marked triples at 0, j and w. Let P₀ = 0. With indices taken cyclically, form

    P_t(r) = Σ_i (Σ_{a=0}^{t−1} r^a x_{i−a})³
    Q_t(r) = P_t(r) − (1+r³)P_{t−1}(r) + r³P_{t−2}(r)    for t ≥ 2.

**Knowing the exact polynomials P₁ through P_t is equivalent to knowing every single, pair and triple count that fits into t slots**, for 1 ≤ t ≤ n. P₁ gives the mark count. In Q_t the subtractions discard terms missing either end. A shift by one of all three delays accounts for r³. The last term adds back the overlap. With w = t−1 this leaves

    Q_t(r) = 3 C(w)(r^w + r^{2w}) + 6 Σ_{j=1}^{w−1} T(j,w) r^{2w−j}.

Each interior position has its own power. One can read off the counts, or use them in the recurrence to recover the history. Thus for rings matched in pair counts, the first unequal polynomial occurs exactly when the shortest unequal triple fits. Equality at one late tick says less. [The plan](PLAN.md) gives details and the connection to cyclic three-point counts.

## When the first word arrives earlier

At the first unequal word length, fix the inner bits s. Let δ(s) be the difference in counts of `1s1`. The shorter words agree. Changing either end bit flips the sign of the difference, because summing over that bit gives a shorter word. The pair difference is Σ δ(s), and the triple difference at interior position j is Σ s_j δ(s). These sums can all vanish together while individual words differ. The first opportunity is at length four. On two inner bits the four differences can be proportional to (1, −1, −1, 1).

We [compared](onsets.csv) all unordered pairs of distinct binary patterns up to rotation with identical pair counts at all separations, at every size from 3 through 19. Each comparison uses the entire history through one lap.

| Relation | Same first tick for words and cube | Words earlier, cube later | Words differ, cube always tied |
| --- | ---: | ---: | ---: |
| Reflections | 27,188 | 426 | 13 |
| Other pairs | 11,823 | 30 | 0 |
| Total | 39,011 | 456 | 13 |

The delay can be arbitrarily long even when the rings differ under reflection.

* In the eight-block construction in the [plan](PLAN.md), the first four bits of a block have opposite parity in X and Y. Each choice of up to three bits has the same counts. The first unequal triple crosses a block boundary. For block spacing B ≥ 6 the first word distinction is at four and the first cubic distinction is at B−1, with excess 12r^(2B−5). All eleven tests passed. At B = 61, the first ticks were **4 and 60**.
* A second construction reverses a short pattern separately in three widely spaced copies. Local triple counts inside each small block cancel in the total. The first surviving triple reaches across the shortest gap L. All five examples on prime sizes and their five composite controls gave the predicted first ticks 5 and L+2, with excess 18(r^(2L+1)−r^(L+2)). On **6,337** slots the first ticks were **5 and 31**, exactly as on 6,330. The argument works on every sufficiently large ring for each L. The folded and equal-weight readings missed this first cubic difference in all ten examples.

## How the measurement can hide a difference

Here are all 11,853 pairs **other than reflections**. Compare against the first difference of the full polynomial history. The folded measurement adds the reading from the reversed ring at the same tick. It keeps the sums of triple counts at j and w−j. Equal weights keep just the total over j, the term that enters the leading wave prediction in [101](../101-contact/).

| Measurement | Same tick | Later | Tied through one lap |
| --- | ---: | ---: | ---: |
| Retention 1/2 | 11,809 | 44 | 0 |
| Retention (√5−1)/2 | 11,759 | 93 | 1 |
| Folded polynomial | 10,921 | 916 | 16 |
| Equal weights, r = 1 | 10,524 | 1,038 | 291 |

For the 27,614 reflections with a cubic difference, both retentions below one kept the first tick. The folded and equal-weight readings tied on every reflection by symmetry.

[Exact examples](witnesses.csv) show why each of the two retentions below one can fail. Integer masks use the lowest bit for slot zero.

* On 17 slots, masks 3381 and 5211 first differ at tick four by 6r⁴(1−2r). At r = 1/2 the first difference moves to five.
* On 14 slots, masks 1437 and 1491 first differ at tick five by 6r⁵(1−r−r²). At the inverse golden ratio the first difference moves to six.
* On 18 slots, masks 28217 and 28231 give a stronger failure. One is the complement of the other after rotation. At tick eight the triple differences are (1, 1, −1, −1, −1, 1), giving **6r⁸(r²+r−1)(r³−1)**. Both positive roots give ties at every tick through 18. These are the only positive gains that can keep this pair tied.

**Why a tie through the entire history of one lap lasts forever.** This consequence followed the enumeration. For pair-matched masks and r > 0 write A(w) = Σ_{j=1}^{w−1} ΔT(j,w) r^{w−j}. The same endpoint argument gives ΔQ_{w+1} = 6r^w A(w), even across repeated laps. If every P through n agrees, A(1) through A(n−1) vanish. Widths divisible by n reduce to pair counts. For width kn+u with 1 ≤ u < n, split the interval at each multiple of n and each position congruent to u. Terms at these cuts vanish because the corresponding bits coincide with endpoints. The successive pieces give A(u) and A(n−u) times powers of r. For the second piece, translate the start by u to get ΔT(u+j,u) = ΔT(j,n−u). Every piece is zero, so the recurrence keeps all later P equal. The same argument works coefficient by coefficient for the polynomial history and for sums of the two orientations.

These cancellations are exact statements for specified inputs and sensors. The golden ratio enters here as a root of an integer polynomial. Noise or rounding can hide other distinctions. None of these calculations predicts final winding.

## Reproduce

Run `python run.py 102` from the repository root. To check the saved results, use `python -B experiments/102-windows/check.py`. The [driver](windows.py) counts endpoints. The [checker](check.py) generates the patterns independently and evolves the memory at an integer gain large enough to store each coefficient in a separate digit. It checked 39,480 pairs and 52 controls. A zero tick in the tables means no distinction through n, or through the explicit `through` limit for a control. In the witness table `endpoint` records δ(s) for nonzero entries, packing the first interior bit at the low end. The `differences` column gives ΔT in increasing j at the first unequal cubic tick.

For an independent proof of the original 27-slot case, run `lean Seven.lean` in this directory with Lean 4.28.0 and its standard library. [Seven.lean](Seven.lean) verifies the word counts through six and the unequal count of `1000101` at seven. Separately it lists all ordered triples of marked delays, including repeats. The lists of degrees agree up to permutation through six. At seven, X has exactly six extra copies of eight. For any integer weight per degree the excess is six times the weight assigned to degree eight. The formal proof covers these two rings. The general identities above use the written arguments.
