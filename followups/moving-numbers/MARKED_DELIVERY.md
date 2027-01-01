# Can an absent packet be separated from a deliberately sent zero?

Experimental extension · [Original comparison](COUNTED_COMPARE.md) · [State model](COMPARE_MEMORY.md) · [Verifier](marked_delivery.py) · [Control](marked_suffixes.py)

**Yes, with a positive signal for zero.** At length twelve the minimum between-arrival memory for checking all four species including the two inert ones is 42 bits. A missing token still leaves the device waiting.

## The rule

Each source sends an entire length-n packet or one Z for the algebraic zero packet. The empty word is the multiplicative identity, a different object outside this positive length experiment. Without a Z, a deliberate zero and a missing packet could both be silence.

Let K=2ⁿ, S=K−1, N the whole packet size and T the number of A and B combined. Each word consists of a fixed part F and S signs, split arbitrarily between plus and minus. F has (T−S)/2 signs of each kind and N−T neutrals. Use A as plus and B as minus, reversing them for the second source. Map I and C to neutrals.

Give Z a credit of N and all other tokens one. Only credit 2N ends the wait. Then two markers mean equal, a single marker means different and no markers require the plus count congruent to T modulo K. A forged credit or relabeled particle violates this model.

## Exact size

A deterministic receiver with two latched answer states requires exactly

    K(2N−K+2) + N + 1 states.

For n=12 this is 2,547,762,661,280. The binary size measures configurations at arrival boundaries. A controller, buffers, resetting and routing can cost extra.

With no marker use the [residue construction](COMPARE_MEMORY.md) with 2N steps and target T, retaining at most min(m+1,K,2N−m+2) states at credit m. This includes collapsing residues that require too many plus signs. For N ≤ m ≤ 2N−S keep one additional marked state. At m=N it can still receive a second Z. Beyond this, a mixed input is forced. Once fewer than S tokens remain, merge the marked state into the ordinary forced mismatch state. Adding these N−S+1 states to the ordinary bound gives the formula.

## Matching lower bound

Fix one order for F. Consider the legal delivery template

    S variable signs · F · F · S variable signs.

In the two variable blocks combined every split is legal. Exactly S pluses there give equality. At credit m<2N with j variable signs consumed, select a prefix for each variable plus count x from max(0,j−S) through min(j,S). Each can finish equal, and its equality suffix finishes all other selected counts in that layer unequal. When j>S also select x=S+1, which can only finish unequal. These choices give the ordinary width above.

At each extra layer select Z followed by the first m−N tokens of F. An ordinary equality suffix here includes precisely the rest of F and S variable signs, so after this marked prefix it completes a mixed input. This separates the added state from every ordinary one in that layer.

To separate different layers, complete the later prefix with ordinary tokens following its template. After the earlier prefix this continuation has too little credit to finish and remains legal.

* Two ordinary prefixes use no more than the two fixed parts and 2S variable slots together with this suffix. Two marked prefixes obey the corresponding one-word bound.
* An earlier marked prefix followed by the later ordinary suffix uses at most one F and S sign slots besides Z. The later position is already in the second fixed block or beyond.
* If only the later prefix is marked, its suffix uses the tail of one F and S signs. At the earlier position at most the complementary part of the second F and the first S signs could have been consumed in addition to the first F.

The earlier receiver must therefore wait. This proves pairwise distinction. The two final answers add two states. The control distinguishes all 130,816 pairs of selected waiting prefixes at length three. The verifier explores every last-token choice on 19,558 count prefixes there.
