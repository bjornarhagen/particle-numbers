# The two cancellations can be resolved without preparing another packet

Experimental computer-assisted proof · [Fifth derivatives and definitions](RING_PACKET.md) · [Verifier](ring_six.py) · [Control](ring_six_literal.py)

With independent uniform starts on n≥5 sites, positive common rates and nonzero opposite biases of known magnitude, the exact terminal weight laws over time identify every packet up to exchanging B,C, **except for light labels when H=0 or L=H=1**. No contact times or positions need to be recorded. Knowing the input weight can also be replaced by taking the limit at time zero.

Keep S,m,J=m−S and use P₃(t) for the probability of exactly three lost weight units. Here a subscript on parentheses indicates a time derivative at zero. Put K=α²κ⁴δ²/n³. The reference changes between the two cases.

## When L=H≥2

The fifth derivative of S determines bc. Subtract the all-I light reference **at those same heavy counts**. Then

    Δ(P₃)₆ / K = aH(H−1)(8n+33H−28)/4 − 4H binom(a,2).

This increases strictly with a on 0,…,H. Even at the last increment the difference is H(H−1)[(8n+33H−28)/4−4]>0.

## When L=6n+19(H−2), H≥2

The fifth derivative of J determines a. Subtract the all-B heavy reference **at this same light split**. With q=H−2,

    Δ(J)₆ / K = −bc [84n²+87n+1631nq/2+1645q²+160q+(30n+91q−13)a].

The bracket is strictly positive. The remaining unknown bc fixes the unordered roots of x²−Hx+bc. These two lines never overlap. If H=1 the heavy split is already fixed up to reflection, and the light contrast of order five works for L≥2. At H=0 all labels follow the same spatial rules within the light class forever. At L=H=1 the single contact leaves one heavy, so even a full weight trajectory cannot reveal the light type. A missing light split when L=0 is vacuous.

## Certificate of the two polynomials

The verifier works with relative offsets on the integer line, separately from the literal ring code. Each block has one independent uniform origin. The algorithm starts with singleton blocks. It enumerates all operator orders. It does not discard disjoint groups of contacts.

1. As in the order-five argument, a contrast requires at least three contacts and two signed hops. At order six one must take four contacts and two signed hops, or three contacts, two signed hops and one unbiased hop. Odd signed terms vanish by reflection. The final contact on the constant one is (z−1) times the visible-pair count, where z marks each loss.
2. A hop shifts one offset. A singleton's motion averages out. Within one block a contact requires equal offsets. Across two blocks align the meeting particles, multiply by 1/n and join the blocks, **even on the negative diagonal**. Each change of origin preserves the conditional uniform law. The span of each block is bounded by the number of hops already used. At most three hops occur, so n≥5 permits these integer equality tests. Both possible orders of a reaction use the original multiplication table, here implemented by cases.
3. After subtracting a reference, every surviving term depends on at most five original particles and uses one to three joins. For a connected history of four contacts on five originals every contact joins two independent components. Its value is independent of displacement, so signed differences vanish. In a disconnected term one component must already support a contrast. The first possible one needs five operations and at most three originals. At most one extra contact on a separate pair remains. This last **three plus two** contribution matters. It was missing in an earlier calculation. Two plus two can matter as well. Disconnected terms factor because operations on separate components commute and all interleavings are included. The reference substitution preserves the number of initial lights and heavies in each subset.
4. Thus each contrast multiplied by n³ has degree at most two in n and total degree at most five in i,a,b,c. Each subset type contributes a product of binomial coefficients in the four counts. This proves degree bounds before interpolation. Evaluate every multiset through size five at n=5,6,7. Subtract the proper-subset terms, in increasing size, to obtain the unique coefficients in that binomial basis. Empty and singleton contrasts vanish.
5. Substitute each line using H,a,c as variables and b=H−c. Degree in n is now at most seven, so eight distinct n suffice. At each n the 56 nonnegative triples with H+a+c≤5 determine a polynomial of total degree ≤5 by the same triangular binomial basis. Some evaluations use formally negative counts after substitution. These are polynomial evaluations only. Compare all 896 nodes exactly, checking that the three-contact coefficient vanishes for these observables and the four-contact one is as displayed. The factor 64 in the code undoes six doubled generator rates. The control separately enumerates literal positions and all transitions on selected packets.

This classifies ideal observability in a deliberately specified stochastic model. Derivatives of order six can be much too small to recover from practical samples. The proof does not select this motion as a law of nature.
