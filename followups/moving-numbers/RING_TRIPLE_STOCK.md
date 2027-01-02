# One preparation with two identical heavy references

Experimental theorem in the [fair-heading model](RING_MEMORY.md) · [Two probes](RING_PROBES.md) · [Verifier](ring_triple_stock.py) · [Control](ring_stock_minimum.py)

**Make three copies of X. Add two B particles.** Independently launch this whole packet at uniform sites. Observe its initial weight W, the first and fifth derivatives of the no-loss probability S, and the fifth derivative of J=mean weight minus S. Use known hop and reaction rates and perfect retention. These ideal data determine all four input counts.

Among **one fixed preparation kX plus fixed stock**, with these readings and unrestricted packet sizes, at least three copies and added weight at least four are necessary to recover absolute species counts. Both minima hold at once here. The result concerns the number of input copies per preparation. Each derivative still describes a distribution across many fresh preparations.

## Decoding

Capital letters refer to prepared totals. From −nS₁/κ=L(W−1)/2 and W=L+2H obtain L,H. Subtract the expected derivatives for L copies of I and H copies of B, computed from the known model. The baseline can for instance be evaluated by the finite generator. Divide the remaining fifth derivatives by D=α²κ³/n². Calling the prepared A count a and the heavy counts b,c, the [formulas](RING_MEMORY.md) with g=L+H−2 are

    s = −bcg/2
    4j = a[(a−1)g + H(L−4H+3)].

Only an empty input has g=0 here. Otherwise b+c=H and bc determine the two heavy counts up to exchange. The one equal to 2 modulo 3 is b. For two **distinct** candidate A counts a,a′ to tie requires

    (a+a′−1+H)g = 5H(H−1).

The left side is zero modulo 3 and the right side is 10 modulo 3. Thus there is exactly one admissible root for a. The program uses integer square roots, then removes the stock and divides by three.

More generally kX+2B works for k≥3 unless k divides 10. At k=5 and 10 there are real ties. Original light and heavy totals and the two A choices are (31,11,0 or 4) and (17,9,0 or 7) respectively. Another option, kX+I+A+B, works for every k≥3. Here the left side is 2 modulo k and the right is zero.

## Why lower costs fail for these readings

If the fixed heavy stock counts agree modulo k, choose two distinct sufficiently large prepared heavy counts of that residue and interchange them. This preserves all the data. That rules out k=1. For k=2 the only remaining case has odd H. Choose H arbitrarily large and odd with L=(3H−1)/2 of the required stock parity. Write a₀ for the A stock. Both prepared counts a₀ and H+1−a₀ are feasible and satisfy the tie equation. This rules out doubling for any stock.

For added weight below four, stock with zero heavies leaves reflection ambiguous. Up to exchanging B with C the remaining stocks are listed below. Use only B for the original heavies. The two original A counts are zero and s. Direct substitution gives equal j for all k≥2, with 0<s≤l. The remaining readings agree by construction.

| Stock | Original lights l | Original heavies h | s |
| --- | ---: | ---: | ---: |
| B | 12k²+2k−6 | 6k²−5k−1 | 4k²−10k+6 |
| I+B | 4k²−5k+5 | k² | k |
| A+B | 3 | 2 | 2 |

The control checks these families through k=10,000. Nothing here excludes cheaper recovery with different derivatives, more than one preparation, or an answer that identifies B and C only up to a common exchange.
