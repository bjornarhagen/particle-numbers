# How much of the receipt code survives a relabeled particle?

Experimental theorem · [Original capacity](ORDER_CAPACITY.md) · [Single changes](PREPARE_LENGTH.md) · [Verifier](noisy_receipt.py) · [Control](clipped_splits.py)

**With one possible A/B substitution, lengths five through eight still fit if the receiver only needs to know that the packet is complete. To detect a damaged word the maximum length drops to seven. To correct it the maximum drops to six.**

Return to the six-weight writer. Keep every word at lengths m through L with the three scalar readings unchanged. Write Tₘ for the shortest A+B count and W=2^(L+1)−2^m for the number of words. Allow arbitrary delays, any number of losses, and at most e changes A to B or B to A before delivery. No insertions. The receiver must never announce completion on a proper subpacket.

| Required on complete packets | Exact condition |
| --- | --- |
| Recognize clean words and detect any net change | (e+1)(W−1) ≤ Tₘ |
| Correct the word despite changes | (2e+1)(W−1) ≤ Tₘ |
| Confirm receipt despite changes, keep clean words distinct | W−1+2e(L−m) ≤ Tₘ |

Here detection means withholding a valid word on damage. A damaged packet may remain pending. Opposite changes that cancel are unobservable.

## Why these costs are sharp

For messages (a,s−a) and (b,t−b) with s≤t, I and C already fit from shorter to longer. The shorter can occur inside the longer after up to d changes on the short side and e on the long exactly when

    max(a−b, s−a−t+b) ≤ d+e.

If the shorter has a surplus in one coordinate, each change can close at most one unit. Conversely split this gap between moving the surplus down and raising the longer coordinate. The available stock suffices because t≥s. With no positive gap it already fits. For equal totals this is exactly overlap of two received intervals. The control explicitly clips both intervals at zero and their physical maxima.

Thus use spacing g=d+e+1, with d=0 for accepting only clean words and d=e for correction. In order of increasing A counts, B must strictly decrease. The shorter message has the smaller of the two coordinate gaps in its surplus direction. Consequently both gaps must be at least g. Count gaps on either side of a shortest word to obtain Tₘ≥g(W−1). Achieve this by setting

    A = g (2^(L+1) − 2^(n+1) + z),      B = Tₙ−A

for word index z at length n. At a candidate full size check I,C and A+B, then allow a distance at most d from the intended A count.

For receipt alone, equal-length neighbors need spacing one. Each change of length still costs 2e extra positions. At least L−m transitions occur. Put each length in one contiguous block in decreasing order and leave 2e unused positions between blocks. This attains the last bound. A clean code that is good for detecting losses need not be good for recognizing a word under substitution.
