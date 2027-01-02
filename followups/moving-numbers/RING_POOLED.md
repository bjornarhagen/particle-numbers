# One joint preparation can cost exponentially many copies

Experimental · [No added stock](RING_NO_STOCK.md) · [Arithmetic criterion](RELATIVE_ARITHMETIC.md) · [Verifier](ring_pooled.py) · [Control](ring_pooled_check.py)

First reconstruct each packet separately up to B/C exchange. We know the magnitudes of their heavy imbalances. Ignore zeros, sort the remaining r≥3 magnitudes d₁≤…≤dᵣ and keep track of their input names. Can **one** additional mixture recover all the relative signs?

Yes. Take these multiplicities in that order.

    1, 2, 4, …, 2^(r−2), 2^(r−1)−1.

For three inputs use 1,2,3. For four use 1,2,4,7. The fifth survival contrast of the combined packet determines the absolute value of the signed sum of the weighted magnitudes. There is enough material for the prepared size to exceed two. Only this merged packet is measured, with independent uniform starting sites and no labels attached to its sources.

## Why it works

Each weighted magnitude before the last strictly exceeds the sum of all previous terms. The last is at least the preceding sum. Thus all subset sums are distinct except possibly the last term alone versus the set of all its predecessors. Those subsets are complements. The absolute signed sum identifies the positive subset up to complement, exactly the unavoidable global exchange.

With unit magnitudes, T total copies yield an absolute imbalance of the same parity as T with at most floor(T/2)+1 possible values. Take singleton heavies to see why no other measurement of this merged unlabeled packet can help. For fixed T the absolute imbalance specifies the entire packet up to exchange. There are 2^(r−1) distinct sign patterns modulo exchange. Thus at least **2ʳ−2 copies** are necessary in the worst case, matching the construction.

| Imbalanced inputs | One mixture, worst-case copies | Pairwise comparisons of singletons, total copies |
| ---: | ---: | ---: |
| 3 | 6 | 6 |
| 4 | 14 | 9 |
| 8 | 254 | 21 |

The comparison counts copies for one instance of each additional preparation after individual readings. Estimating the response of each preparation requires repetitions. With r=2 the separate [two-packet analysis](RING_NO_STOCK.md) applies. For r≤1 no comparison is needed. This is a trade between the number of experimental setups and material, without a computational speedup claim.
