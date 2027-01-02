# When is ordinary count the only nonnegative real reading?

Experimental proof · [One arithmetic example](RING_FIXED_VIEW.md) · [Verifier](ring_unique_count.py) · [Control](ring_unique_count_check.py)

Here is a test that works beyond the examples. Take any finite commutative associative multiplication table with an identity E, one output per pair and arbitrary output probabilities. Extend the product bilinearly to mixtures. A reading assigns a nonnegative real value to each name, extends linearly, sends E to one and respects multiplication in expectation.

**Count is the only such reading exactly when every name has at least one partner with a positive chance of producing E.** Different names can use different partners. The chances can be arbitrarily small. The statement uses no motion, clock, chosen direction or geometry.

## Why the return condition forces count

Write cᵢ for a reading of name i. If M is the largest value, multiplying a maximizing name by itself gives M² as an average bounded by M. Since c_E = 1 we have M = 1. If each name can help produce E, no cᵢ can vanish. Otherwise its product with such a partner would read zero and include a positive contribution from E. Now the smallest value m > 0 satisfies m² ≥ m by the same averaging argument. Hence every value is one.

This direction needs neither associativity nor commutativity if the stated partners exist. It also shows that **strictly positive** readings are always unique in a finite one-output model. The possible ambiguity concerns readings that allow some names to count as zero.

## Why a missing return allows another reading

Let R contain every name that can produce E with some partner. It contains E. Suppose x lies outside R. If xy could yield z in R with positive probability, choose a partner t returning z to E. Then (xy)t could yield E, and by associativity x(yt) could too. At least one outcome of yt would be a returning partner for x, a contradiction.

Thus the discarded names span an ideal. Work on the surviving basis R and let Lᵢ multiply by i, dropping discarded outputs. These matrices are nonnegative and commute. The sum A of all Lᵢ has every entry positive. Indeed, to go from x in R to any z in R, first multiply by a returning partner, then by z. Regroup the two multipliers into a single mixture. At least one term in that mixture realizes the transition.

By the [Perron theorem for a positive matrix](https://web.stanford.edu/class/msande310/lecture03.pdf), A has a strictly positive vector v for its largest eigenvalue, with a one-dimensional eigenspace. Commutation implies Lᵢv = cᵢv with cᵢ ≥ 0. Multiplication by E is identity. The equations LᵢLⱼ = Σₖ Tᵢⱼ(k)Lₖ make c a multiplicative reading. It vanishes on the discarded names and is therefore different from count whenever any name is discarded.

## A fractional example

Use E, a and Z with Z absorbing. Let aa yield E with probability 1/4 and Z otherwise. In addition to count, E → 1, a → 1/2, Z → 0 works since (1/2)² = 1/4. Other choices of return probability p > 0 give √p at a. The fraction comes from the supplied rule.

The control enumerates all 94 deterministic commutative associative tables on four named inputs with fixed unit. Exactly four have unique count. The scan of zero-one readings is exhaustive there because the powers of a name must repeat, forcing each nonnegative scalar value to be zero or one.

Count already respects pooling and the one-output rule. This criterion explains its uniqueness within a stated class. It does not derive the particle rules themselves from observation.
