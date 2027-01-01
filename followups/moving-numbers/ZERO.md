# How much room does multiplying by zero need?

Experimental · [Rotations](POLARIZATION.md) · [Rank checks](zero_span.py) · [Small exhaustive check](permutations.py) · [Nonlinear comparison](ZERO_TEST.md)

**For an exact linear answer after N independently supplied zero-or-one multiplications, a reversible linear state needs at least N+1 real coordinates.** The fresh directions in the rotation example attain that dimension. The bound counts the moving state. It leaves out controllers, the stored input program, and the space occupied by the fields themselves.

## Scope

Start with one nonzero vector. Each symbol applies an invertible linear map to the same finite-dimensional state. The map may depend on the time and the new symbol. It has no separate access to earlier symbols. A fixed final linear functional must give zero for every word containing zero and a nonzero value on the word of all ones. This is weaker than requiring an exact answer after each step. It also covers a ratio of two fixed linear measurements when the denominator is always nonzero, by using the numerator.

## Proof

Let Vⱼ be the span of all reachable states after j symbols. Then dim V₀=1. Consider the final test with the suffix after step j fixed to all ones. Composing those fixed linear maps with the final reader gives a linear functional on states at step j.

Applying the map selected by symbol 0 at step j sends the entire previous span into the kernel of this functional. Its image has dimension dim Vⱼ₋₁. The all-ones prefix at step j lies outside that kernel because appending the same suffix gives a nonzero final answer. Thus dim Vⱼ≥dim Vⱼ₋₁+1. Induction gives the result.

For equality, begin on axis zero and use a quarter turn into fresh axis j for symbol 0 at time j. Symbol 1 does nothing. A first zero sends the whole amplitude into that axis, and the later operations leave it there. The final first component is exactly the product. The vector retains the time of the first zero. It need not encode every prefix uniquely since the sequence of operations is an external input.

## Why the restriction on the observer matters

Using a final comparison instead of a linear functional, a two-dimensional rotation can distinguish “no zero” from one through N zeros. See the [circular test](ZERO_TEST.md). A dissipative update could erase the old state directly. The argument does not apply to those cases, to general nonlinear evolution, to a history-dependent controller or to an allowed approximation. The lower bound is on dimension in this specified reversible model. It is not an information-theoretic bit bound.
