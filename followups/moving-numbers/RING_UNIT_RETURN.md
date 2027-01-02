# When two copies of the unit can reveal the table

Experimental · [Four-light readings](RING_FOUR_SIGNATURES.md) · [A failure of identification](RING_HIDDEN_FAMILY.md) · [Verifier](ring_unit_return.py) · [Control](ring_unit_return_check.py)

For a commutative associative stochastic light table with a known unit E, write Gxy for the chance that x times y returns E. **If G is invertible, at most five particles in a launch suffice to recover the entire table**, with arbitrarily many known labels available for different preparations. Assume known common positive rates, independent fair initial headings, common positive retention p and exact terminal weight laws.

## A stack and two spectators

Put m known lights in a stack at site 0 and one E at each of sites 1,2, on a ring of at least four sites. Use m = 1,2,3. For the probability of reaching weight one, take its derivative of order m+3 at zero and subtract the value with the stack replaced by m copies of E. Let Δ be this difference. Then

    4Δ/(Hₘ α² κ^(m+1)) = (p/2) × (1 − Pr(stack product is E)),
    H₁ = 1, H₂ = 1, H₃ = 3.

At this first possible order there are two hops and m+1 joins. Histories ending at the middle have one step from each side. Those ending at the left transport only unit labels before the final arrival. Neither depends on stack labels. Ending on the right requires the entire stack to merge before moving. There are Hₘ = ∏ binom(k,2) merger sequences for k from m down to two. The output U has the same distribution for every sequence by associativity and commutativity. Its heading is fair because nothing has moved. The first hop must go right. After merging with E, the second hop goes right with probability (1+d(U,E))/2. Subtracting the all-unit experiment gives the formula.

## Recovering the product

A single known non-unit in the stack calibrates p. Two inputs recover G. Three give Cxyz, the probability that (xy)z returns E. For every x,y,

    Cxyz = Σᵤ Txy(u) Guz.

Invert this linear system to obtain the row Txy. The verifier recovers a stochastic example with G diagonal (1, 1/2, 1/6). The control also uses a deterministic four-label table. The unknown named table need never be supplied to the inversion beyond the returned measurements.

Algebraically G is the matrix of the bilinear form obtained by taking the E coefficient of a product. The role of a nondegenerate associative form is familiar from [Farnsteiner's notes on Frobenius algebras](https://www.math.uni-kiel.de/algebra/de/farnsteiner/teaching/material-lehre/frobeniusalgebra). Here it is this **particular** form that must be invertible for the argument. The two X rows coincide in the [five-type example](RING_HIDDEN_FAMILY.md). Singularity alone does not prove that an experiment must fail.

Five counts particles per launch. The number of chosen stacks grows with the alphabet, and estimating high derivatives can have a large cost.
