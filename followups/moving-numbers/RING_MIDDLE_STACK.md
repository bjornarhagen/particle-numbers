# A different recovery route when returns to the unit fail

Experimental · [Donor probabilities](RING_FOUR_SIGNATURES.md) · [Unit-return inversion](RING_UNIT_RETURN.md) · [Verifier](ring_middle_stack.py) · [Control](ring_middle_stack_check.py)

For each type u, list the probabilities d(u,z) of donating its heading when it meets each known type z. **If these lists are distinct for r types, at most r+2 lights per launch suffice to identify every entry of the unordered table.** This uses a known identity E, positive common retention, controlled placements and exact time laws, as in the earlier stack tests. Neither associativity nor an invertible unit-return matrix is necessary.

The example in the verifier has four labels and a unit-return matrix of rank one. A single chosen middle label works there. The general argument can need many different middle stacks. The bound concerns the largest launch, without a bound on sample complexity.

## What crosses the middle?

Use three consecutive sites. Take the first possible derivative of the probability of ending with one light, with two hops and all required joins. Divide by the rate factors α²κ^(number of joins) and multiply by four. Call this reading L. The constant part is the count of shortest histories, obtained with p = 0. Only histories crossing the middle can add a heading correction.

Let B be a stack of k individually indexed particles at the middle. For any nonempty block A of these particles let Z_A be its product under a uniformly chosen ranked list of pair mergers and the given output law. Define

    φ_A(u) = E d(u,Z_A).

A lineage starting as u keeps its heading through the middle only by successively donating it. Whenever it donates, the output label is still u. The partners it meets form an ordered partition A₁,…,Aⱼ of B. For that partition its extra term is the product of the φ values.

For an initial crossing stack of size m define Hₘ = ∏ binom(i,2) for i from 2 to m. Each ordered partition carries the following count, with bᵢ = |Aᵢ| and sᵢ = b₁+…+bᵢ.

    Hₘ ∏ᵢ H_{bᵢ} binom(m+sᵢ−1, bᵢ−1).

The first stack has Hₘ internal merger sequences and then hops. Each new middle block has H_{bᵢ} sequences. Its bᵢ−1 internal mergers can be inserted anywhere among the m+sᵢ₋₁ earlier operations before appending its meeting with the crossing particle. This count is independent of which internal sequences were used. The last hop and final contact with a singleton are fixed. The control counts individual histories through six middle particles.

## First measure φ

Use [u][B][u]. Subtract the constant part from L and divide by two since the two crossing directions agree. Only the one-block term involves φ_B(u). All others use smaller blocks. Its coefficient is positive, so induction on k recovers each vector φ_B. Singletons give the original donation columns.

## Then measure moments

Compare [xy][B][E] with [EE][B][E]. Only the crossing to the right changes the correction. The first stack merges before moving, so this measures the difference between the means of the known crossing function at U drawn from Txy and at the known reference E. Add back the reference.

The singleton partitions contribute k! times the mean of the product of the k donation columns evaluated at U. All other partitions use fewer factors. Each known φ_A lies in the linear span of the donation columns since it is a mixture of them. To subtract these terms, solve for **any** representation in that span from the measured vectors and use the already recovered lower moments. Start with total mass one. This gives all joint moments of the donation columns through degree k, including repeats.

When the r rows are distinct, choose a linear combination of columns taking r distinct values on them. The forbidden coefficients lie in finitely many proper hyperplanes. The moments through degree r−1 then give an invertible Vandermonde system for the r output masses. The largest stack test uses 2+(r−1)+1 lights. For duplicate rows the same method gives their combined masses. It does not establish that every possible weight experiment must merge those rows.
