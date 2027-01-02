# Replace the whole curve by a finite set of times

Experimental · [Four-light measurements](RING_FOUR_SIGNATURES.md) · [Five-light recovery](RING_ORDERED_STACK.md) · [Verifier](ring_finite_grid.py) · [Control](ring_finite_grid_check.py)

Take at most m lights on n sites, with common known hop and contact rates α and κ. Every contact replaces two lights by one. Within this model all the one-survivor derivatives used for reconstruction can instead be obtained from the exact probabilities at the same **finite grid** of times, whatever the finite table and heading retention.

Take times 0, τ, 2τ, …, (D−1)τ with 0 < τ < π/(mα), where

    D = 1 + Σ from k=2 to m of (floor(k/2)+1) n^(k−1).

For four sites and four particles this gives 233 times including zero. Five particles on four sites give 1,001 times. On five sites the five-particle bound is 2,311. These are sufficient counts per preparation, without a claim of minimality, numerical stability or sample efficiency.

## A common differential equation

Before the next contact, label the k slots in a fixed order. Record directions explicitly, and subtract the position of slot one from all others. Hops at fixed directions and killing at rate κ times the number of co-located pairs define a matrix Q on n^(k−1) relative positions. This block is independent of the light labels. By exchanging slots and reflecting the ring we need only one representative Qₖⱼ per count j = 0,…,floor(k/2) of negative signs. The changes of reference slot are permutations of the relative states.

The full generator is block triangular since reactions only lower k. Collapse one survivor into a single absorbing state. A polynomial annihilating this generator is

    L(z) = z ∏ over k,j det(zI−Qₖⱼ).

Within any fixed k, the corresponding factors annihilate every copy of the diagonal blocks by Cayley–Hamilton. Applied to a row distribution supported on at most k particles, they leave support only below k. Proceed down through the levels and finish with the absorbing factor. This proves the claim even for repeated eigenvalues and arbitrary transitions between levels. Every one-survivor curve P therefore solves L(d/dt)P = 0.

## No aliasing on this grid

Each eigenvalue has imaginary part of magnitude at most mα, by the off-diagonal hop row sums and real diagonal. The step restriction ensures distinct roots λ have distinct exponentials exp(λτ). A root of multiplicity h contributes the functions tʲ exp(λt) for 0 ≤ j < h. Their grid values form an invertible confluent Vandermonde system. Equivalently each sampled sequence satisfies a common order-D recurrence with roots exp(λτ) and their multiplicities. Zero initial D values force all subsequent ones to vanish. The generating functions of the separate polynomial-exponential sequences have distinct poles and descending pole orders, so all coefficients must then vanish.

Thus the grid determines the curve and its derivatives in exact arithmetic. The check constructs the polynomial for a four-site example and tests its recurrence against signed generator powers obtained from absolute labelled paths. A small determinant or high order can make this inversion unsuitable for empirical data. The [launch cost comparison](RING_RULE_PRICE.md) illustrates why the distinction matters.
