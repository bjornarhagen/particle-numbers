# 272 · Two directions make a list. A third can settle it

Every nonzero spin admits a three-setting procedure that identifies **every pure state** up to overall phase in the exact probability model. Fix the first two directions in advance. Choose the third after seeing their distributions. Only the probability of its highest outcome is needed. Two directions can leave even orthogonal states indistinguishable.

At spin two this also settles winding and zeros on any target circle. With three **fixed** directions, even a yes or no answer about a turn on one specified regular circle can be impossible by [261](../261-outcomes/), [264](../264-offaxis/) and [265](../265-coplanar/). This says nothing about replacing a distribution with a mean.

## How to choose

Write m=2s and n=m+1. The [proof](PLAN.md) works for integer and half-integer spin.

1. Choose the pole. Tilt the second axis through 2 arctan t. One guaranteed but often impractically small choice is t=1/(1+n! 2^{mn}). Any tilt whose transition matrix has no zero square minor also works.
2. Form the list of compatible rays from both distributions. Even when some probabilities vanish there are at most r=binom(2n−2,n−1). This bound need not be tight. For **any** two orthonormal bases, the condition on the minors is necessary and sufficient for a finite list on every input. A zero minor supplies two states with disjoint supports in both bases, hiding their relative phase.
3. In the coherent coordinates of the plan try z=u+i u^{m+1} in order, for positive integers u. Choose the first whose highest-outcome probabilities are all different on the list. At most 1+2m(m+1) binom(r,2) trials on paper suffice. Only the chosen axis requires new measurements.

The proof gives an enumeration in principle and a compactness guarantee for approximate recovery at fixed accuracy. We have no practical conditioning estimate here. Enumerating candidates can be expensive. Arbitrarily small probability errors can matter for winding near a node.

## What survived the tests

All 4,698 polynomial minors through spin three passed the leading-order and coefficient bounds. The exploratory shortcut **t=1/2 failed twice**. These counts include the full determinant and exclude the empty minor.

| m | Minors | Zero at t=1 | Zero at t=1/2 |
|---:|---:|---:|---:|
| 1 | 5 | 0 | 0 |
| 2 | 19 | 2 | 0 |
| 3 | 69 | 8 | 0 |
| 4 | 251 | 40 | 0 |
| 5 | 923 | 136 | 4 |
| 6 | 3,431 | 726 | 32 |

Here is an explanation identified **after** scoring. In the monomial matrix B(t), at m=5 the single entry in row 1 and column 1 is 1−4t². At m=6 even nonzero entries can hide a dependence. The submatrix on rows 0,2 and columns 0,3 is

    [   1           −t³                ]
    [ 15t²     −3t+9t³−3t⁵           ].

Its determinant is −3t(1+t²)(1−4t²). Both examples give continuous ambiguity at t=1/2. Diagonal normalization cannot remove either zero.

At spin one the constructed list had exactly four rays at t=1/2. The candidate z=i left a pair tied. The menu choice z=1+i separated all four. At m≥4 the two-slot example using slots 0 and 4 defeats the first menu point. The second separates that pair. The full coherent span and degree n product checks all passed.

## Context and verification

[Amiet and Weigert](https://arxiv.org/abs/quant-ph/9809018) address generic recovery with three spin directions. Their [coherent measurement construction](https://arxiv.org/abs/quant-ph/9904036) also uses a finite list and an extra test. The [Sun et al. preprint](https://arxiv.org/abs/1802.00140) proposing an adaptive binary test was withdrawn over proof issues. Our proof stands independently. [Haagerup's section 5](https://arxiv.org/pdf/0803.2629#page=14) gives the related binomial multiplicity for a complex product map in prime Fourier dimension. We make no novelty claim.

Run `python -B check.py --details` here. The generator expands polynomial determinants. The checker uses the exterior differential equation. It verifies the sampled coherent rank by polynomial restriction, reducing the coefficient matrix modulo 17 with i mapped to 4. A full-rank minor there is nonzero over the complex numbers. Evaluating on more distinct integers than the degree preserves that rank.

In [minors.csv](minors.csv) the row and column masks have bit j for zero-based index j. The order and leading coefficient are at zero and the norm sums the absolute coefficients. The last two columns are the value at 1 and 2^{m·size} times the value at 1/2. [controls.csv](controls.csv) keeps the two misses. The slot tests report the first separating menu index.
