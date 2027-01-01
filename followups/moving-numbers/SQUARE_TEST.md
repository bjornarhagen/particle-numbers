# Each species can nominate its own value by squaring

Experimental · [Bath ambiguity](FINDING_WEIGHTS.md) · [Integer interval test](square_test.py) · [Cross-check](square_compare.py)

**For any finite nonnegative table, the squares alone determine at most one strictly positive arithmetic reading.** There is no need for mixing, associativity, commutativity or a supplied numerical weight. Every other product is a test on data left out of this fit.

## The fixed point

If any species has zero square, strict positivity is impossible. Otherwise apply the following operation simultaneously to all species. Start with any positive weights.

    next(i) = √(sum over j of the number of j particles in ii times weight(j)).

If two sets of weights differ by factors between 1/K and K, so do their nonnegative sums. The square root shrinks that range to factors between 1/√K and √K. Thus in log coordinates this contracts maximum distance by 1/2 on a complete space. The contraction principle gives a unique fixed point and convergence from every start. A supplied identity then weighs one. This reasoning is a simple case of order-preserving maps in [nonlinear Perron–Frobenius theory](https://www.kent.ac.uk/smsas/personal/bl81/11.pdf#page=3).

Any positive reading must be this fixed point. It works if and only if all mixed products agree. Even one altered mixed output can invalidate it. Computing the candidate this way uses a square root and weighted sums. This is an analysis tool, not a claim that the particles perform the fit.

## Stability and a sharp control

For a trial positive reading let the error of a product be the absolute log of the measured output weight divided by the product of the two input weights. Zero outputs preclude finite error. If all errors are at most ε, then one iteration moves the log weights at most ε/2, so the trial is within ε of the square solution by summing a geometric series. Each mixed error at that solution is at most 4ε. The numerator moves by at most ε in log units, and each denominator factor by at most ε.

The factor four is attained. Use I,A,B,C with unit I. Put AA=A/q, BB=B/q, CC=qC and AB=qC, where q>1. Set the other nonunit products to I. All weights one give maximum error log q. The square solution is (1,1/q,1/q,q), so the mixed AB ratio is q⁴. This example permits fractional yields.

## Second exact enumeration

| Coefficient cap | All positive successes before mixing | Of these, mixing |
| ---: | ---: | ---: |
| 1 | 133 | 18 |
| 2 | 1,732 | 439 |

The square test and the [earlier independent criterion](DROP_ASSOCIATIVITY.md) give identical sets of labeled mixing tables. Here is why the finite interval check can certify equalities.

Call the two weights x,y. Nonzero integer squares at cap two put both in [1,6] by comparing the smallest and largest weights with their squares, including I. Iterate the interval endpoints with outward integer square roots. For a mixed output uI+vA+wB bound the residual xy−u−vx−wy.

Multiplication by x or y on the column (1,x,y,xy) can be written as an integer matrix M or N using the two square equations. For example if x²=a+bx+cy then x²y=ay+bxy+cy². Every absolute row sum is at most 16 since a,b,c≤2 and the sum of the coefficients for y² is at most six. Thus MN−uId−vM−wN has row norm at most 322 and has the residual as an eigenvalue. Every nonzero eigenvalue has magnitude at least 322⁻³. Indeed the product of all nonzero eigenvalues with multiplicities is a nonzero integer up to sign by the characteristic polynomial, and each has magnitude at most 322. Linear independence of the four entries is unnecessary.

The program requires the final residual interval to be narrower than that separation before accepting an interval containing zero. This is a proof with a finite integer computation. It covers strictly positive weights. Outside the mixing family, a nonnegative reading with zeros is a separate question.
