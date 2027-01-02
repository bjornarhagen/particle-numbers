# Same spectrum, opposite responses

Experimental · Synthetic two-state model · [Verifier](optical_response.py) · [Control](optical_response_check.py)

Can a static measurement tell us how a level spacing changes? This keeps a question from the earlier atomic comparisons while removing the need for observed atomic data. Consider a dimensionless real symmetric matrix with diagonal entries 1 and −1 and equal off-diagonal entries h.

    h(u) = u + βu²(1−u)
    D² = 4(1+h²)

The eigenvalues are ±√(1+h²), separated by D. At β = 0 and β = 2 the matrices agree at u = 1. Every static measurement of this matrix there agrees. They also agree through first order at zero. Yet the derivative of D² at one is 8(1−β), giving **+8 and −8**. The control differentiates the degree-six interpolant independently.

## A measurement that separates the two candidates

Aim for u = 3/4. Allow any actual setting from 7/10 to 4/5. At β = 0 the largest gap is below 13/5. At β = 2 the derivative of h is 1+4u−6u², positive throughout this interval. Its smallest h is 497/500, so the gap exceeds 14/5.

Even with an additive gap error of at most 1/10, a reading above 27/10 identifies β = 2 and a reading below it identifies β = 0. These are designed tolerances for the two candidates. The model establishes no physical variation of a constant.
