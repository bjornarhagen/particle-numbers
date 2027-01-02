# How many static settings settle the slope?

Experimental · [Two-state model](OPTICAL_RESPONSE.md) · [Verifier](optical_limits.py) · [Control](optical_limits_check.py)

The cubic law h = u+βu²(1−u) follows from a degree-three bound and the conditions h(0)=0, h′(0)=1 and h(1)=1. One signed interior reading fixes β. A gap alone can lose the sign. At u = 1/2, β = 2 and −10 give opposite h values and identical gaps.

## Remove the degree bound

For any finite list of extra settings a distinct from one, choose s = ±1 and put

    t = 2su(1−u) ∏ₐ ((u−a)/(1−a))²
    h = u(1+t+t²).

Both polynomials agree with h = u at every chosen setting and at both endpoints. Their derivatives also agree at zero and every extra setting because of the squared factors. At one their slopes are 1−2s, giving −1 and 3. Both are positive in value for u > 0 since 1+t+t² ≥ 3/4.

Even perfect static matrices at finitely many settings leave this ambiguity if arbitrarily high degree is allowed. Adaptive sampling with a finite stopping point on h(u) = u faces the same example. Use the actual queried settings to construct the pair and the answers along that run stay identical.

## What quantitative smoothness buys

If a response has absolute second derivative bounded by M in the interval sampled around one, its centered difference with step δ and reading errors bounded by ε estimates the slope within

    Mδ/2 + ε/δ.

Integrate the first derivative on both sides to bound the first term. The second comes from subtracting two uncertain readings. A magnitude above this bound certifies the sign. For positive M and ε the bound is smallest at δ = √(2ε/M) if that step is available. The curvature bound must come from an independent assumption or test.
