# Recovering a slope at logarithmic speed

Experimental · [Identifiability](GAUSSIAN_STOCK.md) · [Difficult pair](GAUSSIAN_COST.md) · [Estimator](tail_reading.py) · [Score checks](gaussian_score.py)

**The worst expected absolute error for the Gaussian stock falls like 1/log N.** One can do better than reading only the most extreme point. The estimator here needs the height limit, a sample size and a numerical minimization. This is a measure of the information available in the cloud. It does not give an automatic arithmetic gate.

Use independent observations from u=X+S, v=Y+bu, with X standard normal independent of arbitrary (S,Y), |S|≤R, |Y|≤M. Fix positive R,M. No prior bound on b is used. For t>0 choose the unique minimizer over real c of

    Σ cosh(t(vᵢ−cuᵢ)).

The objective is coercive and strictly convex almost surely. Its derivative is −t times the sum of scores uᵢ sinh(t(vᵢ−cuᵢ)). The implementation bisects using a common positive rescaling to avoid overflow. Theory uses the exact minimizer.

## A finite guarantee

Pick a>R. Test the score g at c=b−σa/t, σ=±1. Write A=tY+σaS. Gaussian integration conditional on S,Y gives

    σ E(g | S,Y) = exp(a²/2) [a cosh A + σ S sinh A]
                 ≥ exp(a²/2)(a−R) cosh A,
    E(g² | S,Y) ≤ exp(2a²+tM+aR) [1+(R+2a)²] cosh A.

For the second bound use sinh² x ≤ cosh(2x)/2, the Gaussian identity E (X+S)² exp(±2aX)=exp(2a²)[1+(S±2a)²] and cosh(2A)≤2 exp(|A|) cosh A. Apply Chebyshev's inequality to each endpoint and use E cosh A≥1. By monotonicity of the score the probability of an error greater than a/t is at most

    2 exp(a²+aR+tM) [1+(R+2a)²] / [N(a−R)²].

For R=M=1 and a trillion observations the schedule below gives a radius about 0.1343 and failure bound 0.000296. The bound can exceed one at smaller sizes.

## Expected error, including rare mistakes

Let L=log N and take t=(L−6 log L)/M, a=R+1/L for sufficiently large N. The probability bound is O(L⁻⁴). At the minimum the objective is at most N exp(tM), its upper bound at the truth. With U=max |uᵢ| the error is therefore at most

    [2M + log(2N)/t] / U.

At the maximizing point this follows from cosh x≥exp(|x|)/2. The same argument puts the estimate within (M+log(2N)/t)/U of that point's v/u. For 0<x<1, P(U≤x)≤(√(2/π)x)ᴺ by the normal density bound. Integrating the tail gives uniformly bounded E(1/U²) for N≥3. Cauchy–Schwarz bounds the exceptional contribution to expected error by O(L⁻²). Thus

    limsup (log N) × worst expected error ≤ RM.

The [simple lower construction](GAUSSIAN_COST.md) already proves the order and half this constant. This argument concerns fixed R and M with N growing. In finite tests at N=2,048 the code uses a different positive choice t=(log N)/2 at unit limits. Ordinary regression, the extreme point and this score each have favorable cases. No finite simulation establishes a worst-case rate.
