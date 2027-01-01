# A staircase in the cost of reading a hidden slope

Experimental proof · [Width argument](WIDTH_TEST.md) · [Matching examples](MATCHING_PAIRS.md) · [Exact inverses](cloud_rates.py) · [Polynomial check](rate_polynomials.py)

**For a sum of three identical continuous uniform steps, halving the asymptotic error term costs factors of 4, 64 or 1,024 in independent samples, depending on the allowed drift.** The full distribution remains informative through all three ranges. The exponents measure different degrees of stability.

Use u=X+S, v=Y+bu, with stock X independent of the disturbance, |S|≤R and E|v|≤M for a fixed M>0. Write X as a sum of n independent copies of a centered Z with support endpoints −1 and 1. Assume every complex zero of P₀(z)=E exp(zZ) is simple. The uniform interval and the balanced two-point step both qualify. For R<n put

    k=floor(R)+1,     p=2k−1.

Then the worst expected absolute error of the best estimator from N independent observations has order N^(−1/(2p)). In total variation distance τ the worst difference of compatible slopes has order τ^(1/p) for small τ. The [lower bounds](MATCHING_PAIRS.md) use heights with all moments finite, with no fixed cap. For R≥n the [duplicate construction](WIDTH_TEST.md) gives ambiguity even at exact equality of the laws. Rescale both slopes and heights there to meet M.

| Example n=3 | Error in N | Degree p |
| --- | --- | ---: |
| 0≤R<1 | N^(−1/2) | 1 |
| 1≤R<2 | N^(−1/6) | 3 |
| 2≤R<3 | N^(−1/10) | 5 |

## Bounded observations

Let κ=minₓ E|X−x|>0. Conditioning on S,Y gives |b|≤M/κ. Apply the [width argument](WIDTH_TEST.md) to a sum of **k** steps, whose transform is P₀ᵏ. It gives finitely many zeros ζ of P₀ such that at least one derivative of Q(z)=E exp(zS) of order below k at a selected zero has magnitude uniformly bounded below. For candidate |a|≤M/κ and fixed small t>0 take the maximum Δ(a) of the absolute means

    D(ζ,s,a)=E [u^(n−s) exp(ζu+it(v−au))] / (n−s)!,   1≤s≤k.

These means vanish at a=b. All test functions are bounded because u is bounded.

## Separation of wrong answers

Set d=it(b−a) and write P₀(ζ+w)ⁿ=wⁿ B(w) locally with B(0)≠0. The measured transform at ζ+z factors as

    Fₐ(ζ+z)=(z+d)ⁿ C(z),
    C(z)=B(z+d) E exp((ζ+z)S+it(Y+(b−a)S)).

At some selected ζ one Taylor coefficient Cⱼ of index j<k is bounded away from zero uniformly. Indeed the first k derivatives of the expectation at z=0 differ from those of Q at ζ by O(t), using |exp(ix)−1|≤|x| and E|Y+(b−a)S|≤M+(M/κ)(n+R). Multiplication by B(z+d) on these coefficients has a uniformly bounded triangular inverse for small t. All needed coefficients through n are uniformly bounded.

For d≠0, |d|≤1, compare powers z^(n−s). With out-of-range binomial coefficients zero,

    D(ζ,s,a)/dˢ = Σⱼ binom(n,s+j) dʲ Cⱼ.

Terms with j≥k total O(|d|ᵏ). The k by k matrix on j=0,…,k−1 is invertible. Otherwise some nonzero polynomial H of degree below k makes (1+z)ⁿH lack the k powers n−k through n−1. At most n monomials remain. These cannot vanish to order n at −1, since applying z times differentiation successively gives an invertible Vandermonde matrix on their exponents.

Inversion bounds every |dʲ Cⱼ| for j<k by a constant times Δ(a)|d|^(−k)+|d|ᵏ. One is at least a constant times |d|^(k−1). Choose t small enough to absorb the last term. This proves Δ(a)≥c |b−a|^(2k−1) with c>0 depending on the fixed design.

## Turn separation into a measurement bound

At total variation distance τ a bounded mean differs by at most twice its sup norm times τ. Test the second slope on the first law. For independent data minimize the empirical version of Δ on the compact candidate interval. The expected uniform error of the means is O(N^(−1/2)). To see this, bound the error at one endpoint by its standard deviation, then integrate the absolute error in the derivative over the interval. This derivative merely inserts −itu. Apply the same variance bound there and sum over the finite list. The minimizer has population residual at most twice the uniform error. Separation and concavity prove the stated sampling upper bound. A finite mesh of spacing N^(−1/2) also suffices by bounded derivatives.

When E|v|ᵖ is finite one can instead collect the coefficients through order p in the expansion of these means in t at zero. They are determined by finitely many moments involving powers of v through p. A wrong fixed a cannot cancel all of them because the separation proof bounds Δ(a) below by a positive constant times |t(b−a)|ᵖ uniformly for sufficiently small t. They would instead give a remainder o(tᵖ).

For an arbitrary compact stock with 2R below its width, take the finite witnesses of the width proof. At each zero of order m repeat the local argument with n=k=m, bounding |X| by its actual maximum. Using the largest such m gives a valid upper exponent 1/(2(2m−1)) in N. It need not be sharp in this generality. All statements allow expensive calibration and an optimization over a. Even the inverse coefficient matrix can have row sum 1,352,078 at n=k=12.
