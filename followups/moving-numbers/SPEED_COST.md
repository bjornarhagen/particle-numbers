# The least worst-case error of one direct mean with unrestricted drift

Experimental · [Finite obstruction](FINITE_SPEED_TEST.md) · [Extremal reader](speed_cost.py) · [Checks](cost_checks.py)

**For the three-position stock, equal heights ±1 and completely unrestricted a,b,δ, the best uniform absolute error in directly reporting b is 32/15.** This is for the average of a single fixed real F, including nonlinear ones. It is a worst case over an unbounded operating domain. The [finite test](FINITE_SPEED_TEST.md) is more relevant to bounded data. The constant depends on the specified stock, units and height.

## An attaining reader

Use the model u=X+a(1+δY), v=Y+bu. Define Cf(t)=[2f(t−1/2)+f(t)+f(t+1)]/4. Choose a piecewise cubic p with the following Bernstein coefficients on each interval, using a local argument from zero to one.

| Interval | Four coefficients |
| --- | --- |
| [−1/2,−1/8] | 2, 15/8, 39/35, 1/4 |
| [−1/8,0] | 1/4, −4/105, −1/24, 0 |

Extend by p(t+1/2)=2−p(t). Values and derivatives match, p(0)=0 and p′(0)=1. Put f(t)=p(t)/t with f(0)=1 and read v f(u). Since Cp=1 the error is half the difference between G=Cf at the upper and lower layer shifts. Its range follows from

    G(t) = 1/(t−1/2) − (4t+1)p(t)/[8t(t+1)(t−1/2)],

using limits at singularities. The verifier multiplies the lower and upper inequalities by the signed denominator on each piece, checks 240 rational Bernstein coefficients of the resulting quartics and uses nonnegativity of the Bernstein basis. Outside [−3,3] each argument of f has magnitude at least two and |p|≤3. Thus

    −64/35 ≤ G ≤ 256/105.

The endpoints occur at −1/8 and 7/8. Both layer shifts can occur together. Half the difference is 32/15. The cubic coefficients specify one feasible design. Only the error bound below is forced by this optimization.

## Reduce arbitrary readers to a finite linear constraint

Suppose F has finite uniform error E. Fix N≥4 and xₙ=−1/8+n/2 for n from −1 to N+2. Use rows 0,…,N of the [averaging recurrence](FINITE_SPEED_TEST.md) C. Any two row shifts can be the two layer centers since no two sum to zero. Write Uₙ(b)=F(xₙ,1+bxₙ), Vₙ(b)=F(xₙ,−1+bxₙ), S=(U+V)/2 and D=(U−V)/2. Then CS=b+σ with |σ|≤E, and swapping layer centers shows that any two entries of CD differ by at most 2E.

Take an integer lattice of b values with rational step Δ such that kₙ=2/(xₙΔ) is integral, possibly negative. Write T for the forward shift by one step, Q=(T−1)S/Δ and Pₖ=(Tᵏ−1)/(T−1), a finite Laurent polynomial. The identity Uₙ=T^kₙ Vₙ and the previous bounds give a system A(T)Z=Y with Z=(Q,D) as follows.

    CQ = 1+(T−1)σ/Δ,
    (CD)ᵢ−(CD)₀ = ηᵢ,
    (1+T^kₙ)Dₙ−Δ P_kₙ Qₙ = 0,

where ηᵢ denotes the actual difference. All pair differences of η are bounded by 2E. Only Y needs to be bounded. No regularity or growth of F has been assumed.

A(1) has full column rank. In its kernel CQ=0, CD is constant and Qₙ=xₙDₙ. On the first eight entries these are exactly the independent columns [x,xW,W,1] of the [rank check](FINITE_SPEED_TEST.md), with determinant −3584. Here W is the three-column basis of Cw=0. The recurrence extends zero to the rest. Using the adjugate of a nonsingular square row selection gives a Laurent matrix B with BA=d(T)Id and d(1)≠0. Therefore ABY=d(T)Y.

Average this last identity over the first m consecutive steps in b and take a convergent subsequence of the bounded averages. Each fixed shift has the same limiting average. Thus A(1)B(1)Ȳ=d(1)Ȳ and the first block of Ȳ is one by telescoping. Taking the D block of B(1)Ȳ/d(1) gives real entries fₙ satisfying

    C(xf)=1,     |(Cf)ᵢ−(Cf)ⱼ|≤2E.

## Force the gap

Write xₙfₙ=1+wₙ. The sequence w solves the three-term recurrence with roots −1 and the two roots of z²−z+2. Its three coefficients stay bounded independently of N. Indeed the first five values of C(w/x) modulo a common constant determine them injectively by the same eight-entry rank argument. These differences are bounded by 2E plus fixed differences of C(1/x). Take a convergent subsequence as N grows to obtain the two constraints on the entire forward half-line.

For either nonreal root λ of modulus √2,

    C(λⁿ/xₙ) = λⁿ [(λ⁻¹−λ²)/(4xₙ²) + O(xₙ⁻³)].

The leading coefficient is nonzero. The two growing terms cannot have bounded sum. Divide two consecutive rows by the respective growth scales (√2)ⁿ/xₙ². The resulting two equations have independent columns since λ and its conjugate differ, so both rotating coefficients must tend to zero in magnitude. Their magnitudes are constant. Thus wₙ=c(−1)ⁿ. The rational expression for G above applies at the row positions, with p(xₙ)=1+wₙ. At n=0 and 2 both p and its multiplier agree. The remaining difference has magnitude 64/15, forcing E≥32/15.

This is an algebraic lower bound for a specific observation restriction. It offers no advantage over [using additional readings](SPEED_READER.md) when those are available.
