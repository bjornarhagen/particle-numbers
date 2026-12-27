# 232 · A test on primes, twice the primes and powers of two

Do prime frequencies see anything special in the rare phases of [230](../230-resonance/)? We predict that the full range of peak costs recurs along primes for **almost every sufficiently small change of one sine amplitude**. We also predict that twice the odd primes give exactly the same rate after a simple normalization, even though they are all composite. Powers of two behave differently for almost every such change. The proof will use an elementary overlap count.

This is a statement about the continuum wave and the order of limits in [226](../226-restricted/). It predicts no arithmetic property of the precise crossing time at the unmodified launch. It also makes no claim about particle numbers beyond the model.

## Background and claims

Use ring length 8π, θ=x/4, initial field 1, and the equation of 156,

    u_tt + (1/2)u_t = u_xx + (1−|u|²)u,
    u_t(0,x) = i [(2+c) sin θ + sin(2θ)].

The real parameter c changes the **reference** launch. For each fixed c and integer n>0 consider a further vertical velocity change i b(x), with the RMS of b at most ρ. Its RMS outside the span of cos(nθ), sin(nθ) must be at most τ>0 with τ/ρ→0. L_n(c) is the limit as ρ→0 of the least peak of b times τ needed to reach winding below −2. We use it only where [226](../226-restricted/PLAN.md) gives the formula, namely B_n(c)≠0. No function of n is substituted for ρ or τ. C(c)=K/S₀ is the limiting unrestricted RMS cost from [217](../217-variational/). All the response coefficients below use the changed reference c.

For some neighborhood of c=0 and Lebesgue-almost every c in it, predict simultaneously the following.

1. All sufficiently large n have B_n≠0. Along the odd primes and along twice the odd primes, the set of subsequential limits of L_n is the **entire closed interval [0,C]**. Yet almost all indices *within either list* have costs close to a single ordinary value L_g in the sense of relative density.
2. For any fixed 0<t<L_g, count costs below t up through index N. For L_g<t<C count costs above t instead. On either list this count divided by the sum of reciprocals of its indices through N tends to the **same explicit positive number** R(t) below. Thus at paired cutoffs N and 2N the asymptotic count for the doubled indices is half as large.
3. Along the powers of two L_n→L_g. As a stress test, we expect this statement can fail in every open subinterval of parameters, even there giving the full interval of limits. Density of exceptions and measure of exceptions are different questions.

The first two claims use a fixed infinite list of positive integers with bounded pairwise greatest common divisors and divergent sum of reciprocals. The third convergence claim uses any fixed infinite list with finite sum of reciprocals. The null set may depend on the list. No claim of a common full-measure set for all lists is intended.

## Why varying the amplitude is legitimate

Let (T,0) denote the single crossing of the reference. By [189](../189-perturb/) this crossing persists for small c. Reflection with complex conjugation keeps its position at zero. Dependence of the smooth wave on c is smooth on a compact time interval as in [199](../199-imaginary/), and the event is transverse, so T=T(c) is smooth by the implicit function theorem. From the sine response in 189 the derivative T′(0) lies in (−2.22,−2.20). Thus λ=T/(4π) is a local coordinate, with derivative and inverse derivative bounded on some closed interval around zero. A null set in λ pulls back to a null set in c. This does not require any random dynamics or a probability law for the actual parameter.

Choose this interval small enough for the following. The protection through the energy test of [156](../156-persist/) holds from time 13 onward, including for sufficiently small further RMS changes. Indeed |c|/√2+ρ can stay below 2⁻³². The launch symmetries are unchanged and all strict sign assumptions used by 217 and 226 persist, including the nonzero constant slope response and S₀>0. The smooth coefficients vary continuously. Continuity in RMS operator norm for the two linear functionals B,I follows by comparing the tangent equations with the same input and their moving rays as in [226](../226-restricted/PLAN.md#necessary-cost). Hence the projection coefficient γ★ and S₀ are continuous. For each fixed c,n with B_n≠0 the proof of 226 uses a compact smooth family of backgrounds with the chosen sine and cosine, followed by shrinking the allowable RMS. It applies without a bound uniform in n.

## The cost as a function of phase

Use the [230 expansion](../230-resonance/PLAN.md#a-two-term-expansion) with q=n/4. Its coefficients b₁,b₂,i₁,i₂ vary smoothly by their formulas along the smooth field and rays. The argument there uses only reflection and finite derivatives on a compact time interval. Its errors are uniform for c in the chosen interval after shrinking it if necessary. With h=sin(πnλ), g=cos(πnλ),

    B_n=b₁ h/q+b₂ g/q²+O(q⁻³),        I_n=i₁ h/q+i₂ g/q²+O(q⁻³).

Write

    G=i₁/b₁,     β=b₂/b₁,     Δ=(i₂−G b₂)/b₁,     D=γ★−G,
    A=‖B‖*,      C=K/S₀,      L_g=K/√(S₀²+A²D²).

By 230 at c=0, b₁,b₂,Δ,D are all strictly positive. Require these inequalities numerically and keep them strict on our interval. In particular β is smooth in λ and has bounded derivative. For real z let

    H(z)=K / √(S₀²+A²[Δ/(z+β)−D]²),

with value zero at z=−β and limiting value L_g at either infinity.

For a real number y let ⟨y⟩ be its representative modulo one in [−1/2,1/2). Put

    w_n=n⟨nλ⟩,          z_n=(n/4)tan(πnλ).

If |w_n| is bounded then |g|→1, z_n=πw_n/4+O(n⁻²), and

    q²(B_n,I_n)/g=(b₁ z_n+b₂, i₁ z_n+i₂)+O(1/n).

The limiting line of vectors stays away from (0,0), since Δ>0. Use the continuous form of 226's formula at nonzero vectors,

    L_n=K |B_n| / √[S₀² B_n²+A²(I_n−γ★ B_n)²],            B_n≠0.

It is unchanged by scaling both responses by the same nonzero number. For bounded w_n this gives L_n−H(π w_n/4)→0 even approaching the pole in the ratio. For |w_n|→∞ use n|h|≥2|w_n| and the first terms in 230 to obtain the same conclusion, since both sides approach L_g. This covers arbitrary subsequences by extracting a bounded subsequence or one escaping to infinity from any proposed failure. No value of z_n is needed when g=0.

Exact zeros of B_n cannot spoil this reasoning for almost every parameter. If B_n=0, boundedness of b₂ and the remainder and the strict lower bound on b₁ force |h|=O(1/n), then |w_n|=O(1). The displayed vector approximation forces

    |z_n+β(λ)| ≤ C₁/n

for a fixed constant C₁. On each branch of the tangent the derivative of z_n in λ is at least πn²/4. Adding β leaves a lower bound πn²/8 for sufficiently large n. Thus on each branch inside the fixed interval the inequality covers length O(n⁻³). There are O(n) such branches. The sum of lengths over all n is finite, so the measure of parameters in the union over n≥N tends to zero. This proves the eventual nonzero claim. The same argument, with a fixed bounded interval of w_n and measure O(1/n), shows |w_n|→∞ along a list with summable reciprocals for almost every λ. Apply it to countably many bounds.

## An overlap count

Take λ uniform modulo one for the measure argument. Fix a half-open interval J=[a,b) of length d>0 and write E_n={w_n∈J}. Ignore finitely many n so J lies in (−n/2,n/2). Then E_n consists of n disjoint arcs

    j/n + J/n²   modulo one,    j=0,…,n−1.

Its probability is d/n. For n<m let e=gcd(n,m), L=nm/e. The pairwise differences k/m−j/n of the arc anchors run through the L-grid exactly e times. This follows since the two cyclic subgroups generate the subgroup of order L and each fiber of the difference map has the same size. Write

    f(x)=length[(J/n²) ∩ (x+J/m²)]     on the unit circle.

The joint probability is e Σ_{l=0}^{L−1} f(l/L). The integral of f is d²/(n²m²) by integrating the two indicators. Its total variation is at most 2d/m². In fact integrate the indicator of the first arc at x+y over y in the second arc. Each shifted indicator has variation two, so summing absolute increments over any partition gives the bound. On each grid cell the error between its left sample and its average is at most the variation there. Consequently

    |Pr(E_n∩E_m)−Pr(E_n)Pr(E_m)| ≤ 2e d/m².

This controls dependence without assuming independent prime phases. Let the list have e≤g₀ for every distinct pair and let H_N be the sum of 1/n through N on the list, after the finite omissions. The hit count has mean d H_N and variance at most

    d H_N + 4g₀ d Σ_{m≤N on list} (m−1)/m² ≤ (1+4g₀)d H_N.

Suppose H_N→∞. At the first N_j with H_N≥j² it is at most j²+1. The variance estimate and Chebyshev give a summable bound on the probabilities of any fixed positive relative deviation at these cutoffs. Using all positive rational tolerances gives almost sure convergence of the count divided by H_N to d at these cutoffs. Squeeze the intermediate counts by monotonicity and H_{N_{j+1}}/H_{N_j}→1. This gives the same limit through all N. Finite omissions in the normalization have no effect.

Take the intersection over rational endpoints. Approximation from inside and outside now gives the result on one full-measure set for **every bounded interval**, including those whose endpoints are chosen using λ. Endpoint conventions do not affect the limit. The odd primes satisfy the hypotheses with g₀=1. Their reciprocals diverge since the product of (1−1/p)⁻¹ over all primes p≤N dominates the partial harmonic sum through N by expansion into positive terms. If the sum of 1/p converged this product would be bounded, using −log(1−1/p)≤2/p. Removing 2 has no effect. Twice the odd primes have g₀=2 and retain divergence.

## Rates and counterexamples

Every bounded interval of w with positive length receives infinitely many hits for the two divergent lists. Hence all values of the continuous function H occur as subsequential limits (use z=πw/4). Its range is [0,C] because it reaches zero at −β and C at Δ/D−β. The cost formula in 226 excludes all other limits.

For the sharper count take 0<t<C, t≠L_g and write

    Y(t)=√[(K/t)²−S₀²]/A,      R(t)=8Δ Y(t) / (π |D²−Y(t)²|).

When t<L_g we have Y>D. The inequality H(z)<t holds exactly on

    −Δ/(Y−D) < z+β < Δ/(D+Y).

This includes z=−β. When t>L_g we have Y<D. Then H(z)>t holds exactly on

    Δ/(D+Y) < z+β < Δ/(D−Y).

In either case the interval in w has length R(t) upon multiplying by 4/π. To compare actual costs, first use t±ε still on the same side of L_g. The o(1) discrepancy in the cost puts the count between those two interval counts up to a finite change. Let ε→0 and use continuity of R there. This proves the claimed count even at thresholds depending on the given parameter. As H_N divided by the number of indices in its list tends to zero, any fixed separation from L_g has relative density zero. The ratio of the reciprocal sums for doubles at 2N and primes at N is exactly one half. Faster or slower approaches to L_g itself are outside this test.

There are two different kinds of exceptions to the almost-everywhere statements.

* In every open subinterval choose λ a reduced dyadic fraction with denominator 2^k, k≥2. Neither odd primes nor their doubles are multiples of that denominator, so |sin(π nλ)| stays bounded away from zero on both lists. They see only L_g in the limit. Powers of two eventually land exactly on a node. Their limit is H(0)>L_g by 230's strict comparison for z=0, which persists by continuity. Thus the roles can reverse even arbitrarily near the original wave.
* In every open subinterval one can choose a single λ for which w_n visits every rational open interval infinitely often along the powers of two. Enumerate the bounded rational intervals, repeating each infinitely often. At each stage choose a later n=2^j so large that a translate of the new target scaled by 1/n² at an anchor l/n fits inside the preceding open parameter interval, with target contained in (−n/2,n/2). Retain a nondegenerate closed subinterval inside that translate, use its interior for the next stage, and nest. Every point of the intersection has the requested property. For its fixed β, any finite z≠−β can be approached along a subsequence with B_n eventually nonzero by the two-term expansion. The resulting limits include (0,C], and zero follows by a diagonal choice approaching the pole. This is a statement about the indices where the formula applies. No conclusion on exact zeros for other indices of these exceptional parameters is needed.

Neither exception is asserted for c=0. No finite experiment can certify a full-measure conclusion by sampling parameters.

## Tests before scoring

Use two independent implementations, exact rational arithmetic, and the [230 π enclosure](../230-resonance/PLAN.md#implementation-and-falsification). Round square roots to enclosing multiples of 2⁻⁸⁰. Round saved interval endpoints outward on that grid at the end. Keep counts and rational arc lengths exact. There was no sampling pilot. Numerical targets use the scale of the preceding bounds.

1. In `constants.csv` take the sine row of [189](../189-perturb/shifts.csv) at power 44 and use its center ± radius for T′(0). Verify the asserted time derivative interval and −.177<λ′(0)<−.175. Use [230](../230-resonance/bounds.csv) for b₁,b₂,i₁,i₂,G, [221](../221-adjoint/bounds.csv) for K,A,S₀ and [226](../226-restricted/controls.csv) for γ★. Check overlap of recomputed G, C, L_g and H(0) with the corresponding prior intervals (use the z∈[0,1] cost range as a check on H(0)). Use H(0)=K/√(S₀²+A²[i₂/b₂−γ★]²). Expect H(0)>L_g, D in (2.9,3.1), β in (4.2,4.4), Δ in (5,17). Check strict positivity separately. Also locate one dyadic with odd numerator over 2⁴⁰ strictly inside the certified λ interval from 230, taking the smallest such numerator. Check its doubled-prime and power-of-two divisibility behavior by the denominator. This is a synthetic precision control. No claim that this particular rational value occurs in the unknown neighborhood is needed.
2. In `rates.csv` bound Y, R and R/Δ at c=0 for t=1/10,1/5,1/2,1. The numerical values here are the coefficients of the prediction as c tends to zero. **No empirical frequency count is implied at c=0.** Require complete separation of all four levels from L_g and C. Expect 1<R(1/10)<5. In ratios cancel the common factor 8Δ/π first. Predict R(1/5)/R(1/10) in (2.6,3.1), R(1/2)/R(1) in (6.5,8.5), and R(1/2)>R(1/5). These strict inequalities would persist for all sufficiently small c.
3. In `covariance.csv` use the odd primes through 97 and separately twice these same primes, with the four windows [−1/2,1/2), [−1/7,5/7), [−5/4,−1/4), [1/7,1/3). For every unordered pair from each list compute the joint probability, covariance and upper bound for the absolute covariance. One implementation intersects the two unions of arcs directly. The other sums the translated overlaps on the grid of offsets. Require exact agreement including for windows crossing the seam. Check the mean and variance bounds per list and window. Predict each variance is positive and each list has at least one pair with nonzero covariance in each window. As a rescaling control require the joint probabilities on doubled indices to equal those on the original indices with the window divided by two. This uses w_{2n}(λ)=2 w_n(2λ) and invariance of uniform measure under doubling modulo one.
4. Include pairs (n,2n) at n=5,11,23 with the centered unit window. Predict all three violate the false bound obtained by pretending their greatest common divisor is one. The true bound must still hold. Save every comparison or its minimum margin in `controls.csv`.

A failure in any numerical target removes the corresponding comparison. The wave claims require the crossing, background perturbation and asymptotic estimates in addition to the tests. The overlap argument is independent of the wave. A failure there would withdraw the prime and composite rate claims even if the finite tables looked good.
