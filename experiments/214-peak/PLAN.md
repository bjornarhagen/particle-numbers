# 214 · How high must a small imaginary velocity change peak to reverse the restriction?

[199](../199-imaginary/) allows every finite winding walk from 0 to −1 using purely imaginary launch velocity. [209](../209-curvature/) forbids going below −2 at any fixed peak cap when the RMS is sufficiently small. We predict the rate at which that cap must grow, and a construction at that rate even with high frequencies penalized.

## Two separate predictions

Use [156's](../156-persist/) continuum wave on length 8π at initial field one, adding a smooth imaginary velocity i b(x). Put

    A=max |b|,   η=mean |b|,   ε=√(mean b²),   H=‖b‖_{1/2},

with the normalized Fourier norm of [198](../198-regular/). Thus η≤ε≤H. Winding W is defined only when the field never vanishes on the ring at the given time.

1. **Necessary cost.** There are positive constants c₀,ε₀ depending only on the original launch such that ε≤ε₀ and Aη≤c₀ imply W≥−2 for the entire evolution. In particular a deeper negative excursion under RMS tolerance ρ≤ε₀ needs A>c₀/ρ.
2. **Sufficient cost.** For every sufficiently small tolerance ρ>0 and every finite unit-step walk from 0 to −1, there exists a smooth purely imaginary perturbation with H≤ρ and A≤6/ρ realizing exactly those steps. All zeros are simple and occur at distinct times. The last winding persists forever.

These claims would fix the inverse-power rate for walks reaching −3 or lower. We do not predict the best multiplicative constant or claim that all walks require unbounded peaks. There is no lower bound on the pulse widths, time gaps or λ used below. The two predictions require different arguments.

## Necessary cost without a peak cap

Use the unchanged wave u, event (t₀,0), derivatives v,k,s, attenuation d and ray integral P of [209](../209-curvature/PLAN.md#derivatives-along-the-zero-curve-of-the-real-component). Write U for the perturbed wave, α=1/4 and Z=exp(αt)(U−u). Restrict ε≤2⁻³² for 156 protection beyond time 13 and radius bounds before then. Work through time 13. Constants in the O estimates here are independent of b and all its derivatives.

In the 209 representation

    Z=i/2 ∫_{x−t}^{x+t} b + C,
    C(t,x)=½∫₀ᵗ ∫_{x−t+r}^{x+t−r} G(r,y) dy dr,
    G=α² Z + exp(αt)[f(U)−f(u)],    f(u)=(1−|u|²)u,

an interval of length at most 26 meets less than two full periods counted with multiplicity. Its integral of |b| is at most 16π η. Hence Z=O(η) by the integral inequality, using |G|≤149|Z|. Both C_x and C_t are O(η) by the endpoint formulas. There is no factor A in these estimates. The free term is purely imaginary, so the real part and its first derivatives remain uniformly O(η) close to their unchanged values.

In particular, as in 209, all possible zeros lie within O(η) of (t₀,0). For η>0 small take the graph t=T(x) of Re U=0 on |x|≤Lη as there, with fixed large L, T=t₀+O(η), T′=O(η), and q(x)=Im U(T(x),x) strictly negative and positive at the two respective ends. The case η=0 is the original wave. Write b₊=b(x+t), b₋=b(x−t). On the graph

    q′=s+d(b₊−b₋)/2 + O((1+A)η).

The factor A now enters because the attenuation varies by O(η), and the time derivative of the imaginary free term can be O(A) when multiplied by T′.

The key issue is whether a second power of A or a derivative of b is needed. Direct differentiation gives

    G_x=(α²+Df(U)) Z_x + exp(αt)[Df(U)−Df(u)]u_x
       =(α²+Df(u))[i(b₊−b₋)/2] + O((1+A)η).

Only the first derivative of the free primitive occurs. All C_xx,C_tx,C_tt are therefore O(1+A) from the endpoint formulas and the equation for C. On the graph Re C_xx=P(b₊−b₋)/4+O((1+A)η) by 209's ray computation. The traveling samples cost O(η) by integrating |b|. The two fixed samples cost O(Aη) in replacing the ray integrals of the smooth coefficients by ±P. No replacement of the arguments of b is needed.

In the implicit second derivative of T, the mixed and time second derivatives of Re U are O(1+A) but enter with factors T′ and T′². Re U_t=v+O(η) stays bounded away from zero. Replacing its reciprocal by 1/v costs O((1+A)η) even against the full spatial second derivative. Thus with the constants a,c of 209,

    T″−c q′=a+O((1+A)η),   a=−(k−sP/2)/v<0,   c=−P/(2v)<0.

Choose ε₀ and c₀ small enough to keep this strictly negative, since (1+A)η≤ε₀+c₀ under the hypotheses. Now the [component argument](../209-curvature/PLAN.md#why-two-turns-backward-is-a-limit) applies without any peak-dependent constant. It gives W≥−2 even for a nonisolated zero set. This proves the necessary-cost assertion without the construction or the determinant of 199.

## A family of preparations for the converse

Take ρ sufficiently small, below 2⁻³². First spend part of the tolerance on the [199](../199-imaginary/PLAN.md) smooth background w with velocity change i[a(ρ)+b(ρ) cos x] and event coordinates (T,X). In this section a(ρ),b(ρ) denote the two inverse-function parameters. Define the signed responses on the two rays by

    J(y)=−2 Re y Im y,     P₊=∫₀ᵀ J(w(r,X+T−r)) dr,
    P₋=∫₀ᵀ J(w(r,X−T+r)) dr,       Q=P₋−P₊.

By 199's invertible two-parameter measurement map we can impose

    Re w_x(T,X)=0,       P₊+P₋=ρ.

Write V=Re w_t(T,X)<0, S=Im w_x(T,X)>0, K=Re w_xx(T,X) and d₁=exp(−αT). The background has one simple zero and stays regular. All these quantities tend to their unchanged values as ρ→0, and Q→−2P.

With B_a,B_b the two first derivatives of the *moving* horizontal slope measurement and Δ the moving determinant in 199,

    (a′(0), b′(0)) = (−B_b, B_a)/Δ.

Hence the order-half norm of this background change divided by ρ tends to

    √(B_b²+B_a²/√2)/|Δ|.

The nonconstant term uses angular indices ±4, physical frequency one and mean square 1/2. We predict the limit is below .90. The background then costs less than .91ρ in the order-half norm and less than 2ρ in peak for all sufficiently small ρ. We also need

    |(4K+Q S)/d₁| < 5.6,      S/d₁ < .5.

Check these by strict margins at the unchanged values. No quantitative common neighborhood of validity is claimed.

## Build two profiles at the same width scale

For a chosen walk let N be its number of upward steps. Use the spatial labels j=−N,…,N, with signs −(−1)^(N−|j|). Match each step to the least unused label of the right sign as in [194](../194-order/). Give j its time rank r_j starting at one. Let L be a smooth compactly supported interpolation of L(j)=r_j. For example, use their polynomial interpolation times a smooth cutoff equal to one on [−N−1,N+1].

Use the even logarithmic cutoff χ of [198](../198-regular/PLAN.md#a-slowly-changing-cutoff), with plateau radius N+1 and length parameter m≥3 chosen below. Let λ>0 and set

    p(z)=z ∏_{j=1}^N (z²−j²)/(z²+j²),
    F(z)=(S/d₁) χ(z) [z−λ p(z)],
    H(z)=[−(4K/d₁) z χ(z) − Q F(z) + λ L′(z)] / ρ.

These are real smooth compactly supported profiles. The desired imaginary graph will be

    g(z)=S z−d₁ F(z)=S[(1−χ(z))z+λ χ(z)p(z)].

It has precisely the simple roots j with derivatives of sign (−1)^(N−|j|). Outside the plateau p and z have the same strict sign. On the plateau the **real** response is arranged to satisfy

    K z + d₁[ρ H(z)+Q F(z)]/4 = d₁ λ L′(z)/4.

The term of size 1/ρ in H compensates the small conversion ρ on the two rays. Omitting this term could leave a time ordering dominated by the unchanged curvature.

For a small h add the velocity given by the spatial derivative of the periodized primitive

    i h [H(z₊)+H(z₋)−F(z₊)+F(z₋)],     z₊=(x−X−T)/h,    z₋=(x−X+T)/h.

Its two copies are disjoint for small enough h since T is close to t₀.

## Spend the budget in order

1. Fix ρ and the background first. Choose m=2¹⁴ρ⁻⁴. The velocity terms independent of λ are two copies of D=(zχ)′ with multipliers bounded in absolute value by 5.6/ρ+.5≤5.8/ρ for small ρ. By 198, |D|≤1 and the squared homogeneous half-order seminorm of these two copies together is at most

       (5.8/ρ)² (6/5+12/m²)/(4m) < (ρ/32)²

   for ρ≤1. This uses the two disjoint half-disk extensions after scaling both variables by h. Even for huge support radius there is room on the length 8π circle when h is small enough.
2. At fixed ρ,m,N and L choose λ positive and small enough that the terms proportional to λ have combined homogeneous seminorm at most ρ/64 and peak at most 1. This is possible by finite extension energy of fixed smooth compact profiles and invariance of that energy under scaling. These terms involve L″, derivatives of χp and possibly factors of 1/ρ. No bound independent of those profiles is assumed before choosing λ.
3. Finally take h small enough that the RMS of the added pair is at most ρ/64. It is O(√h) with all profiles fixed. The order-half norm is bounded by the sum of the RMS and homogeneous seminorm by 198. The total including the background is therefore at most

       (.91 + 1/32 + 1/64 + 1/64)ρ < ρ.

   The peak is at most 5.8/ρ+1+2ρ<6/ρ for sufficiently small ρ. All choices remain valid when h shrinks further. We require only the threshold for ρ to be independent of the walk. The choices of λ and h can depend on the entire walk.

## Check the limiting graph and the order

Fix every profile and ρ before sending h to zero. Relative to w use the same damped representation, with Z₀ denoting the free part, half the difference of the new primitive at x+t and x−t. As in [192](../192-ripples/PLAN.md), Z₀ has maximum O(h) and the spatial integral of its magnitude is O(h²). Thus the cone remainder C is O(h²), with C_t,C_x=O(h). Constants here may now depend on all the fixed profiles. For example integrate |G|≤149(|Z₀|+|C|) over the cone, bounding the spatial integral by at most twice the full-period integral, then apply the integral inequality to the running sup norm of C. The free term has zero real component.

All possible events are within O(h) of (T,X) by local invertibility of w, compactness and the 156 protection. As before the real zero lies on a graph t=T_h(x). At x=X+hz for bounded z one has

    T_h(x)=T+O(h²),        T_h′(x)=O(h).

Indeed the background has Re w_x(T,X)=0, while the only real change is from C. Put τ=(T_h(X+hz)−T)/h, with both τ and ∂zτ of order h. The free imaginary term divided by h before attenuation is

    [H(z+τ)−H(z−τ)−F(z+τ)−F(z−τ)]/2,

converging to −F(z) in C¹ on every fixed compact interval. The scaled cone correction and its first z derivative tend uniformly to zero. Thus Im U(T_h(X+hz),X+hz)/h converges in C¹ to g(z). This gives one simple event near each j and no others by compact exclusion on a fixed interval containing all candidates and roots. The signs in (time,space) are as assigned since V<0.

For the real displacement on this graph, use C_x from the two endpoint rays. At any fixed 0<r<T the free field Z₀/h on the positive incoming ray tends to i(H(z)−F(z))/2. On the negative ray it tends to −i(H(z)+F(z))/2. The other primitive arguments miss the supports, as in 199, since 2T<8π. For G/h the leading linear action is α²+Df(w) because C=O(h²) and the Taylor remainder is O(h²). Its real part on an imaginary increment is precisely J. The sources divided by h are uniformly bounded and the ray limits are uniform for bounded z away from r=0,T. Truncate those two ends and then let the truncation vanish. With the factor 1/2 and the difference of the rays,

    Re C_x/h → [P₊(H−F) + P₋(H+F)]/4 = [ρ H + Q F]/4.

Expand Re w_x=K h z+O(h²) and differentiate the implicit graph. Uniformly on the plateau,

    T_h′(X+hz)/h → −[K z + d₁(ρ H+Q F)/4]/V
                 = −d₁ λ L′(z)/(4V).

For the actual scaled roots z_j(h)→j this proves

    [T_h(X+h z_j(h))−T_h(X)]/h² → −d₁ λ (r_j−L(0))/(4V).

The common factor is strictly positive, hence all times strictly follow the walk for sufficiently small h. As in 194, a simple zero with its orientation gives one signed step. These launches start with winding zero and eventually stay at −1. The proof uses the true coordinates (T,X) of the perturbed background. The reciprocal peak cost pays for cancellation in the **real** graph despite using only imaginary velocity.

## Exact checks, stress tests and rejection

Require the supporting analyses and replays in 156,183,196,198,199 and 209. The obstruction alone needs 156,183 and 209's sign and graph results. The existence construction uses 199's determinant, 198's extension argument and the background coefficient estimates. Use integer or rational comparisons, with two independent implementations.

* In `costs.csv` use 199's moving 16-slab response values and determinant, 196's d, 183's k,s,v and 209's eight-piece two-edge P. Verify a,c<0, the background half-order limit below .90, the background peak ratio limit below 2, and |(4k−2Ps)/d|<5.6 and s/d<.5. For the norm it suffices to use 1/√2<71/100 and compare squares. Check ρ≤1/16 for the peak budget algebra. Test the leading cutoff bound at m=2¹⁴ρ⁻⁴ symbolically over 0<ρ≤1 and at ρ=2⁻ʲ for j=1,…,16,32,64. Predict success throughout, with failure of this bound when halving m or using m=2¹⁴ρ⁻² at the tested values. Compare Aη for η=ρ,ρ² and A=ρ⁻ᵖ for p=1/2,1,3/2 as ρ decreases. The obstruction applies as a scaling argument when this product tends to zero and the RMS hypothesis holds separately.
* In `walks.csv` enumerate every walk with N=0,…,6 upward steps. Include N=12,32 with all positive steps first, all negative first, or alternating starting negative. Verify assigned simple roots and signs from p, rank interpolation and order. Negating just the rank term should reverse the order. As an algebraic stress test use V=−3/8, S=1/8, K=−1/2, d₁=3/10, Q=5, ρ=2⁻¹² and λ=2⁻³². These synthetic constants test the identity on the plateau. They do not estimate a launch or select its admissible λ.
* Check cancellation of the profile terms in the slope symbolically for all z on the plateau. For each word evaluate this also at z=j+1/2 for −N≤j≤N. Reconstruct the times at the roots from the integrated expression. Drop the term −4K z/(ρd₁) of H and compare the order. The remaining curvature adds −K j²/(2V) relative to the central time. Predict the altered ordering cannot reach a positive winding for any tested word, including words whose requested peak is positive. The event signs alternate in spatial order. They may have any requested **time** order compatible with the final winding.

Preserve misses and unresolved comparisons. A failed finite control alone need not disprove the analytic estimate. A failed required inequality withdraws only its dependent result. The tests do not construct the unspecified sufficiently small width h or a physically resolvable movie.
