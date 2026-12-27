# 196 · A sharp maximum velocity for creating extra zeros

[189](../189-perturb/) tests stability of the sole zero under small perturbations in maximum norm. [192](../192-ripples/) asks how many zeros a narrow ripple with small root mean square can create. What if we control **both** measures? This study concerns smooth periodic velocity perturbations v of the [156](../156-persist/) continuum launch

    u_tt + 2α u_t = u_xx + (1−|u|²)u,     α=1/4,    L=8π,
    u(0,x)=1,     u_t(0,x)=i[2 sin(x/4)+sin(x/2)].

Use [183](../183-slips/) for the reference event (t₀,0). Let

    s=Im u_x(t₀,0),     d=exp(−αt₀),     A★=s/d.

Here |Re u_t(t₀,0)|>.377, .120<s<.121, 4.8707084490<t₀<4.8707084492 and d>0. Use the standard Euclidean norm for complex velocities. Write δ for the root mean square of v over a period. Require the full 156 and 183 replays. In particular, when δ≤2⁻³² both fields stay below radius seven through time 13 and have the same permanent winding −1 thereafter with no more zeros.

## Predictions

* If 0≤A<A★, all sufficiently small δ with |v|≤A preserve exactly one simple zero, of negative orientation. No symmetry, frequency or derivative restrictions are needed beyond smoothness.
* If A>A★, for any integer N≥1 and any positive tolerance for δ there is a purely imaginary odd v satisfying both constraints that produces exactly 2N+1 simple zeros in all. Reflection pairs may occur at the same time. There are N positive and N+1 negative signs.
* Predict the same abundance even at **A=A★**. The proof for equality has an additional dependence on the nonvanishing of a characteristic integral. We predict a negative sign and will challenge this using the archived trajectory. In every case the statement is about a cap ≤A. We make no prediction of the minimum δ required for a specific v.

The threshold is for extra zeros near **this** event as δ tends to zero. It is distinct from the size needed to change permanent winding.

## Below threshold, control both columns at once

Write U for the perturbed wave and Z=exp(αt)(U−u). Through time 13 use the [Duhamel formula of 192](../192-ripples/PLAN.md#aim-two-waves-at-the-crossing)

    Z=Z₀+C,       Z₀(t,x)=½∫_{x−t}^{x+t} v(y) dy,
    C=½∫₀ᵗ ∫_{x−t+r}^{x+t−r} G(r,y) dy dr,
    G=α²Z+exp(αt)[f(U)−f(u)],    f(u)=(1−|u|²)u.

Then |G|≤149|Z| and |Z₀|≤Lδ by Cauchy–Schwarz, since the integration length is at most 2L. Iterating the same integral inequality gives sup|Z|≤Lδ cosh(169). By differentiating only endpoints, |C_x|,|C_t|≤149·13 sup|Z|. Thus the field change is uniformly O(δ).

Let J be the real 2×2 Jacobian in the order (t,x). The potentially large part of J(U)−J(u) is

    exp(−αt) · [ (v₊+v₋)/2, (v₊−v₋)/2 ],       v₊=v(x+t),  v₋=v(x−t).

All remaining terms are uniformly O(δ). Before damping the displayed matrix has squared Frobenius norm (|v₊|²+|v₋|²)/2≤A² by the parallelogram identity, so the same A bounds its operator norm.

By symmetry J₀=J(u)(t₀,0) is diagonal with entries Re u_t(t₀,0), s. Its smaller singular value is s, and dA<s. Fix a small convex neighborhood of the event so that sup ‖J(u)−J₀‖ + sup exp(−αt) A < s there. Then for sufficiently small δ, sup ‖J(U)−J₀‖<s. Every Jacobian in this neighborhood has negative determinant, as does every average along a segment. Two zeros are impossible since the average along the joining segment would annihilate its nonzero displacement. On the compact complement through time 13 uniform field convergence excludes zeros. At least one zero must occur because the initial and final windings differ.

## Above threshold, design a bounded slope

Fix N≥1. Choose 0<ε<1 with A★(1+ε)<A. Set λ=ε/(N+1). Use the rational function

    p(z)=z ∏_{j=1}^N (z²−j²)/(z²+j²).

Every factor has modulus at most one and its derivative times z has modulus 4j²z²/(z²+j²)²≤1. Thus |p|≤|z| and |p′|≤N+1. Choose a smooth even cutoff χ equal to one for |z|≤N+1, zero for sufficiently large |z|, with 0≤χ≤1 and −1/2≤zχ′≤0. To construct it, let B be a smooth increasing step from zero to one on [0,1], constant elsewhere, built for instance by integrating a positive bump there and normalizing. Set

    χ(z)=1−B(log(|z|/(N+1))/K)

away from zero, with K>2 max B′. Put χ(0)=1. Define

    F(z)=A★ χ(z)(z−λ p(z)).

This function is smooth, odd and compactly supported. In its derivative divided by A★, the term χ(1−λ p′) lies in [0,1+ε]. The other term χ′(z−λ p) lies in [−(1+λ)/2,0]. Therefore ‖F′‖∞≤A★(1+ε)<A.

Use the velocity change P_h′ with the periodized primitive

    P_h(x)=−i h [F((x−t₀)/h)−F((x+t₀)/h)].

For sufficiently small h>0 the supports are disjoint, the velocity cap holds and δ=O(√h). By [192's local argument](../192-ripples/PLAN.md#count-every-zero), along the real zero graph the imaginary field divided by h at x=hz converges in C¹ on bounded z intervals to

    s z−d F(z)=s[(1−χ)z+χ λ p(z)].

All candidate zeros lie in a fixed bounded z interval. The only zeros of the limiting function are the simple roots 0,±1,…,±N because p and z agree in sign beyond N. The reduced functions have exactly one root near each and none elsewhere. The signs alternate, with negative determinant at the outermost pair since Re U_t<0 near the event. This proves the stated counts.

We will also use this local construction on a slightly perturbed smooth background. It needs the same reflection symmetry, a single transverse axial zero with Re u_t<0 and Im u_x>0, the radius control and protection from time 13, and separation of the two incoming rays at launch. These give the needed local derivative signs on a fixed strip and a compact positive minimum elsewhere through time 13. The argument of 192 then applies with constants depending on that fixed background. We can take the second perturbation arbitrarily narrow.

## At equality, change the background first

Let H be a smooth even real function of compact support, equal to c≠0 on [−1,1], with ‖H′‖∞<A★. Scaling its width outside [−1,1] gives this property for either sign of c. Perturb by the derivative of the periodized primitive

    P_h(x)=−i h [H((x−t₀)/h)+H((x+t₀)/h)].

The added velocity is odd and imaginary. It is zero in both plateaus about ±t₀. Its RMS is O(√h). First analyze only this perturbation, writing the resulting wave as uʰ.

As in 192 the integral of |P_h| over the period is O(h²), hence C=O(h²) and C_x,C_t=O(h). The free change Z₀=[P_h(x+t)−P_h(x−t)]/2 is purely imaginary. In particular the real zero graph at x=hz has time t=t₀+O(h²) and slope O(h) uniformly on bounded z intervals. On this graph Z₀/h equals

    −i [H(z+τ)−H(z−τ)]/2,   τ=(t−t₀)/h.

It tends to zero together with its z derivative as τ,∂z τ→0. Thus the limiting imaginary profile is s z. The compact exclusions and slope argument give a single simple event, necessarily at x=0 by symmetry. Write t_h=t₀+O(h²) for its time and s_h=Im uʰ_x(t_h,0)>0.

The new threshold s_h exp(αt_h) has a first-order shift even though t_h changes by only O(h²). At the event Z₀_x vanishes exactly because ±t_h are inside the two plateaus at launch. By the reflection symmetry,

    Im C_x(t_h,0)=∫₀ᵗʰ Im G(r,t_h−r) dr.

Along the positive incoming ray for any fixed 0<r<t₀,

    Z₀(r,t_h−r)/h = [P_h(t_h)−P_h(t_h−2r)]/(2h) → −i c/2.

Indeed |t_h−2r| eventually stays away from t₀, and neither shifted copy wraps around the period here. Also C/h→0. Since |G|/h is uniformly bounded, dominated convergence applies on [0,13] after extending the integrand by zero for r>t_h. By differentiating f in the imaginary direction this gives

    Im C_x(t_h,0)/h → −(c/2) I,
    I = ∫₀ᵗ⁰ [1+α²−(Re u)²−3(Im u)²](r,t₀−r) dr.

The original wave is smooth, so replacing t₀ by t_h in exp(αt) Im u_x(t,0) costs O(h²). Consequently

    s_h exp(αt_h) = A★ − h c I/2 + o(h).

If I≠0 choose c of the same sign as I. For every sufficiently small h the new threshold is strictly less than A★. First fix such an h with the desired small RMS. Apply the strict construction about t_h and use A★ as its cap. All of its launch supports can be chosen inside the old plateaus where the first velocity change vanishes. The sum obeys the original cap and its RMS can be kept below any prescribed tolerance by allocating half to each stage. Use a total RMS at most 2⁻³² to retain the common terminal protection.

This order of limits matters. The second width can depend on the first. Its placement and the cap depend on the exact event values, so this is an existence proof.

## A rational sign test on the incoming ray

Predict I<0. To challenge this, integrate a **lower** bound on (Re u)²+3(Im u)² on just the first 77 complete steps of 156. Drop the remaining nonnegative contribution. Compare to (17/16)·4.8707084492. Also compute this comparison for the first 16, 32, 48, and 64 steps. Repeat with the factor 3 replaced by 1 to see whether discarding the extra directional term loses the proof. Neither comparison changes the actual coefficient in the formula for I. Record a one-slab-per-step control. Use eight equal slabs per step for the primary test. No further refinement if this fails.

Use the exact polynomials w, step variable σ, angle θ=x/4, and per-step sums M_ab of [183](../183-slips/PLAN.md#one-transverse-zero-in-a-narrow-strip). For m=1 or 8 slabs, each center r_c has an exact rational angle estimate θ_c=(4.8707084490−r_c)/4. Approximate exp(iθ_c) by its Taylor sum through degree 16, rounding both coordinates down to multiples of 2⁻⁴⁸. Its absolute error is at most

    (5/4)¹⁷/17! + 2⁻⁴⁷ < 2⁻⁴⁰.

Form higher powers by repeated multiplication by this approximate unit and the same downward rounding each time. Use conjugation for negative modes. With E₀=0 the errors obey

    E_l ≤ (1+2⁻⁴⁰) E_{l−1} + 2⁻⁴⁰ + 2⁻⁴⁷ ≤ l · 2⁻³⁹

by induction through l=128. This gives E_l≤2⁻³². Evaluate the polynomial at each time center using these approximate harmonics with no other rounding until the endpoint. If recording centers at 2⁻⁴⁰, round down and allow 2⁻⁴⁰ on each component. A uniform error on each recorded component on that slab is

    E = 1.3·10⁻¹³ + 2⁻⁴⁰ + M₀₀·2⁻³²
        + M₁₀/(2m) + M₀₁ [1/(128m)+5·10⁻¹¹].

The first term is the proven reference error from 183. The final term covers movement along the ray and uncertainty in t₀. For each recorded component y use max(0,|y|−E)² as its squared lower bound. The slab duration is 1/(16m). Require two independent reconstructions with exact rational arithmetic. There was no pilot on I.

## Records and rejection

Use `constants.csv` for derivative, damping and cap enclosures, `ray.csv` for the per-slab tested components and margins, and `controls.csv` for the integral comparisons. Predict .405<A★<.407. Check the cap enclosure using the full slope bounds in 183 and reciprocal bounds from the degree-20 exponential sum at both bracket endpoints for αt₀. Bound the omitted positive tail by its first term divided by 1−αt₀/22. Check that the coarser .120–.121 and .295–.297 bounds alone cannot give this narrow interval.

A failure to bound I strictly below zero withdraws the unconditional claim at equality under this test. It does not affect the strict inequalities. Arithmetic checks support the enclosures only. The arbitrary-count and sufficiently-small assertions require the proofs.
