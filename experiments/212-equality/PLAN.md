# 212 · Does the critical imaginary peak already allow unlimited positive turns?

Use the launch, cap convention and orientation of [209](../209-curvature/PLAN.md). The perturbation of the initial velocity must be smooth, periodic and purely imaginary. Its RMS must be arbitrarily small. The question is whether allowing peak **exactly** A† suffices to reach arbitrarily high positive winding.

**Prediction.** A preliminary pulse can lower the critical peak while leaving the incoming launch positions for the main perturbation untouched. We predict a nonzero first variation. In that case one choice of the preliminary sign permits arbitrarily high positive winding even with the original peak cap A†. We forecast that the absolute value of the coefficient Λ below exceeds .01. No sign is assumed. A failed strict comparison or a vanishing coefficient leaves the corresponding claim open.

## Quantities on the incoming ray

Write T for the unique event time of [183](../183-slips/). At (T,0) put s=Im u_x>0, k=Re u_xx<0, v=Re u_t<0, α=1/4 and d=exp(−αT). Unless stated otherwise evaluate the following fields at (r,T−r), 0≤r≤T, on the unchanged solution u,

    a=Re u,       b=Im u,
    J=−2ab,       J_x=−2(a_x b + a b_x),
    R=1+α²−3a²−b²,     Q=1+α²−a²−3b².

Thus the shifted linearization α²+Df(u) has rows (R,J) and (J,Q). A subscript x denotes the spatial partial derivative before restriction to the ray. Write P(r)=∫₀ʳJ, I(r)=∫₀ʳQ and use P,I without arguments at the terminal time. Define

    M=∫₀ᵀ exp(−αr)a dr,      X=∫₀ᵀ J_x dr,
    Z=∫₀ᵀ (b²−a²)P(r) dr,   L=∫₀ᵀ [R P(r)+J I(r)] dr = P I + 2Z.

The last identity follows by integrating (P(r)I(r))′.

By 209 we must have P<0 and r₀=2k/P−s>0. The critical cap is

    A†=y/d,    y=r₀+√(r₀²+s²),    (y²−s²)/(2y)=r₀.

We require the exact supporting results of 156, 183, 196 and 209, including the full checks of the background. No forecast of 209 beyond the signs and the analytic reduction is required.

## A pulse with flat centers

Take the preliminary construction of [196](../196-cap/PLAN.md#at-equality-change-the-background-first). Let H be even, smooth, compactly supported, equal to 1 on [−1,1] and with |H′|<A★=s/d. Take λ=+1 or −1 and width h>0 small. Change initial velocity by the derivative of the periodized primitive

    D_h(x) = −i λ h [H((x−T)/h)+H((x+T)/h)].

The support regions of the two copies are disjoint. This perturbation has RMS O(√h), peak below A★ and vanishes within h of both ±T. By 196 the new wave uʰ still has a single simple zero at (T_h,0), where T_h=T+O(h²). Define s_h,k_h,v_h,d_h,P_h with respect to this wave and its shifted event. We will prove

    s_h = s − λ h d I/2 + o(h),
    P_h = P + λ h M + o(h),
    k_h = k − λ h d [L/4 + X/2] + o(h).                 (1)

The first line is from 196. We need the next two since changing the slope alone need not lower A†.

Write

    Y=exp(αt)(uʰ−u)=Y₀+C,     Y₀(t,x)=[D_h(x+t)−D_h(x−t)]/2,
    G=α²Y + exp(αt)[f(uʰ)−f(u)].

As in 196, C is the cone integral of G with factor 1/2. Uniformly through time 13,

    Y=O(h),    C=O(h²),    C_t,C_x=O(h),    Y_x=O(1).

The primitive has spatial integral of its magnitude O(h²), and |G|≤149|Y|. On the ray x=T_h−r at each fixed 0<r<T,

    Y(r,T_h−r)/h → −i λ/2.

The first primitive hits the plateau and the other misses both supports. Shifting the background argument or the integration endpoint by O(h²) gives o(h) in computing P_h. Since J=−2ab, dominated convergence gives the second line of (1).

We need C_x on that same ray. By the characteristic formula it equals

    (1/2)∫₀ʳ [G(σ,T_h−σ)−G(σ,T_h−2r+σ)] dσ.

For fixed 0<σ<r<T the second sample has primitive arguments T_h−2r+2σ and T_h−2r. Both stay away from ±T, including all periodic translates since 2T<8π. Thus G/h tends to zero in this second term. In the first it tends to −λ(J+iQ)/2. Consequently

    C_x(r,T_h−r)/h → −λ [P(r)+i I(r)]/4.

The sign on this derivative is important. It uses the positive incoming ray. By reflection and conjugation, Re G_x is odd, hence at the event

    Re C_xx(T_h,0)=∫₀ᵀʰ Re G_x(r,T_h−r) dr.

Let A(u)=α²+Df(u). On this ray expand

    G_x=A(u) C_x + A(u)(Y₀)_x + D²f(u)[u_x,Y] + O(h²+h |(Y₀)_x|).

Here (Y₀)_x=[D_h′(T_h)−D_h′(T_h−2r)]/2. The first sample is zero by the plateau. The second has bounded height on intervals of length O(h) near r=0,T only. Its real contribution through A(u) has the additional factor J=O(h) on those intervals, because J vanishes at both unperturbed endpoints. Thus the integrated real part of this term and the integrated remainder are O(h²). No bound on the second derivative of the velocity primitive is used.

The other terms divided by h stay bounded. Their real parts tend to −λ(R P(r)+J I(r))/4 and −λ J_x/2 respectively, since J_x=Re D²f(u)[u_x,i]. Integrate by dominated convergence. The free term Y₀ is purely imaginary and replacing T_h by T in the unchanged curvature costs O(h²). Multiplication by exp(−αT_h) now gives the last line of (1).

## Which sign unlocks the construction?

Keep the *old* allowed peak A† fixed. Put y_h=d_h A†. Since d_h=d+O(h²), equations (1) give

    (y_h²−s_h²)/(2y_h) − (2k_h/P_h−s_h) = λ h Λ + o(h),
    Λ = −(1−s/y)d I/2 + d(L/2+X)/P + 2k M/P²
      = d s I/(2y) + d(Z+X)/P + 2k M/P².

An exact cancellation removes the large term −d I/2 in the second expression. Both formulas will be tested. If Λ is nonzero choose λ of the same sign. For all sufficiently small h the left side is strictly positive. Also v_h<0 by the real first derivative bound, s_h>0, P_h<0 and 2k_h/P_h−s_h>0 by continuity from (1). Thus [209's upper-side construction](../209-curvature/PLAN.md) applies with cap A† on this fixed perturbed background.

In detail the slope function D(y)=(y²−s_h²)/(2y) is strictly increasing for y>0. The new critical cap is strictly smaller than A†. Choose the second perturbation's peak strictly between the two caps. This fixed background is smooth, has reflection-conjugation symmetry, one transverse zero, and protection from time 13. Its characteristic estimates in 209 use only these properties, smoothness on a compact time interval and a uniform disk bound. These apply for each fixed h by small total RMS. The constants need not be uniform as h shrinks. Given any desired number of turns, choose the lobe construction there, then take its width small enough that the launch supports near ±T_h lie within the plateaus about ±T. The two velocity changes have disjoint support and their sum never exceeds A†. They can each use less than half of any prescribed small RMS tolerance, keeping the total below 2⁻³².

The conclusion would be arbitrary positive excursions for the same original cap A†, with eventual winding −1. The lower bound −2 from 209 would still apply. We do not assert every positive excursion follows this mechanism or that the cap is attained at a point.

## Rigorous integrals and controls

Follow the midpoint evaluation of [199](../199-imaginary/PLAN.md) using the trajectory of 156, steps 1 through 78. Integrate to T₋=4.8707084490, leaving a tail of length at most τ=2·10⁻¹⁰. Divide the part before T₋ in each step into m equal slabs. For m=1,16,128 use all levels, keeping the coarse results even if inconclusive. Evaluate the polynomial field and spatial derivative at the midpoint r and position T₋−r. Use the same degree-20 angular series, 2⁻⁵⁶ intermediate powers, uniform 2⁻⁴² harmonic allowance and downward 2⁻⁴⁸ rounding as 199. The two independent implementations use their respective routines from 199.

For U equal to the step polynomial or its spatial derivative, let M(U) be the sum of absolute Fourier-time coefficients including its scale. Use the corresponding M_t,M_x for its derivatives in physical coordinates. On each slab of length Δ add the following allowance to each rounded real and imaginary part,

    γ + (Δ/2+τ)(M_t+M_x) + τ M_x + 2⁻⁴² M(U) + 2⁻⁴⁷,

where γ=1.3·10⁻¹³ for the field and 10⁻¹⁰ for its spatial derivative from 183. This covers the change in evaluation time, motion along the ray, uncertainty in T and polynomial rounding. Extend the last slab by an unknown length between 0 and τ, retaining the same allowance. Use alternating Taylor polynomials through degrees 21 and 20 for the lower and upper bounds on exp(−αr) at the respective time endpoints. The alternating tails decrease since 0≤αr≤5/4 and the terms are past degree one.

Use interval products for all seven integrated quantities P,I,M,X,Z,L and ∫R. Within each slab enclose a primitive P(r) by its previous integral plus [0,Δ] times the enclosure of J, using Δ+τ in this range for the final slab. Treat I(r) likewise. Require overlap of direct L with P I+2Z. Use [183's values](../183-slips/nodes.csv) for s,k,v and [196's d](../196-cap/constants.csv). Use outward rounding on the 2⁻⁷² grid for integral accumulation and final interval arithmetic. A sign test requires strict separation from zero. Any numerical finding depends on the analytical reduction and these enclosures. No simulation of a launch at the threshold is attempted.

1. Save stepwise enclosures of the integrals in `rays.csv`, and final bounds including y and both formulas for Λ in `limits.csv`. Require independent replay with no reliance on stored midpoint values. Use the intersection of valid bounds at each level to decide its forecasts. If P, I or the signs needed for a positive critical cap are unresolved at a coarse level, retain the available integrals at that level.
2. Save `controls.csv` with overlap comparisons, the two preliminary signs, and tests on the artificial rules that omit respectively k's change, P's change or the J_x term. These omissions test sensitivity, and cannot decide the actual result. Verify equality of the slope criterion at the old cap within interval arithmetic and confirm the implications of stepping just below and above the old threshold by .01 using the finest level.
3. Require the primary 128-slab level to certify a strict sign independently. If it does not, do not claim the equality result even if some coarser level appears to work. A numerical failure of the .01 margin alone withdraws that stronger forecast only.
