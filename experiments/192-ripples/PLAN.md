# 192 · Can hidden ripples create many extra zeros?

**Claim to challenge.** Add a smooth, purely imaginary velocity perturbation to the [156](../156-persist/) launch. Keep its initial field exactly one. For any integer N≥0 and any positive root mean square tolerance there should be perturbations below that tolerance making exactly 2N+1 simple zeros in the entire continuum evolution. All these launches should still have winding −1 eventually. Some zeros can occur simultaneously. Counting the zeros differs from counting times of changes.

The smallness here refers to root mean square (RMS) over the period. A narrow perturbation can have height of order one even with tiny RMS. We use this distinction to test what the [183](../183-slips/) event certificate can tell us. We predict a change from one zero to three at several explicit launch strengths in a separate test below.

## The reference crossing

Use period L=8π, α=1/4, f(u)=(1−|u|²)u and

    u_tt + 2α u_t = u_xx + f(u),
    u(0,x)=1,    u_t(0,x)=i [2 sin(x/4)+sin(x/2)].

Require the complete successful trajectory replay of 156 and complete box replay of 183. The sole zero is (t₀,0), where 4.8707084490<t₀<4.8707084492. Write s=Im u_x(t₀,0) and d=exp(−αt₀). We will use

    .120 < s < .121,      .295 < d < .297.

Verify d by a rational exponential series. The perturbation may depend on the true t₀. These are existence results. Placing a pulse at an approximate t₀ from a table is not equivalent.

The strip is step 78 of 156, i.e. 77/16≤t≤78/16 and |x/4|≤2 atan(1/256). Outside it up to time 13, |u|>7·10⁻⁶ by the margins of 183, including reflection. On the strip use

    Re u_t < −.28,    Im u_x > .05,    |u_xx|<1,    |u_t|<1.

At the two time faces Re u must be above .001 and below −.001, respectively. To verify, use the step polynomial w, the M bounds of 183 on derivatives in local step and angle coordinates, and 183's errors 1.3·10⁻¹³ in u, 10⁻¹⁰ in each first derivative and 2·10⁻⁷ in u_xx. For Re u_t extend the axial bound of 183 by 16M₁₁/128 for the polynomial. For Im u_x use the strip angle bound divided by four. Require M₀₂/16+2·10⁻⁷<1, 16 M₁₀+10⁻¹⁰<1, 4 M₁₁<1. The end values of Re w at x=0 can change by at most M₀₂/(2·128²) in the strip because Re w_x vanishes on that axis. In particular

    |Im u_x(t,x)−s| ≤ |x|+|t−t₀|+2·10⁻¹⁰.

For a limiting argument one also has continuity of this derivative with no fixed error floor.

## Aim two waves at the crossing

Take a fixed smooth odd real function F supported on [−R,R]. For sufficiently small h>0 put

    P_h(x) = −i h [F((x−t₀)/h) − F((x+t₀)/h)],

periodized with period L. The two supports are disjoint. Launch U with velocity u_t(0,x)+P_h′(x). Its additional velocity is odd and purely imaginary. It preserves U(t,−x)=conj U(t,x).

The added velocity has RMS bounded by ‖F′‖∞ √(4Rh/L). Once this is at most 2⁻³² the perturbed solution has the energy and winding protection from time 13 in 156. It also satisfies |U|<7 through time 13, as does u. This uses the uniform bound in 156 for all smooth velocity differences within the stated RMS tolerance, regardless of high derivatives.

Write Z=exp(αt)(U−u). Then

    Z_tt − Z_xx = α² Z + exp(αt)[f(U)−f(u)] = G,
    |G| ≤ 149 |Z|.

The homogeneous wave and correction are

    Z₀(t,x) = [P_h(x+t)−P_h(x−t)]/2,
    C(t,x)  = Z−Z₀ = ½ ∫₀ᵗ ∫_{x−t+r}^{x+t−r} G(r,y) dy dr.

The first is purely imaginary. Its sup norm is O(h), and the integral of its magnitude over one period is O(h²). Any inner interval up to time 13 covers at most two copies. For c(t)=sup_x |C(t,x)| we thus have

    c(t) ≤ 149·13 ∫₀ᴸ |P_h| dx + 149 ∫₀ᵗ (t−r)c(r) dr.

Iterating this inequality bounds c(t) by the constant first term times cosh(13t), since 149<13². The unexpanded remainder tends to zero by boundedness on the compact interval and the factorial from iterated integration. Thus C=O(h²). Differentiating the endpoints in the integral gives |C_t|,|C_x|≤149·13 sup|Z|=O(h), without any derivative of G. These estimates hold uniformly through time 13.

## Count every zero

Outside the strip the positive lower bound and O(h) field error exclude zeros through time 13. After that 156 excludes them forever. Within the strip the real perturbation comes only from C. Hence Re U_t<−1/4 for small h, and the end signs persist for every x. The real zero set is a single smooth graph t=T_h(x), even in x. Also Im u(t,0)=0 and Im u_x>.05. Thus any zero satisfies |x|≤20 sup|U−u|=O(h). Take a fixed M large enough to cover that interval in z=x/h and the support of F with room to spare. The whole range |z|≤M is in the strip for small h.

On this range Re u_x vanishes on the axis and |u_xx|<1. At time t₀ the real component of U is O(h²). The time derivative bound and implicit differentiation then give

    T_h(hz)−t₀ = O(h²),      T_h′(hz) = O(h),

with the prime denoting derivative in physical x. Set τ=(T_h(hz)−t₀)/h, so τ=O(h), ∂z τ=O(h). Near this event the two arguments of P_h sampled by Z₀ see only the corresponding supports, since ±t₀ are separated on the ring. On the graph

    Z₀(T_h(hz),hz)/h = −i [F(z+τ)+F(z−τ)]/2.

Consequently the odd functions

    g_h(z) = Im U(T_h(hz),hz)/h

converge in C¹ on [−M,M] to g(z)=s z−d F(z). Indeed the original imaginary value follows by integrating u_x from the axis and its graph derivative is Im(u_x+u_t T_h′). The scaled C contribution and its z derivative are O(h). The displayed free term converges together with its derivative since F is smooth and both τ and ∂z τ tend uniformly to zero. The factor exp(−αT_h) tends to d with derivative tending to zero.

Choose a smooth even cutoff η equal to one on |z|≤N+1/2 and zero for |z|≥N+1 with 0≤η≤1. Such cutoffs follow by interpolating with b(y)/(b(y)+b(1−y)), b(y)=exp(−1/y) for y>0 and zero otherwise. Put

    p(z) = z ∏_{j=1}^N (z²−j²)/(z²+j²),
    ψ(z) = η(z) p(z) + (1−η(z)) z,
    F(z) = (s/d)(z−ψ(z)).

Then g=sψ. The only roots are 0,±1,…,±N, all simple. Interpolation beyond N cannot introduce a zero since p and z have the same sign there. In a small closed interval about each simple root the derivative of g has fixed sign bounded away from zero and the end signs differ. Uniform C¹ convergence gives exactly one root of g_h on each such interval, and the positive minimum of |g| on the compact remainder excludes all others. This proves the count, including the case N=0.

At a zero the determinant in the (t,x) orientation is

    det(U_t,U_x) = Re U_t · g_h′(z).

Thus the sign at a root corresponding to ±j is −(−1)^(N−j), with j=0 counted once. The signed sum is −1, meaning N positive and N+1 negative orientations. Each zero contributes its sign to the winding change across an enclosing time interval by local degree as in 183. Reflection gives the same sign for a pair. There is no assertion of distinct times between different pairs.

## Explicit stress test without the unknown slope

For |a|≤2 let F=a z χ(z), where

    χ(z) = exp(−z²/(1−z²))   for |z|<1,   and 0 otherwise.

Take any 0<h≤2⁻³⁴⁴. This is a conservative mathematical width. A grid at the resolutions used previously cannot resolve it. Require the following inequalities by rational comparisons.

* ‖F‖∞≤2, ‖F′‖∞≤10, ‖F″‖∞≤4096. Indeed with r=z²/(1−z²), (1+r)^k exp(−r)≤k^k exp(1−k) for k≥1. Hence |χ′|≤4 by k=2 and e>2, and |χ″|≤4·4⁴+8·3³+2·2². All derivatives vanish at the boundary by exponential decay.
* Use 5√h as RMS bound. The primitive has sup at most 2h and integral norm at most 8h². Check |C|≤2²⁸⁴ h² with exp(169)<3¹⁶⁹. Then |Z|≤3h and |C_t|,|C_x|≤8192h. The time derivative error in the real field is at most 8193h. The strip, end and outside exclusions above must hold with these allowances.
* All zeros have |x|≤60h. Take M=64. Check 64h is inside the strip, using 2 atan(1/256)>1/129. On that window

      |τ| ≤ 4(64²/2+2²⁸⁴)h < 2²⁸⁷ h,
      |T_h′| ≤ 4(64+8192)h < 2¹⁶ h.

  For the derivative use |Re u_x|≤|x|. Require (64+|τ|+1)h<1 to keep the free arguments away from the other supports.

* Require |g_h′−g′|<10⁻⁶ by the upper bound

      64h + h|τ| + 2·10⁻¹⁰ + 8192h + 4096|τ| + (10/4)h|τ| + 12·2¹⁶ h.

  These terms cover Im u_x, C_x, the two F′ evaluations, the damping factor and the graph derivative. Here |U_t|<12 follows from |u_t|<1, |∂t Z₀|≤10, |C_t|≤8192h and |Z|≤3h. Oddness yields |g_h−g|≤10⁻⁶|z|.

Predict **one** zero with negative orientation for a=−1,0,1/4,2/5. Predict **three**, central positive and two outer negative, for a=21/50,1/2,1,2. For the last four, also record rigorous brackets in x/h for the outer pair. At a=1 predict .6<|x/h|<.8. The limiting central derivative changes sign at a=s/d. We make no finite-width claim at equality.

On [0,1] cut 256 equal intervals [l,b]. Let D=s−a dχ, so g=zD. First certify fixed sign away from a central zero by enclosing D with the bounds on s,d and endpoint values of χ. Permit this if D lies strictly above 10⁻⁶ or strictly below −10⁻⁶. For positive a, on all remaining intervals require

    min_bound(D)+a·.295·χ_lower(b)·2l²/(1−l²)² > 10⁻⁶.

This makes g_h strictly increasing there. Require these intervals form one consecutive group between negative and positive ranges in the three-zero case and be absent in the one-zero case. For |z|≥1 the sign of g_h is that of z. At zero use the derivative directly. Overlap of adjacent closed intervals at endpoints is deliberate.

Use rational bounds for exp(−r). For 0≤r≤2 invert the degree-20 Taylor lower sum for exp(r) and the upper sum with the tail bounded by its first term divided by 1−r/22. For r>2 allow the full range [0,1/7] by exp(2)>7. Use χ(1)=0 exactly. Apply the same series test to t₀/4 at both endpoints of its 183 bracket.

## Verification and failure

Record the analytic inequalities in `scales.csv`, the interval signs and derivative bounds in `roots.csv`, and both sets of counts in `counts.csv`. For the general construction compute p′ at every exact root for N=0,1,…,12,32 using rational products. Independently check by forming the polynomial numerator, differentiating and evaluating over the denominator. Test orientation counts and totals. For the explicit construction verify every interval, input margin and constant independently. Use the `steps.csv` and `attempts.csv` of 156 and the `boxes.csv` and `nodes.csv` of 183. A discrepancy withdraws the affected quantitative claim. The arbitrary-N statement relies on the proof for sufficiently small h depending on N. It has no common explicit width and cannot be inferred from the finite checks. No pilot trajectories were used.
