# 250 · Differentiate the moving event and its incoming ray

[249](../249-calibrated/) predicts three calibrated costs suffice if σ=L_g′/a<−2.6, where the prime is in λ=T/(4π). Here we will certify the **scalar inputs** to that test. The derivative of a norm on a triangle will still be needed. The pilot in 249 informed our magnitude forecasts. The projection intervals of [230](../230-resonance/) and [232](../232-subsequences/) informed our choices of controls.

Use exactly the [232 launch](../232-subsequences/PLAN.md#background-and-claims) and write a dot for differentiation in its first sine amplitude change c at c=0. Use the full successful replays of [156](../156-persist/) for the reference w and its complete residual, [183](../183-slips/) for the unique event at (T,0), and [189](../189-perturb/) for the sine tangent polynomial p. This includes the corrected checker and both truncation tails in 189. We use the 156 and 189 integral records. Rechecking the earlier bivariate convolutions is outside this study. Smooth dependence and the event derivative use 189, [199](../199-imaginary/) and 232. We use the higher characteristic bounds developed in [246](../246-critical/) with a different launch and tangent. We require no 246 trajectory data.

## Forecasts and negative controls

1. For nominal time D₀=4.8707084490933115 rounded to the nearest multiple of 2⁻⁴⁰, predict |T−D₀|<5·10⁻¹³. The decimal is from the old [183 pilot](../183-slips/PLAN.md). Predict −2.22<Ṫ<−2.20, with an interval of width below 10⁻⁹. Check all induction bounds for w,p below. A failed width is distinct from a failed sign.
2. Predict K∈(5.30,5.32), G∈(−7.05,−7.00), Δ∈(6.50,6.67) in the notation of [232](../232-subsequences/PLAN.md#the-cost-as-a-function-of-phase). The new Δ interval should be narrower than .05. Require the sign of b₁ and compare b₁ with the expression K d²/(4s).
3. Predict K̇∈(3.2,3.7), Ġ∈(18,19.2). As a control repeat with Ṫ set to zero in every scalar formula, including the incoming ray motion and the change in d. Predict a discrepancy exceeding 10% of the true derivative magnitude for at least one of K,G. Also drop only the movement of the incoming ray from the derivatives of its integrals, keeping Ṫ elsewhere. Predict a discrepancy above 10% in Ġ. These tests examine how much would be missed by differentiating only part of the expression. There is no prescribed sign for either control.
4. The right-ray derivative Ṗ has a shift contribution Ṫ Z/2. Check the signed identity between the integral giving P_x and that giving Z below, and require that reversing its sign gives disjoint intervals. Verify each upper-endpoint term vanishes at the event. Keep all failed forecasts. Bounds for K,G,Δ and the needed derivatives below are inputs to further work regardless of their agreement with the pilot.

## Bound the full and tangent fields

Use physical derivatives of w,p in the first 78 steps of size h=1/16, degree 16, spatial bases exp(iℓx/4), coefficients divided by S=2⁸⁰. Rate, initial data, joins and integral scales agree with the previous proofs. Read steps of the second ladder from `156-persist/steps.csv` and sine rows from `189-perturb/tangent.csv`. Check first data and every join. The integer integrals are divided by

    256 S³ lcm(1,…,49).

Write the resulting bounds on step integrals of RMS residual as I,I_p. Use the earlier U,V on |w|² and require U≤6 on these steps. Use coefficient sums as in 246 for each absolute derivative bound on a slab, with physical factors 16ᵃ times falling factorials for time and (|ℓ|/4)ᵐ for space. Denote the purely spatial bounds by W_m,P_m for w,p respectively. Write χ=∂_c u for the true tangent. Its velocity is i sin(x/4), field zero initially.

For e=u−w, e_p=χ−p, use the [156 shifted energy](../156-persist/PLAN.md#an-error-norm-that-uses-the-damping) and [246 characteristic estimates](../246-critical/PLAN.md#derivatives-through-order-three). Start all errors at zero. On each step let

    η=max(0,max(53/16−V+1/64,3(U+1/64)−53/16)/3−1/4),
    g=((128+η)/(128−η))⁴.

Require η<128. Advance Y←g(Y+I), requiring Y<1/4096 and agreement with the recorded bound. All Y and characteristic updates here are rounded upward to 2⁻¹²⁸ spacing. Write E=5Y. The disk of radius three contains the segment from w to u. Set

    K₀=27 E,
    K₁=27 d₁+18 E W₁,
    K₂=27 d₂+18 E W₂+18 d₁(2W₁+d₁)+6 E W₁².

For m=1,2,3 in order update d_m←d_m+h K_{m−1}+28·96^{m−1} I, using the latest d values. This is 246 at zero reference change. It bounds both characteristic combinations ∂ₓ^{m−1}(e_t±e_x+e/4) because the linear part of the equation factors with 1/4 shifts and the remaining force is e/16+f(u)−f(w)−residual. The spatial derivative error of order m is ≤d_m and |∂ₓ^{m−1} e_t|≤d_m+d_{m−1}/4 with d₀=E. Indeed the combinations are bounded on the full step, their sum and difference giving these two estimates. Here f(z)=(1−|z|²)z.

For e_p, the shifted linear coefficient uses Df(u). Its extra source besides the residual is (Df(u)−Df(w))p. This and its first spatial derivative have bounds

    M₀=18 E P₀,
    M₁=18 E P₁+(18 d₁+6 E W₁)P₀.

Indeed ‖D²f‖≤18, ‖D³f‖≤6 on that disk. Advance, in order,

    Y_p ← g(Y_p+I_p+h M₀),    E_p=5Y_p,
    q₁ ← q₁+h(27 E_p+M₀)+28 I_p,
    q₂ ← q₂+h[27 q₁+18(W₁+d₁)E_p+M₁]+28·96 I_p.

The two q bounds have exactly the same meaning as d₁,d₂ for the tangent. Differentiating the error source once uses ‖Df(u)‖+1/16≤27 and |u_x|≤W₁+d₁. All factors 28 and 96 cover the larger residual bandwidth 384 in physical coordinates since √769<28 and 384/4=96.

## Evaluate the moving axial event

Use exact powers of 16D₀−77 for the jets of the final polynomial at x=0. Restore the factors iᵐ from spatial differentiation. Enclose the true jets on a time interval of radius r about D₀ by adding the errors just proved plus r times the absolute next time derivative of the polynomial. Require v=Re u_t<0 throughout the previous [4.8707084490,4.8707084492] bracket using r=2·10⁻¹⁰. Bound the true Re u(D₀,0) with r=0. Divide its negative by the bracket for v to enclose T−D₀. Require the proposed bound r=5·10⁻¹³. Use that radius for all subsequent event jets. At (T,0) use

    s=Im u_x,          k=Re u_xx,          Ṫ=−Re χ/v,
    ṡ=Im(χ_x+Ṫ u_xt),    k̇=Re(χ_xx+Ṫ u_xxt).

There is no spatial displacement on this path by reflection. For d=exp(−T/4) use the degree-32 exponential series at −D₀/4 with error 2⁻⁸⁰+r/4 by the alternating bound and |d′(T)|≤1/4.

## Differentiate the integrals

On (t,T−t) use the [230 conventions](../230-resonance/PLAN.md#conventions) a=Re u, b=Im u,

    R=17/16−3a²−b²,    J=−2ab,    Q=17/16−a²−3b²,    m=exp(−t/4).

Put bars for primitives from t=0 and take all integrals from zero to T. Take

    P=∫J,     D=∫Q,    M=∫m a,    Z=−4∫Im(u u_x),
    L=∫(R J̄+J Q̄),      F=∫m(a Q̄+b J̄).

Compute the following derivatives by first holding the physical integration variable t fixed. The ray moves to the right by Ṫ per unit change of c, so the derivatives of u and u_x along it are χ+Ṫ u_x and χ_x+Ṫ u_xx. The upper-limit terms are Ṫ times the integrands at (T,0). For P,M,Z those integrands vanish **exactly** because u(T,0)=0. Thus

    Ṗ=P_c+Ṫ P_x,    P_c=−2∫Im(u χ),              P_x=−2∫(a b_x+b a_x)=Z/2,
    Ṁ=M_c+Ṫ M_x,    M_c=∫m Re χ,                 M_x=∫m a_x,
    Ż=Z_c+Ṫ Z_x,    Z_c=−4∫Im(χ u_x+u χ_x),     Z_x=−4∫Im(u_x²+u u_xx).

Here the subscripts c,x are the two specified integrals, so neither itself includes endpoint motion. We do not need derivatives of D,L,F.

## Exact polynomial quadrature with error budgets

1. On step j starting at t_j=(j−1)/16, let y=16(t−t_j). Along the **nominal** ray (t,D₀−t) form polynomials for w,w_x,w_xx,p,p_x. Use the [221 phasor](../221-adjoint/PLAN.md#the-reference-on-each-cell) at θ=(D₀−t_j)/4, degree 32 and rounding down to 2⁻⁹⁶ in each component before repeated multiplication, including the same rounding after every multiplication. Use conjugation at negative modes. The same error bound 2⁻⁸⁴ follows from |θ|<5/4 and at most 128 powers. For each term c_{kℓ} yᵏ with coefficient already scaled to true units, multiply the phasor by (iℓ/4)ᵐ for derivative order m, then by the degree-24 series of exp(−iℓ y/64). Accumulate exactly, then round each real and imaginary component coefficient down at spacing 1/S. The bound on either component error from this transformation is

       41/S + Σ |c_{kℓ}| (|ℓ|/4)ᵐ [8·2⁻⁸⁴+(|ℓ|/64)²⁵/25!].

   This uses exp(2)<8 and the Taylor remainder on the real segment. On the common time interval with the true ray, add the corresponding field error at that order and r times the next spatial derivative bound of the polynomial reference to cover the shift.
2. For m(t) multiply the degree-32 series at −t_j/4 by the degree-16 series at −y/64, rounding each resulting coefficient down at 1/S. Use error 20/S by the two Taylor bounds and rounding. Keep all products and integrals of the resulting polynomials exact.
3. Pair each real polynomial f with a uniform error e_f, and let B_f be the sum of absolute coefficients. For a sum add errors. For a real multiple scale by its absolute value. For a product use error B_f e_g+B_g e_f+e_f e_g. These rules apply throughout the true integration domain in each step. The final step contains both endpoints T and D₀, and the nominal polynomials are defined on the whole step even if D₀−t becomes slightly negative. The shift estimate still applies there.
4. Form J̄,Q̄ on each step by polynomial integration using dt=dy/16 and exact transfer of the value at the preceding endpoint. Use cumulative error h Σ e including the current step, for the corresponding integrand. For each final integral use its exact polynomial integral through D₀ with total error h Σ e+r B_last. Indeed the term with r bounds the nominal integral between the two end times. Keep radii exact internally. Record cumulative integral intervals at each step, using the end correction only on the last.

## Scalars for the next test

For G,Δ use the signs and constants of [230](../230-resonance/PLAN.md#a-two-term-expansion). Set κ=k/s and ν=Z/s. Check that s and b₁ are positive. Use

    K=(2Ps−4k)/d,   b₁=d(P/2−κ),    i₁=−2M−νd,
    b₂=d(κD/2−L/4),  i₂=F−1+νdD/2,    G=i₁/b₁,    Δ=(i₂−G b₂)/b₁.

For the derivatives take

    ḋ=−Ṫ d/4,         κ̇=(k̇−κ ṡ)/s,          ν̇=(Ż−ν ṡ)/s,
    K̇=(2Ṗs+2Pṡ−4k̇−K ḋ)/d,
    ḃ₁=ḋ(P/2−κ)+d(Ṗ/2−κ̇),    i̇₁=−2Ṁ−ν̇d−ν ḋ,
    Ġ=(i̇₁−G ḃ₁)/b₁.

Save the step ledger in `steps250.csv`, ray intervals in `rays.csv`, event jets and scalar enclosures in `bounds.csv` and margins in `controls.csv`. Use exact integer and rational operations, outward endpoints at spacing 2⁻⁸⁰ for the saved intervals and margins. For the controls on derivative changes require the separation of the intervals to exceed 10% of the largest absolute endpoint of the true derivative interval. The independent checker will recalculate all step bounds and all ray integrals, including the complete degree tails, with a separate phasor and coefficient transformation. Both scripts depend on the same earlier residual ledgers. A failure of any error proof withdraws all claims depending on it. This study alone does not determine σ.
