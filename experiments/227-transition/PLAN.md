# 227 · How close to one half must the order be?

Use the [217](../217-variational/) periodic wave with smooth real b,

    U_tt + 2α U_t = U_xx + f(U),     f(U)=(1−|U|²)U,    α=1/4,
    U(0,x)=1,    U_t(0,x)=i[2 sin(x/4)+sin(x/2)+b(x)],    x modulo 8π.
    ‖b‖²_σ = Σ_j (1+j²/16)^σ |b̂_j|² ≤ ρ²,      A=max |b|.

At fixed σ>1/2 small enough ρ preserves the single original crossing. At σ=1/2 every finite unit-step winding walk from 0 to −1 is possible, even with A=O(1/ρ). See [198](../198-regular/), [214](../214-peak/) and [217](../217-variational/). We test how quickly σ must approach one half to permit a **deep negative excursion**, W<−2 at any time with no field zero. Assume all their earlier prerequisites, including [156](../156-persist/)'s permanent −1 after time 13 for sufficiently small RMS.

## Predictions

Let S=S₁/₂, C=C₁/₂ from 217, with enclosures in [225](../225-halforder/). Along any sequence

    ρ→0,    σ=1/2+δ,    δ≥0,    δ/ρ⁴→ℓ in [0,∞],

put

    ℓ★=1/(2C²),    x₊(ℓ)=√[(1+√(1−2ℓ C²))/2]    for ℓ≤ℓ★.

* If ℓ>ℓ★, sufficiently small ρ rules out W<−2, without an extra peak constraint.
* If ℓ<ℓ★, the infimum of ρA to attain W<−2 tends to **C/x₊(ℓ)**. This is also the limit for realizing any fixed finite unit-step walk from 0 to −1 visiting W<−2, with distinct simple events. For every fixed walk the upper construction works, whether or not it visits W<−2.
* If ℓ=ℓ★, any such excursions require liminf ρA≥C√2 along the successful subsequence. We make no assertion of existence there.

The extra cost arises because the smooth part of the perturbation must change how the two incoming rays affect the field. It leaves less norm available for the two large values sampled on those same rays. No fixed temporal or spatial resolution is assumed.

## Lower bound from the two samples

Use the unchanged wave u and the notation of [217](../217-variational/PLAN.md). Its sole event is (T₀,0), with v=Re u_t<0, k=Re u_xx<0 and s=Im u_x>0. Use

    J(y)=−2 Re y Im y,   P=∫₀ᵀ⁰ J(u(r,T₀−r)) dr<0,   d=exp(−αT₀),
    4k−2Ps<0,    CS=|4k−2Ps|/d.

For the tangent ξ_p to initial velocity change i p, put

    X(p)=−Im ξ_p(T₀,0)/s,   B(p)=Re ∂x ξ_p(T₀,0)+kX(p),
    U₁(p)=∫₀ᵀ⁰ Σ_± DJ(u_±)[ξ_{p,±}] dr,
    Z=∫₀ᵀ⁰ Σ_± DJ(u_±)[u_{x,±}] dr,   I(p)=U₁(p)+Z X(p).

Here ± denote points (r,±(T₀−r)). These responses are bounded linear functionals of p in RMS and vanish for odd p. We use B(1)≠0 and the supremum S of |I(p)| on B(p)=0, ‖p‖₁/₂≤1, which is positive.

For δ>0 let c_j=(1+j²/16)^(−1/2−δ) and K(y)=Σ_j c_j exp(ijy/4). Then A≤ρ√K(0) by Cauchy–Schwarz. For 0<δ≤1/2,

    K(0)=4/δ+O(1).

Indeed compare c_j for j≥1 with 4^(1+2δ)j^(−1−2δ). Their differences are bounded by a constant times j⁻³, and the decreasing power sum differs from its integral on [1,∞) by at most one. For δ bounded below away from zero, K(0) stays bounded by monotonicity. If ℓ=∞ this gives ρA→0, which excludes deep excursions by 217 at order 1/2.

Take ℓ finite. We can restrict to bounded ρA. This is automatic at ℓ>0. At ℓ=0 only subsequences with bounded cost need examination for a lower bound. Write p_ρ=b/ρ and suppose W<−2. On the graph t=τ(x) of the real zero in the strip |x−ρX(p_ρ)|≤ρ^(4/3) use

    M(x)=[b(x+τ(x))+b(x−τ(x))]/2.

The uniform estimates in 217 give

    B(p_ρ)=O(ρ^(1/3)),    ρ sup |M| |I(p_ρ)| ≥ CS−o(1).

Indeed its curvature formula would otherwise force strict decrease of τ′−c_ρ q throughout that strip along a subsequence, where q is the imaginary component on the graph. The [209 component argument](../209-curvature/PLAN.md#why-two-turns-backward-is-a-limit) would then give W≥−2. The proof uses only the RMS and peak bounds. No simplicity or isolation of zeros is required.

Pass to a subsequence along the lower limit of the cost, with p_ρ weakly convergent at order 1/2 to p. Then B(p)=0 and I(p_ρ)→I(p). Write x=‖p‖₁/₂≤1. Thus |I(p)|≤S x and

    C ≤ x liminf ρ sup |M| ≤ x liminf ρA.

At ℓ=0 this suffices. For 0<ℓ<∞, evaluation at the average of the two sites has squared dual norm at order σ exactly

    [K(0)+K(2τ)]/2 = (2+o(1))/δ.

The sites stay apart modulo 8π since τ→T₀. Away from zero, K is uniformly bounded by summation by parts, since c_j decreases and the partial sums of exponentials are bounded there. Split p_ρ at any fixed frequency m. The modes through m contribute o(1) to ρM because they carry a factor ρ². Above m the available squared norm at order σ is at most 1−‖p_{≤m}‖²₁/₂+o(1). Apply the dual bound and then send m to infinity. This gives

    C ≤ x √[(2/ℓ)(1−x²)],       ℓ C² ≤ 2 x²(1−x²).

The right side reaches at most 1/2 and admissibility requires x≤x₊. This proves all the lower claims, including at the boundary.

## Placing two large samples at a moving event

Fix ℓ<ℓ★ and c>C/x₊. Take x slightly below x₊ with x²+ℓ(C/x)²/2<1 and C/x<c. By 217 choose smooth even p of norm x at order 1/2 with B(p)=0 and I(p)>0 close enough to S x that

    a₀=|4k−2Ps|/(d I(p))<c,    x²+ℓ a₀²/2<1.

For a fixed L>0 take N=ceil(exp(L/ρ⁴)). Use K_N formed by summing c_j exp(ijy/4) for |j|≤N, allowing δ=0. The same integral comparison gives

    ρ⁴ K_N(0) → D_L = 4(1−exp(−2ℓ L))/ℓ   for ℓ>0,   D_L=8L for ℓ=0.

The integral of t^(−1−2δ) from 1 to N is log N times a continuous function of δ log N, also at zero. Fix L large enough that x²+2a₀²/D_L<1. Uniformly for 0<|y|≤4π,

    |K_N(y)|+|K_N′(y)| ≤ const/|y|,     ‖K_N‖₀=O(1).

The derivative estimate follows by the same summation by parts, since j c_j for j≥1 is unimodal and bounded by 4, hence has bounded total variation even after truncation. The RMS follows by summing c_j².

Set (T,X)=(T₀+ρt,ρz). With four real parameters t,z,β,a in a bounded region launch the wave w with

    b₀(y) = ρ(p(y)+β) + a [K_N(y−X−T)+K_N(y−X+T)] / [ρ K_N(0)].

The term with the kernels has RMS O(ρ³). Its peak is at most |a|/ρ+O(ρ³) since at least one kernel is sampled away from its center and |K_N|≤K_N(0). Its squared norm at order σ is exactly

    2a²[1+K_N(2T)/K_N(0)] / [ρ² K_N(0)].

The cross inner product with ρ(p+β) is O(ρ⁴), by the two truncated Fourier evaluations of the smooth p+β. Thus the squared norm of b₀ divided by ρ² tends uniformly to ‖p+β‖²₁/₂+2a²/D_L. We have strict cost and norm margins near β=0,a=a₀.

At (T,X) put

    K₁=Re w_xx,    S₁=Im w_x,    V=Re w_t,    d₁=exp(−αT),
    Π_±=∫₀ᵀ J(w(r,X±(T−r))) dr,    R=(Π₊−Π₋)/2,    Σ=Π₊+Π₋.

We impose four exact equations. The left sides form a continuous map F_ρ of the parameters,

    Re w(T,X)/ρ = 0,        Im w(T,X)/ρ = 0,
    Re w_x(T,X)/ρ = 0,      4K₁−2R S₁ = 0.

The last condition removes the leading curvature cost of the finer pulses that will set the event order. The uniform limit F of these left sides is

    vt + Re ξ_{p+β}(T₀,0),       sz + Im ξ_{p+β}(T₀,0),
    kz + Re ∂x ξ_{p+β}(T₀,0),    4k−2Ps + d a [U₁(p+β)+Zz].

To see this, use the tangent expansion of 217 for the field and its first real derivatives. The kernels enter those estimates only via RMS and so contribute o(ρ). Symmetry gives Im u_t=Re u_x=Re u_tx=0 on the axis. The same expansion gives R→P and Σ=ρ[U₁(p+β)+Zz]+o(ρ), since the unchanged ray sum vanishes at X=0 for every T. At X±T both kernel sums are **equal** by evenness. With M,D the average and half difference of the two b₀ values, M=a/ρ+O(ρ) and D=O(ρ). The endpoint identities of 217 give

    S₁=s+d₁ D+O(ρ),     K₁=k+d₁ R D/2 + d₁ Σ M/4 + O(ρ).

These field identities hold before restricting to a real-zero graph, throughout an O(ρ) neighborhood of (T₀,0). They only use actual endpoint samples and RMS bounds on traveling terms.

Eliminating z in F makes the third coordinate B(p+β), so β=0 by B(1)≠0. Then z=X(p), the first coordinate determines t and the fourth gives a=a₀. The same elimination shows the Jacobian is invertible because v,s,B(1),I(p) are nonzero. Choose a small closed ball about zero in the range of the local inverse chart for F. For sufficiently small ρ, y↦(F−F_ρ)(F⁻¹(y)) maps the ball continuously into itself by uniform convergence. Brouwer's theorem gives a fixed point, hence an exact root of F_ρ tending to the limiting root. This argument needs no bound on derivatives of F_ρ with respect to moving the kernel centers. We obtain Σ=ρ I(p)+o(ρ)>0, with V→v and S₁→s.

## The wave with these samples has only one event

By 217 every candidate zero lies in |y−ρX(b₀/ρ)|≤ρ^(4/3) on the real graph t=τ(y) and |X−ρX(b₀/ρ)|=O(ρ^(3/2)) since (T,X) is an event. Restrict to |r|=|y−X|≤2ρ^(4/3). The real slope vanishes at X. The first-derivative expansion of 217 varies by O(ρ^(4/3)) across this enlarged strip. Indeed the unchanged term is smooth, τ′=O(ρ) already, and the first variation has a uniform half-Hölder bound before multiplication by ρ. Thus

    τ′=O(ρ^(4/3)),    |τ(y)−T|=O(ρ^(4/3)|r|).

In the difference of b₀(y±τ(y)) the centered kernels have arguments r±(τ(y)−T). Their difference before scaling is O(ρ^(4/3)), using |y K_N′(y)| bounded near zero, and vanishes at r=0. The other kernel arguments stay uniformly separated from zero. Thus the half difference of the actual b₀ samples is O(ρ). The imaginary graph derivative is s+o(1), since the additional time derivative contribution is O((1+1/ρ)|τ′|)=o(1). There is only one zero and the imaginary graph has magnitude at least s|r|/2 on the enlarged strip.

## Spend a smaller amount on the order

Fix the walk and call its number of upward steps n. As in [214](../214-peak/PLAN.md#build-two-profiles-at-the-same-width-scale) assign spatial labels j=−n,…,n of signs −(−1)^(n−|j|) to steps of the corresponding sign. Give each label its time rank r_j. Fix a smooth compactly supported function L₁ with L₁(j)=r_j. Use

    p₁(z)=z ∏_{j=1}ⁿ (z²−j²)/(z²+j²),
    m=ρ⁻³,    λ=ρ³,    Q=Π₋−Π₊=−2R.

Take the [198 logarithmic cutoff](../198-regular/PLAN.md#a-slowly-changing-cutoff) χ with plateau radius n+1 and length parameter m. Use profiles

    F₁=(S₁/d₁)χ(z)[z−λp₁(z)],
    H=[−(4K₁/d₁) z χ(z)−Q F₁+λ L₁′]/Σ
     =(λ/Σ)[Q(S₁/d₁)χ(z)p₁(z)+L₁′].

The last equality uses the exact fourth equation above. For h=N⁻ᴹ with a sufficiently large fixed M, add real velocity change η to b₀, where η is the spatial derivative of the periodized primitive

    h[H(z₊)+H(z₋)−F₁(z₊)+F₁(z₋)],     z_±=(y−X∓T)/h.

The two copies are disjoint, since their unscaled support radius is at most a constant times exp(2m)=N^o(1) and 2T stays away from multiples of the period. They overlap the kernels in b₀. We use the triangle inequality for their additional cost.

The peak of η is bounded independently of ρ. Indeed |(zχ)′|≤1, λ/Σ=O(ρ²) and p₁−z=O(1/z) at infinity with bounded first derivative. Each scaled copy of (zχ)′ has homogeneous half-order seminorm O(m⁻¹ᐟ²) by 198. For the remainder (χ(p₁−z))′, both it and its derivative have bounded L² norms before scaling, by rational decay and uniform bounds on χ and its first two derivatives. Its scaled homogeneous seminorm stays bounded by Fourier Cauchy–Schwarz, since its square is at most RMS times derivative RMS. The same holds for L₁″. Thus

    ‖η‖₀ ≤ √h N^o(1),    ‖η‖₁/₂=O(ρ^(3/2)),    ‖η‖₁ ≤ h^(−1/2) N^o(1).

All fixed-order profile derivatives and their supports are bounded by N^o(1) before scaling. By interpolation,

    ‖η‖_σ ≤ ‖η‖₁/₂^(1−2δ) ‖η‖₁^(2δ) = o(ρ),

since δ log(1/h) stays bounded. Thus adding η preserves both strict margins, for any fixed M>0.

## Uniform error through the second scale

Here the width h cannot be sent to zero freely after fixing all profiles. We show that one sufficiently large **fixed** M works. For clarity write E=N^o(1) for factors bounded by every fixed positive power of N eventually, and D=N^O(1) for bounds with a fixed polynomial exponent independent of M. These can change between estimates. We take M larger than all finitely many such exponents in errors hD below. Then hD=o(ρ^a) for every fixed a>0.

On [0,13] all derivatives through order three of w have bounds D. Indeed the kernel is a trigonometric polynomial through N, with coefficients bounded by powers of N. The smooth initial part has uniform fixed-order bounds. In the damped integral representation, differentiate in space up to three times. The highest derivative enters linearly with bounded coefficient since |w|≤7. By induction the remaining products have bounds D, so the integral inequality gives D for the next spatial derivative. Endpoint formulas give one time derivative with up to two spatial derivatives, and the equation gives the rest. Also |Im w_t|≤O(1/ρ) by the first endpoint identity for b₀.

For the final wave U use the [214 representation](../214-peak/PLAN.md#check-the-limiting-graph-and-the-order) relative to w,

    exp(αt)(U−w)=Z₀+C₁,

where Z₀ is i times half the difference of the new primitive at y+t and y−t. Its maximum is O(hE) and the spatial integral of its magnitude is O(h²E). The cone remainder has C₁=O(h²E), C₁,t and C₁,y both O(hE) by 214. This uses the common bound on the wave and the integration interval, independently of derivatives of w.

All events of U still lie in the enlarged strip around X. Indeed the center ρX(b₀/ρ) in 217 changes by O(‖η‖₀), negligible compared with ρ^(4/3). In this strip the real graph t=T_h(y) differs from τ(y) by O(h²E) since the free term is imaginary and the time derivative stays strictly negative. Therefore the imaginary graphs differ by O(hE), using the bound on Im w_t. The slope estimate for w restricts all candidates to |y−X|≤hE.

Throughout this last interval, enlarged to include the scaled plateau, put z=(y−X)/h. Taylor expansion at (T,X) of w and the bounds on C₁ give

    T_h=T+O(h²D),    T_h′=O(hD).

Here Re w_x(T,X)=0. Hence (T_h−T)/h and its z derivative are O(hD). Using the endpoint arguments z±(T_h−T)/h in Z₀, the other copies stay away. The two H terms cancel to leading order. We obtain uniformly for all candidates and intervening z,

    Im U(T_h(X+hz),X+hz)/h
      = S₁[(1−χ)z+λχp₁(z)] + O(hD)

also for the first z derivative. The remainder follows by Taylor bounds D for w, the profile derivative bounds E through order two, and the first derivative bounds on C₁. On the plateau this gives one simple root near each j, with scaled error O(hD/λ), and no others. Outside it, p₁ and z have the same strict sign and magnitudes bounded below, so the leading magnitude is bounded below by a positive constant times λ. Thus no candidates are lost as the scaled interval grows.

To determine the times, evaluate the two source rays of C₁,y/h at these graph points on the plateau. The free terms Z₀/h there are i(H−F₁)/2 and −i(H+F₁)/2 up to O(hD), except on intervals of total length O(hE). Indeed the fixed endpoint arguments shift by O(hD), and the other arguments travel at speed two. They can hit a copy only within O(hE) of the ends, since 2T<8π. On those intervals the scaled source is bounded by O(E). The wave w on the rays differs from its values on the reference rays from (T,X) by O(hD). Replacing the source by its linear action on Z₀ costs O(hE) after dividing by h, by Taylor's formula and the bound on C₁. The real contribution of the linear action on i is J(w). Thus, including the endpoint factor and the opposite signs of the rays,

    Re C₁,y/h = [Σ H+Q F₁]/4 + O(hD),
    T_h′(X+hz)/h = −[K₁ z+d₁(Σ H+Q F₁)/4]/V + O(hD)
                  = −d₁ λ L₁′(z)/(4V) + O(hD).

The denominator replacement uses Re U_t=V+O(hD), with V bounded away from zero. Each displayed error uses only finitely many products of profile and wave bounds and divisions by quantities bounded away from zero, apart from explicit scales and factors polynomial in 1/ρ. None of their polynomial exponents require M to vary. Integrating between roots gives time differences divided by h² equal to −d₁λ/(4V) times the rank difference plus o(λ). The factor is positive and comparable to λ. Signs follow from the spatial root derivatives and V<0 as in 214. This gives the entire ordered walk and concludes the upper proof.

## Exact comparisons and rejection

* Read the order-64 cost endpoints from 225. In `costs.csv` enclose ℓ★ and the normalized cost factor 1/x₊ at ℓ/ℓ★=0,1/4,1/2,3/4,1. Also enclose C/x₊ at these points, with the last row marked as a necessary bound only. Predict .145<ℓ★<.212 and an increase in the factor at each step. At twice ℓ★ the budget inequality must be impossible. Check the maximizer at x²=1/2 and include the alternative calculation dropping the factor 1/2 in the kernel norm of the pair. It should incorrectly permit 3ℓ★/2 at the same x.
* In `kernels.csv` use σ=1/2,3/4 and N=8,64,512,4096. Compute K_N(0) and K_N(4π) for two antipodal sites, and the squared norm cost of two prescribed equal unit values divided by the cost for just one. The ratio is 2K_N(0)/(K_N(0)+K_N(4π)) by inverting the two-point Gram matrix. Check by the even-mode sum, since averaging the two evaluations removes the odd modes. These sites are a control for separation, distinct from the actual samples at distance 2T near the event. Expect |K_N(4π)|<1 and ratio strictly between 1.8 and 2.2 throughout. A sufficient comparison using K_N(0)>11 alone should fail only at N=8 for σ=3/4. Verify j c_j has total variation ≤8 from zero through N and back to zero using its maximum and monotonicity on each side.
* Use two independent rational implementations, with roots bracketed on the grid 2⁻⁹⁶. Include the comparisons in `controls.csv`. A failed numerical forecast stays a miss. The finite controls do not assert convergence, prove the wave estimates or resolve pulse widths. Failure of 225's cost interval affects the numerical bounds. Failure of 217's curvature expansion or the moving two-site estimate withdraws the obstruction. Failure of the parameter matching, derivative uniformity, secondary norm cost or event ordering withdraws the corresponding construction.
