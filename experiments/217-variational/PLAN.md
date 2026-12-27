# 217 · The threshold for deep negative excursions

For a purely imaginary velocity change, [214](../214-peak/) gave the inverse tolerance rate. Here we predict a **limiting constant**. It depends on an optimization over linear perturbations of the unchanged wave, even though the winding changes require a nonlinear evolution. We will bound the constant from both sides. We expect a wide gap in these first numerical bounds.

Use the exact [156](../156-persist/) continuum setup with the velocity change i b(x), b real and smooth,

    U_tt + 2α U_t = U_xx + f(U),    f(U)=(1−|U|²)U,    α=1/4,
    U(0,x)=1,   U_t(0,x)=i[2 sin(x/4)+sin(x/2)+b(x)],   x modulo 8π.

Write u for b=0. Let W be the winding at a time with no zero anywhere on the ring. For fixed 0≤σ≤1/2 and tolerance ρ use the [198](../198-regular/) Fourier normalization,

    ‖b‖_σ² = Σ_l [1+(l/4)²]^σ |b̂_l|²,       ‖b‖_σ ≤ ρ,     A=max |b|.

At σ=0 this is the RMS budget. At σ=1/2 high frequencies are penalized. The following claims concern ρ→0.

* If C<Cσ, then A≤C/ρ forbids W<−2 for all sufficiently small ρ.
* If C>Cσ, then A≤C/ρ permits **every** finite walk from 0 to −1 in unit steps with distinct simple events, for all sufficiently small ρ. The choice of how small ρ must be is independent of the walk. Resolution of the times need not be uniform.
* Consequently the infimum of ρA for reaching W<−2 tends to Cσ. So does that infimum for any fixed walk reaching W<−2. We make no claim at equality or about the best constant for a walk staying above this boundary.

We predict 0<C₀≤Cσ≤C₁/₂<4.86. All statements require the analyses of 156, [183](../183-slips/), [196](../196-cap/), 198, [199](../199-imaginary/), [209](../209-curvature/) and 214, with their relevant replays. The pulse constructions remain existence arguments with no lower bound on feature width.

## Two responses of the unchanged wave

Write (T,0) for its unique event and use the constants

    v=Re u_t(T,0)<0,    k=Re u_xx(T,0)<0,    s=Im u_x(T,0)>0,
    J(w)=−2 Re w Im w,   P=∫₀ᵀ J(u(r,T−r)) dr<0,   d=exp(−αT).

For any smooth real p let ξ be the solution of

    ξ_tt + 2αξ_t = ξ_xx + Df(u)ξ,    ξ(0,x)=0,    ξ_t(0,x)=i p(x).

Use ± subscripts inside an integral to mean evaluation at (r,±(T−r)). Define the linear functionals

    X(p) = −Im ξ(T,0)/s,
    B(p) = Re ξ_x(T,0) + k X(p),
    I(p) = ∫₀ᵀ Σ_{±} DJ(u_±)[ξ_±+X(p)u_{x,±}] dr.

Here DJ(y)[w]=−2 Im(y w). These are the moving responses from 199 extended to arbitrary directions. The unchanged u is conjugated on reflection, so Re u_x, Im u_t and Re u_tx vanish on the axis. Also the two J integrals sum to zero there for **every** upper time, using the corresponding rays. Thus no term involving the first-order time shift enters B or I. For odd p the solution ξ has the symmetry of u and B=I=X=0. We can restrict the optimization to even p, since projecting to the even part never increases the norm.

Define

    Sσ = sup { |I(p)| : ‖p‖_σ ≤ 1,  B(p)=0 },
    Cσ = |4k−2Ps| / (d Sσ).

We first take the supremum over smooth directions. The uniform estimates below show boundedness in RMS. Thus the same supremum results in the Hilbert completion by approximation, correcting B by a multiple of the constant direction and then rescaling as necessary. Indeed B(1)≠0 by 199, and the determinant there gives Sσ>0. The norm ordering gives the claimed monotonicity in σ.

## Why a deep excursion forces the slope constraint

Suppose W<−2 for perturbations with ρ tending to zero and ρA≤C fixed. Put p=b/ρ. All O and o estimates here are uniform over these smooth p. They need only ‖p‖₀≤1 and the stated peak bound for b, with no derivative bounds. For small enough ρ the 156 protection and bounds apply, so it suffices to work through time 13.

For clarity we give the uniform expansion behind the argument. The damped representation of 214 has

    Z=exp(αt)(U−u)=i/2 ∫_{x−t}^{x+t} b + D,
    D=½∫₀ᵗ ∫_{x−t+r}^{x+t−r} G(r,y) dy dr,
    G=α²Z+exp(αt)[f(U)−f(u)].

Thus Z,D_t,D_x are O(ρ). The same representation for exp(αt)ξ uses p and the source [α²+Df(u)]exp(αt)ξ. It gives ξ=O(1). Its free integral is uniformly Hölder of exponent 1/2 in space and time by Cauchy–Schwarz on the changed intervals. The double integral has bounded first derivatives by its endpoint formulas. Therefore ξ and the linear source are uniformly Hölder of exponent 1/2. Integrating that source over either bounding ray preserves this modulus, by separating the changed length from the shifted portion. Since the free term is imaginary, **real** first derivatives of ξ are also uniformly bounded and Hölder of exponent 1/2. In particular X,B,I are bounded. Subtracting ρ times the tangent equation leaves zero initial data, the same linear operator and a source of order ρ² by Taylor's formula on the common radius bound. The integral inequality and then the endpoint formulas give

    U=u+ρξ+O(ρ²)

uniformly, also for real first derivatives. No small uniform error in the derivatives of the imaginary free response is assumed.

As in 209 all zeros lie within O(ρ) of (T,0) and the real component vanishes there exactly on a smooth graph t=τ(x) with Re U_t<0. On |x|≤Lρ, for sufficiently large fixed L and small ρ, we have τ=T+O(ρ) and

    q(x)=Im U(τ(x),x)=s[x−ρ X(p)] + O(ρ^(3/2)).

This uses Im u_t(T,0)=0, smoothness of u and the uniform Hölder bound for ξ. Enlarge L before shrinking ρ to cover the bounded possible X. We can now restrict the graph to

    |x−ρX(p)| ≤ ρ^(4/3).

It contains all events strictly inside and q is negative at the left end, positive at the right. Throughout this strip

    τ′(x) = −ρ B(p)/v + O(ρ^(4/3)),

by the real derivative expansion, Re u_tx(T,0)=0 and the strip width. If τ′ never vanished, monotonicity would allow at most one component of {τ<t} contributing to the degree at any regular time as in [209](../209-curvature/PLAN.md#why-two-turns-backward-is-a-limit). W<−2 therefore forces

    B(p)=O(ρ^(1/3)),     τ′=O(ρ^(4/3)).

Subtract B(p)/B(1) times the constant direction from p. This changes both the norm and I by at most O(ρ^(1/3)), so |I(p)|≤Sσ+o(1).

## Keep the coefficient that can multiply a large peak

Evaluate all terms below at t=τ(x). Keep the **actual** samples

    b₊=b(x+t),     b₋=b(x−t),      M=(b₊+b₋)/2,     N=(b₊−b₋)/2,
    Π₊=∫₀ᵗ J(U(r,x+t−r)) dr,      Π₋=∫₀ᵗ J(U(r,x−t+r)) dr,
    R=(Π₊−Π₋)/2,    Σ=Π₊+Π₋,     V=Re U_t,   d_t=exp(−αt).

First q′=s+d_t N+o(1), since (1+A)|τ′|=o(1) uniformly. To control second derivatives we use the *perturbed* coefficient in

    G_x = [α²+Df(U)] Z_x + exp(αt)[Df(U)−Df(u)]u_x.

Here the second term is O(ρ) and Z_x is the derivative of its free term plus O(ρ). The endpoint formulas for D_xx and D_tx and D_tt=D_xx+G thus give O(1+A) bounds. Specifically

    D_xx=½∫₀ᵗ [G_x(r,x+t−r)−G_x(r,x−t+r)] dr.

Traveling samples of b cost O(ρ) after integrating their absolute values. The fixed samples give Re D_xx=(Π₊ b₊+Π₋ b₋)/4+O(ρ), since J is the real part of Df acting on i. Hence

    Re U_xx=k+d_t R N/2+d_t Σ M/4+O(ρ).

The other second derivatives of Re U are O(1+A) and enter the differentiated graph equation only with factors τ′ or τ′². Their contributions are o(1).

We need errors smaller than ρ when a term still multiplies N or M. Uniformly in the strip,

    R=P+O(ρ),     V=v+O(ρ),     Σ=ρ I(p)+o(ρ).

Indeed in the two ray integrals the smooth background sum vanishes at x=0 for every t, and x=ρX(p)+o(ρ) supplies the spatial shift term. For the first variation, changing the endpoints and ray locations by O(ρ) costs O(√ρ) before multiplying by ρ, by the Hölder estimate. The remaining Taylor error is O(ρ²). Furthermore **R and V vary by o(ρ) within the strip**. The smooth terms vary by O(ρ^(4/3)), since both x and τ vary by at most that order. The first variations are ρ times uniformly Hölder functions. Their uniform remainders are O(ρ²).

Freeze cρ=−R/(2V) at x=ρX(p). This is negative and the variation just proved costs o(ρ)·A=o(1). Thus τ″=−Re U_xx/V+o(1) gives

    τ″−cρ q′ = −(k−Ps/2)/v − [d/(4v)] ρ I(p) M + o(1).

In particular, all leading terms in N cancel. Replacing cρ by its limit at the start would only give an O(1) error. The first term on the right is strictly negative by 209. The absolute size of the second is at most d C Sσ/(4|v|)+o(1). When C<Cσ the right side is strictly negative throughout. The [209 component proof](../209-curvature/PLAN.md#why-two-turns-backward-is-a-limit) with the constant cρ then excludes W<−2. It needs no isolated-root hypothesis. This contradiction proves necessity.

## Approach the threshold from above

Choose a smooth even p with B(p)=0, ‖p‖_σ<1 and I(p)>0 close enough to Sσ that

    |4k−2Ps|/(d I(p)) < C.

For the smooth background launch b=ρp+β(ρ) impose Re w_x=0 at its moving event by varying the real constant β. The implicit function theorem of 199 applies since B(1)≠0. We have β(0)=β′(0)=0 by B(p)=0. This background leaves a fixed positive fraction of the norm budget available. Its sum of the two incoming conversion integrals at its own event is

    Iρ=ρ I(p)+o(ρ)>0.

Use all other background notation and the profiles of [214](../214-peak/PLAN.md#build-two-profiles-at-the-same-width-scale). Replace only the denominator ρ in H by Iρ, so the plateau cancellation now reads

    K z + d₁[Iρ H(z)+Q F(z)]/4 = d₁ λ L′(z)/4.

Each of the two disjoint velocity profiles has leading term a multiple of (zχ)′. Its absolute coefficient is bounded by |4K+Q S|/(d₁ Iρ)+S/d₁, where S is the perturbed imaginary slope. After multiplication by ρ the bound tends to |4k−2Ps|/(d I(p)) since Q→−2P. Thus there is a strict peak margin independent of the walk for sufficiently small ρ. The background itself costs O(ρ) in peak.

Allocate the remaining norm allowance in three equal parts. Choose the logarithmic cutoff length m=M₀ρ⁻⁴ with M₀ large enough that the leading terms use less than one part in homogeneous half-order seminorm, by 214's bound with the new coefficients. For each walk choose λ sufficiently small at fixed m to spend at most the second part on the other terms in that seminorm and at most one in additional peak. Finally shrink the width h to keep the RMS of all pulses within the last part. This works for each σ≤1/2 since the full half-order norm is bounded by the sum of its homogeneous seminorm and RMS. With all profiles fixed before shrinking h, 214's compact exclusion and limiting graph apply without further changes. They give precisely the ordered signed events. Only λ and h and the profiles themselves need depend on the walk.

## Bounding the optimization from both sides

Use the 16-slab moving determinant Δ>0 and entries B_a=B(1), B_b=B(cos x) of 199. The test direction −B_b+B_a cos x has B=0 and I=Δ. Hence

    Sσ ≥ Δ / √(B_b²+2^(σ−1) B_a²).

For the other direction consider even p with RMS≤1. Let z=ξ_t+αξ and e=(|z|²+|ξ_x|²+m²|ξ|²)/2. Here m is a positive energy parameter unrelated to the cutoff length. Use the upper and lower bounds U_j,V_j on the squared reference from step j of 156. For the unchanged u the same derivative bounds as in 156 give

    e_t−∂x Re(conj(z) ξ_x) ≤ 2λ_j e,
    λ_j = max(0, max(17/16+m²−V_j+1/64,
                      3(U_j+1/64)−17/16−m²)/(2m)−α).

This follows by bounding the mixed term between z and [α²+m²+Df(u)]ξ by its operator norm times e/m. Let Λ be the integral of the piecewise constant λ from zero. Integrate the inequality with weight exp(−2Λ) on the shrinking intervals |x|≤T−r. At the right endpoint the outward loss is (|z−ξ_x|²+m²|ξ|²)/2 and the left endpoint gives the same by reflection. The initial integral is at most 4π. Thus on the right ray alone

    ∫₀ᵀ exp(−2Λ) [|ξ_t−ξ_x+αξ|²+m²|ξ|²] dr ≤ 4π.

On that ray write u=a+i b₀ and use ξ as a two-component real vector. Let

    Z = −4∫₀ᵀ Im(u u_x) dr,   L=(−4 b₀,−4a),
    H=(17/16−3a²−b₀², −2a b₀),    D_r=exp(−α(T−r)).

Here Z,L,H are local notation for this bound. By reflection I=∫ L·ξ dr + Z X. The real spatial derivative at the event from the tangent endpoint formula is ∫ D_r H·ξ dr. Indeed the two endpoint sources have opposite real parts and the free term is imaginary. So when B=0,

    X=−∫ D_r H·ξ dr / k.

We also always have X=−∫ D_r Im(ξ_t−ξ_x+αξ) dr /s by integrating along that same ray. Combine these two expressions with weights θ and 1−θ. Writing R_j=U_j+1/64, bound the coefficients by

    F_j = 4√R_j + θ |Z/k| max(17/16,3R_j−17/16),
    G   = (1−θ)|Z/s|.

The first uses the operator norm of α²+Df(u) and D_r≤1. By weighted Cauchy–Schwarz

    Sσ² ≤ 4π Σ_{j=1}^{78} exp(2Λ(j/16)) [F_j²/m² + G²] / 16.

Use full steps for this upper bound, including the last partial time. This gives conservative bounds simultaneously at every σ.

## Calibration, tests and rejection

An exploratory binary64 calculation used prior 156,183,196,199,209 rows only. With m=3/2, 16-slab Z and θ=0,1/4,1/2,1 the cost lower bounds estimated from the cone were .000338, .000411, .000468 and .000399. One slab at θ=1/2 gave .000457. The two-mode cost upper bounds were about 4.700 and 4.854 for σ=0 and σ=1/2. This calibration selected the main comparison. The bound is deliberately loose. It will not locate an optimal waveform.

* In `cone.csv` use m=1,3/2,2,5/2. For each of the 78 steps of 156's second reference check λ_j<128 and propagate an upper bound g on exp(Λ), starting from one. At each step multiply by [(128+λ_j)/(128−λ_j)]⁴ and round up to a multiple of 2⁻⁶⁴. This uses the exponential bound in 156. Keep the squared radius R_j and both components used for F_j.
* In `bounds.csv` combine each m with θ=0,1/4,1/2,3/4,1 and Z from 199's 1- and 16-slab spatial integrals. Use the frequency-zero rows, including their spatial error bounds which already cover the final tail. Use π<22/7, |Z| bounded by four times the absolute sum of the signed spatial centers plus four times the sum of their errors. At σ=0,1/2 use weights 1/2,71/100 respectively in the two-mode denominator. Take 183's k,s, 196's d, and the eight-piece two-edge P of 209. Round upper square roots up at spacing 2⁻⁶⁴. Keep rational endpoints for Sσ, the numerator |4k−2Ps|/d, and Cσ. Also display the strongest lower bound across the chosen m,θ after testing them all. Predict the main m=3/2, θ=1/2, 16-slab lower bound exceeds .00046 and beats both θ endpoints there. Predict neither endpoint nor one slab at θ=1/2 clears .00046 at that m. Predict at least one improvement on the main comparison in the wider m,θ grid. Predict upper bounds below 4.71 and 4.86 at the two orders.
* Use `controls.csv` for these comparisons and a synthetic test of coefficient freezing. For ρ=2⁻³ʲ with j=1,…,20 take v=−3/8, P=−5/2, k=−1/2, s=1/8, d=3/10, R=P−ρ, V=v−ρ and N=1/ρ. Put c(R,V)=−R/(2V). Compare [c(R,V)−c(P,v)]dN against |(k−Ps/2)/v|. Predict it exceeds this size and tends to d(v−P)/(2v²). Compare also [c(R+ρ^(4/3),V)−c(R,V)]dN. Predict absolute value below ρ^(1/3), with the analogous strict comparison failing for the first difference. These constants test cancellation algebra. They need not describe a realizable perturbation.

Use two exact implementations. Preserve misses and distinguish a weak numerical inequality from a defect in the threshold proof. Failure of the moving determinant or cone estimate withdraws the respective numerical bound. A failure of the uniform graph expansion, the order construction, or their requirements invalidates the corresponding analytical conclusion independently of the finite tests.
