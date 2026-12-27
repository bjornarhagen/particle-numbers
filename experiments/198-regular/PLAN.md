# 198 · How much smoothness prevents extra zeros?

[192](../192-ripples/) studies small changes measured by mean square. [196](../196-cap/) adds a cap on the largest velocity change. Here we weight high frequencies more heavily instead. Can one force the full history of [194](../194-order/) while keeping even this error arbitrarily small?

Use the continuum equation, constant initial field and two-sine launch of [156](../156-persist/). Let v be the smooth complex periodic change to the initial velocity, L=8π, ω_k=2πk/L=k/4 and

    v̂_k = (1/L) ∫₀ᴸ v(x) exp(−iω_k x) dx,
    ‖v‖²_σ = Σ_k (1+ω_k²)^σ |v̂_k|².

This is a periodic Sobolev norm using mean square. Order zero measures RMS. Use the exact event (t₀,0) of [183](../183-slips/) and the cap A★=exp(t₀/4) Im u_x(t₀,0) of 196. The proof requires the complete 156 and 183 replays, the local arguments of 192, 194 and 196, and the strict incoming integral test of 196 for statements at equality.

## Predictions

* At every order σ>1/2, sufficiently small ‖v‖_σ preserves exactly one simple zero of negative orientation and eventual winding −1.
* At every order σ≤1/2 and arbitrarily small ‖v‖_σ, the number of simple zeros can be any prescribed odd positive integer. This works with odd imaginary v and even under the maximum norm cap A★. For any cap A>A★ the extra equality test of 196 is unnecessary.
* Allowing complex perturbations with the same norm and cap, one can realize **any** finite winding walk from 0 to −1 with unit steps, at distinct times as in 194. No fixed positive separation of these times is claimed.
* A strictly smaller fixed cap A<A★ rules out these additional zeros as ‖v‖_σ tends to zero for σ≥0, by the small RMS theorem of 196. We make no such inference from a negative-order norm alone.

For the first assertion, Cauchy–Schwarz on the Fourier series gives

    ‖v‖∞² ≤ [1+2·4^(2σ)(1+1/(2σ−1))] ‖v‖²_σ

by the integral tail comparison for the positive integers. Both the maximum norm and RMS tend to zero. Use any fixed positive cap below A★ in 196.

For the constructions it suffices to make the norm at order 1/2 arbitrarily small, since weights decrease at every lower order.

## An upper bound at exactly one half

Write |v|²_c=Σ_k |ω_k| |v̂_k|². We have

    ‖v‖²_{1/2} ≤ ‖v‖²_0 + |v|²_c.

For any smooth extension V(x,y), periodic in x, zero for sufficiently large y≥0 and with V(x,0)=v(x), one has

    |v|²_c ≤ (1/L) ∫₀^∞ ∫₀ᴸ (|V_x|²+|V_y|²) dx dy.

Indeed integrate |V̂_k′+|ω_k|V̂_k|²≥0 in y. The cross term integrates to −|ω_k||v̂_k|². Sum over k by Parseval. The inequality also holds for continuous extensions with square-integrable piecewise first derivatives by the same calculation. If an extension is supported in a small half-disk, scaling both coordinates by the same h leaves this Dirichlet integral unchanged. Thus simply narrowing a fixed velocity profile is insufficient as an upper-bound argument at this order.

## A slowly changing cutoff

Start from B₀(u)=3u²−2u³ on [0,1], extended by zero to the left and one to the right. Smooth by taking

    B(u)=∫ ρ(v) B₀(u−v) dv

for a nonnegative smooth bump ρ supported on [0,1] with integral one. Now B transitions on [0,2], 0≤B′≤3/2. Since B₀′ is continuous across the ends, the second derivative is the convolution of the piecewise second derivative with ρ. Jensen's inequality and integration give

    ∫ B′² ≤ ∫ B₀′² = 6/5,     ∫ B″² ≤ ∫ B₀″² = 12,
    ∫ B′ B″ = 0.

For N up steps put R=N+1 and K≥3. Set

    χ(z) = 1−B(log(|z|/R)/K)

away from zero and χ(0)=1. Then χ=1 on |z|≤R, χ=0 on |z|≥R exp(2K) and −1/2≤zχ′≤0. Write D(z)=χ(z)+zχ′(z). Regard D as a radial function of r on a half-plane. The extension D(√(x²+y²)) has Dirichlet integral

    π ∫₀^∞ r|D′(r)|² dr
      = (π/K) ∫ (B′+B″/K)²
      ≤ (π/K)(6/5+12/K²).

With two disjoint copies of height A★, even after spatial scaling, the contribution to the critical seminorm squared is therefore at most

    A★² (6/5+12/K²)/(4K).

The equality for the integral uses u=log(r/R)/K and the zero mixed integral above.

## Insert the specified zeros

First allow a cap A>A★. Use the strict construction of 196 with this χ,

    p(z)=z ∏_{j=1}^N (z²−j²)/(z²+j²),
    F(z)=A★ χ(z)(z−λp(z)),     λ>0.

The two narrow pulses are derivatives in x of the periodized primitive

    −ih [ F((x−t₀)/h)−F((x+t₀)/h) ].

Their main term is two copies of D with factors ±i A★. The other term is λ times two fixed smooth compact profiles for each choice of K,N. Any such profile has an extension of finite Dirichlet integral, for example its product with a smooth cutoff in y that equals one at zero. Shrinking each extension by h in both variables leaves this cost unchanged. Take K large first to control the main contribution. Then take λ sufficiently small and positive to control the rest, by the triangle inequality, and to leave a strict margin under A by 196. Last, shrink h to separate all supports and make the RMS arbitrarily small. In particular ensure the total RMS is below 2⁻³².

For these fixed K and λ the limiting imaginary profile has the same simple zeros 0,±1,…,±N in scaled coordinates as in 196. The compact exclusion applies even when the fixed support radius R exp(2K) is large. Shrinking h after choosing these constants gives the required integer count.

For a prescribed order add the real primitive h^(3/2) H((x−t₀)/h) from 194 with the chosen ranks H(j). The velocity has size O(√h), so its extension cost is O(h). Its maximum norm fits within the remaining strict margin and its RMS tends to zero. The motion in time of size h^(3/2) still dominates the O(h²) correction on the graph. The imaginary profile still converges in C¹ with simple roots since λ stays positive and fixed as h tends to zero. This gives the full ordered statement.

At cap **A=A★** first use the even primitive precursor in 196. Choose its plateau value c of the required sign with arbitrarily small magnitude, scaling a fixed smooth profile by c. Then the launch velocity has an extension of cost O(c²), independent of its width. The incoming integral is nonzero, so for every such c one can then choose the width small enough to lower the threshold strictly, keep the precursor under the cap and make its RMS arbitrarily small. Freeze that background. Apply the strict construction there with the original cap. Center the main and optional real perturbations at the shifted event as in 196. They can be supported in the precursor plateaus where the first velocity change vanishes. Use the triangle inequality for the Sobolev norm. The three choices, precursor, cutoff and narrow pulses, need no common quantitative width.

## Why shrinking alone can fail

Take two disjoint copies of one nonzero real compact profile F′((x−a)/h), with signs ± and the same unit complex factor, and call their sum v_h. Use the same construction with F instead of F′ to make w_h, so w_h′=v_h/h. Put A₀=∫ F² and J=∫(F′)². Fourier Cauchy–Schwarz gives

    2J/L = |(1/L) ∫ v_h conjugate(w_h′)| ≤ |v_h|_c |w_h|_c,
    |w_h|²_c ≤ ‖w_h‖₀ ‖w_h′‖₀ = 2√(A₀J)/L.

Thus |v_h|²_c ≥ (2J/L) √(J/A₀), independently of h. This explains the need to vary the cutoff or the profile as well as the width. It applies to fixed smooth compact profiles and also to the piecewise polynomial control below.

## Exact tests

* In `cap.csv` use σ=1/2+2⁻ʲ for j=1,…,12. Replace 4^(2σ) in the sufficient sup bound by 16. For input norm 1/128 expect this bound implies sup below .4 through j=7 and fails at j=8. This comparison tests only the maximum-norm estimate. The small RMS condition of 196 is separate.
* In `costs.csv` verify the cutoff integrals by exact polynomial integration. Take the conservative amplitude .407. For j=1,…,20 and j=32,64,128 seek a leading critical seminorm strictly below 2⁻ʲ/4. Predict K=4ʲ passes the upper-bound test exactly for j≥2, and K=4ʲ/2 fails it throughout where K≥3. Include K=3 as a fixed control. The upper bound is for the leading cutoff term alone. The other terms are addressed by the limiting argument.
* In `controls.csv` use F(z)=z(1−z²)² for |z|≤1 and zero elsewhere. Compute A₀ and J by two independent methods. Require the two-copy critical seminorm squared lower bound above to exceed .20 and compare RMS squared for widths h=2⁻ʲ at j=1,4,8,16,32. Use 3<π<22/7. The control is continuously differentiable and piecewise polynomial. It tests the width obstruction, without any claim about its wave dynamics.

Use independent exact arithmetic for the bounds and controls. Failed arithmetic withdraws the corresponding estimate. These checks cannot demonstrate the unrestricted theorem, which depends on the order of choices and the analytic arguments.
