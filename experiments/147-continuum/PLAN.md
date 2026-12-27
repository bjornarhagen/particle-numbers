# 147 · Can a launch with two zero windings create a permanent integer?

[138](../138-refine/) gives a sufficient condition for agreement between the continuum and fine grids. We still lack a rigorous continuum energy at late time for the original marks. Here change the question to an **engineered example**. Can we certify a nonzero permanent integer starting at time zero in the same wave equation, with a spatially constant initial field and a nonvanishing velocity whose winding is also zero?

Keep the periodic length L = 216 and the continuum equation u_tt + γu_t = u_xx + f(u) with f(u) = (1−|u|²)u. Change damping to γ = 160 and allow complex initial velocities. We deliberately supply oriented loops in velocity space. A proof here would not establish the winding of [133](../133-mesh/), a continuum selection rule for binary marks, or spontaneous creation of orientation.

## A target and a launch

Choose two intervals of width 96 on the ring, each with orientation σ = −1, 0 or +1. Their interiors are disjoint. In each interval with fractional position s put

    F(s) = 35s⁴−84s⁵+70s⁶−20s⁷,   F′(s) = 140s³(1−s)³,
    T(x) = exp(2πi σ F(s)).

Set T = 1 elsewhere. Since the first three derivatives of F vanish at both ends, T is C³. It has winding σ₁+σ₂. Start the actual wave at

    u(0,x) = 1,   u_t(0,x) = γ (T(x)−a),   a = 101/100.

The real velocity component is everywhere strictly negative. Both initial curves have winding zero. Flipping an orientation conjugates the velocity on that interval, preserving the pointwise speed. Since F(1−s) = 1−F(s), this flip is also a reflection of velocity values in that interval. Thus the entire distribution of complex velocities stays the same, and the initial charge ∫ Im(conj(u)u_t) dx vanishes. These claims about distributions hold on the continuum and on reflection-aligned sample grids. They concern the initial data.

Predict **permanent winding σ₁+σ₂** from time τ = 12/γ onward in the continuum. In particular, for two active intervals the same pointwise speeds, same velocity distribution and same two initial windings are compatible with three answers −2, 0 and +2.

## A bound starting from the continuum launch

Global classical continuation follows as in [138](../138-refine/README.md#smoothness-and-the-reach-of-the-pulses). Compare u with the free local damped motion

    w = 1 + (1−exp(−γt))(T−a),     e = u−w.

For G = (‖e_t‖²+‖e_x‖²)/2 in spatial L², the initial value is zero. Pairing the error equation with e_t and completing the square yields

    G′ ≤ ‖f(u)+w_xx‖²/(4γ).

The following budgets are chosen before running the tests. Check each inequality with rational bounds. Use π < 22/7 and exp(−12) < 10⁻⁵. The latter follows by summing the positive series for exp(12) through degree 30. The loose time cap t ≤ .076 includes the discrete comparisons.

* Since F′ ≤ 140/64 and |F″| ≤ 420/16, get ‖T_xx‖∞ < .04 and ‖T_x‖∞ < .144. The gradient cost P = ‖T_x‖²/2 is below .672 even for two active intervals. Use ∫₀¹ F′² ds = 19600 (6!)²/13!.
* While |u| ≤ 1.1, |f(u)| ≤ max(2/(3√3),1.1(1.1²−1)) < .39. Thus G ≤ 216 × .43² × .076/(4γ) < .0048. The error velocity and derivative have norms below .164 even if their squared bound 2G is divided by .36, a loss reserved for the discrete estimate. Consequently ‖e‖ < .013 and

      ‖e‖∞² ≤ ‖e‖²/L + 2 ‖e‖ ‖e_x‖ < .066².

  This follows by integrating the derivative of |e|² from a point of at most average squared modulus. Since |w| ≤ 1.01, this closes the assumption by continuity.
* At τ, ‖w−T‖∞ ≤ .01+2.01 × 10⁻⁵ < .012. Allow .012 also for the discrete reference. Then u is within .078 of T pointwise and within .19 in L². The kinetic energy of w is below .0012 and its gradient cost at most P. By the triangle inequality the full energy is bounded by

      (√(.672+.0012) + √.0048)² + (2.1 × .19/2)² < .84.

  The second term controls the potential using |T| = 1. This energy excludes all future zeros by [138's radial argument](../138-refine/README.md#why-the-winding-can-survive-for-all-future-times).

## An explicit family of grids

Test a stronger guarantee for the [115 centered update](../115-protect/PLAN.md#the-recurrence) in exact arithmetic. Use h ≤ 1/8 dividing 216, 0 < d ≤ 1/2560 and c = d/h ≤ .8. Sample the same initial profile at any uniform offset. Set u₀ = 1 and u₋₁ = 1−d(1+γd/2)u_t(0). Predict the same permanent winding from step n = ceil(τ/d)+1. No claim is made for arbitrary rounded continuations.

With g = γd/2 and ρ = (1−g)/(1+g), the free damped reference is

    wⱼ = 1 + (1−g²)(1−ρʲ)(T−a),   j ≥ 0.

The full and free first layers coincide. The same bound .04 holds for |Δₕ wⱼ| by writing each second difference as a weighted mean of the continuum second derivative. Write eⱼ = uⱼ−wⱼ, vⱼ = (eⱼ−eⱼ₋₁)/d, zⱼ = (vⱼ₊₁+vⱼ)/2 and mⱼ = (eⱼ+eⱼ₋₁)/2. Use the h-weighted real inner product. The quadratic error ledger

    Dⱼ = (‖vⱼ‖² + ⟨∇ₕeⱼ,∇ₕeⱼ₋₁⟩)/2
       ≥ [(1−c²)‖vⱼ‖²+‖∇ₕmⱼ‖²]/2

starts at D₁ = 0. This uses ‖∇ₕv‖ ≤ 2‖v‖/h. Pair the residual equation with d zⱼ to obtain

    Dⱼ₊₁ − Dⱼ ≤ d ‖f(uⱼ)+Δₕ wⱼ‖²/(4γ).

Both ‖vⱼ‖ and ‖∇ₕeⱼ‖ are bounded by √(2Dⱼ/(1−c²)), the latter by Cauchy–Schwarz on ∇ₕmⱼ + (d/2)∇ₕvⱼ. Since nd ≤ τ+2d < .076, the continuum budgets for D, velocity, derivative and displacement apply. For the pointwise bound use the piecewise linear interpolant, whose L² norm is at most the weighted vertex norm and whose derivative has exactly the difference norm. This closes induction using only uⱼ on the right.

Since ρ ≤ exp(−γd), both terminal references wₙ₋₁ and wₙ are within .01+2.01(g²+10⁻⁵) < .012 of T at the vertices. The free final velocity is γ(1−g)ρⁿ⁻¹(T−a), with the same kinetic budget. The sampled gradient cost is bounded by its integral by Cauchy–Schwarz. The 115 half-step energy H consists of the quadratic form D on the actual layers, minus d² times their velocity norm squared divided by four, plus h Σ |1−conj(uₙ₋₁)uₙ|²/4. Use the triangle inequality in the positive D norm. The nodal potential factor has norm at most .19 + 1.1 × .19 by inserting T. Thus H < .84. On each chord the interpolation of T is within h × .144 of T, ensuring the same winding on both terminal polygons.

For [115's induction](../115-protect/PLAN.md#why-the-small-energy-defects-cannot-add-up-indefinitely) take H = .84 and J = 1.04 H. Require a₀ = 1−c²−d²/2 > .35 and step bound D = √(2d²J/(a₀h)) < .04. Bound E₀ ≤ .88 by the midpoint estimate there, using d²/√h ≤ d√(cd). In its radial test take S₁ = 2, giving M ≤ 2.02. Check the inequalities for positive λ and η, ξ < 1.04η and γ > 8dSD/λ². The result keeps every midpoint polygon below .88 in spatial energy. Reaching radius .02 from .9 and returning costs at least √2 ∫ from .02 to .9 of (1−s²) ds > .88, and staying below .9 everywhere costs even more. Each actual segment lies within D/2 of its midpoint. This would exclude all later zeros.

## Controls and new numerical forecasts

Keep the physical launch fixed while changing d. At γd = 2 the update discards the previous layer and the uniform field stays at 1 forever. Thus even this construction should fail on a specific grid outside the guarantee. For 0 < γd < 2, dropping ρⁿ from the reference gives a circle through the origin at

    γd = 2√(a/(1+a)).

As a separate numerical prediction at step n, expect the intended sum below this threshold and zero above it. Half-step energy and permanence are open in this comparison outside the proved region. The reference ignores the nonlinear and spatial forces. A measurement that contradicts the threshold would reject the simplified forecast.

Use h = 1/8 and 1/16 with the point offset h/2. Start the first interval at 0 and the second at 96 plus a gap of 0,8,16 or 24. For d = 1/2560 use all nine orientation pairs on both grids at every gap. Also use two positive packets, gap 8, on each mesh at γd = 1, 1.4, 1.417, 1.418, 1.45, 1.75, 2. Check the integer at n and both input windings. Require the terminal minimum chord above .8 and H below .84 for the fine-time runs. For all cases retain the measured values. Check the reflection identities for aligned samples and the exact charge cancellation independently of rounding. Record the numerical comparison to the simplified forecast separately from the theorem.

Save `bounds.csv` with rational witnesses, `grid.csv` with the discrete parameter checks and `trials.csv` with the numerical measurements. Independently recompute all inequalities and finite trials. The derivation itself requires review beyond the arithmetic checks.
