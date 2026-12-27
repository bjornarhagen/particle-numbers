# 151 · What if the initial velocity is entirely imaginary?

[147](../147-continuum/) supplied an orientation in the complex velocity. Can a similar construction work if we push only perpendicular to the uniform initial field, as in [133](../133-mesh/)? The following arguments predict a **barrier**. They leave open how a first zero occurs when the barrier fails. A calculation with angular modes gives a second route to the same obstruction on the actual grid.

## 1. A necessary amplitude

Use the length 216 continuum ring of [138](../138-refine/), u(0) = 1, u_t(0) = i v(x) for a real C² function v, γ > 0. If |u|² ≤ 1+γ²/4 through time t, predict that Re u is strictly positive everywhere through that time. Indeed r = exp(γt/2) Re u satisfies

    r_tt − r_xx = (1+γ²/4−|u|²) r.

Its free wave is 1+γt/2. At a first zero, the double integral over the backwards cone of the right side would be nonnegative, contradicting the zero. Thus any winding change requires a prior overshoot beyond the stated amplitude. An overshoot alone need not give a winding.

## 2. A grid version using angular modes

Use [115's centered equation](../115-protect/PLAN.md#the-recurrence) with the usual two initial layers of 133. Let h be the spatial spacing, d the time step, c = d/h, g = γd/2 < 1, p = √(1−g²), ρ = √((1−g)/(1+g)) and b = c²/p. Assume b ≤ 1. For scaled real parts rⱼ = ρ^(−j) Re uⱼ we have r₀ = 1, r₁ = 1/ρ and

    rⱼ₊₁ = 2A rⱼ − rⱼ₋₁ + Vⱼ rⱼ,
    A = (1−b)I + b(S + S⁻¹)/2,
    Vⱼ = [2(1−p) + d²(1−|uⱼ|²)]/p,

where S shifts the spatial samples by one. The free solution is 1+j(1/ρ−1). A source at step i contributes U_{j−i−1}(A) times the source at step j > i. Here U₀ = 1, U₁(x) = 2x and Uₖ₊₁(x) = 2x Uₖ(x)−Uₖ₋₁(x). We need nonnegative entries despite this subtraction.

The multiplier on angle θ is Uₖ(1−b+b cos θ). Set

    M(θ) = [  √(1−b)        √b exp(iθ) ]
           [ −√b exp(−iθ)   √(1−b)     ].

This is a unitary matrix of determinant one. The product M(θ)* M(0) has half-trace 1−b+b cos θ. On the kth symmetric tensor power its trace is Uₖ of that half-trace. To see this, write its eigenvalues as exp(±iα). In the symmetric power they are exp(i(2j−k)α) for 0 ≤ j ≤ k. Their sum obeys the U recurrence, including coincident eigenvalues by continuity. This is the [SU(2) character calculation](https://www.math.columbia.edu/~woit/notes10.pdf#page=3) familiar from angular momentum.

In the orthonormal symmetric basis with j factors of the first coordinate, let D be the action of M(0). The action of M(θ) has entry Dⱼₗ exp(i(j−l)θ), since M(θ) is conjugated by diag(exp(iθ),1). Taking the trace of the product gives

    Uₖ(1−b+b cos θ) = Σ_{j,l} |Dⱼₗ|² exp(i(l−j)θ).

All shift coefficients are therefore nonnegative, even after folding on a periodic ring. No particle spin is assigned to the field. The representation here proves positivity of a spatial propagation kernel.

It follows by induction that r stays positive while

    |uⱼ|² ≤ 1+2(1−p)/d² = 1+γ²/[2(1+p)].

The bound is at least the continuum threshold. Positive real parts at all vertices protect the entire bilinear interpolation. Check the coefficient identity exactly for k = 0,…,18 and b = 0, 1/8, 1/4, 1/2, 3/4, 7/8 and 1. Also fold each kernel onto rings of 5, 9 and 27 sites. At b = 9/8 expect a negative coefficient already at k = 1. This challenges the positivity proof, without implying that a zero must occur.

## 3. An all-time regime

Take v = γs and assume

    |s| ≤ 2.01,    |s′| ≤ .144,    |s″| ≤ .25.

This covers Im(T) from 147. It also covers the actual velocity in 133 divided by γ for γ ≥ 32. Indeed 2.235/√(466/6237) < 8.2. The quintic's first and second derivatives in the physical coordinate are bounded by (30/16)/4 and (60/4)/16, respectively. Use the original integral normalization.

### Continuum prediction for γ ≥ 32

Compare to w = 1+i(1−exp(−γt))s and take τ = 12/γ. Then |w| ≤ √(1+2.01²) < 2.25. Under |u| ≤ 2.5 we have |f(u)+w_xx| ≤ 2.5(2.5²−1)+.25 < 13.4. For zero data the damped wave kernel is positive. After multiplying by exp(γt/2), iterate the backwards cone integral with constant potential γ²/4. Every source-to-solution term is positive for a positive source. For a complex source bounded by B, the triangle inequality bounds the solution by the spatially constant response to B, at most tB/γ. Convergence of this iteration follows by bounding the nth repeated cone integral by t^(2n)/(2n)! on unit input. Thus |u−w| ≤ 12 × 13.4/γ² < .25 up to τ, closing the assumption.

At τ use [147's energy comparison](../147-continuum/PLAN.md). The error velocity and gradient cost is at most 216 × 13.4² × 12/(4γ²). The corresponding cost of w is at most 108(.144² + γ² × 2.01² × 10⁻¹⁰). The potential costs at most 54(2.5²−1)². Predict total energy below 1.7γ², using the triangle inequality on the two square roots. Thereafter there must be a point below γ/8, since staying above it costs at least 54((γ/8)²−1)². Reaching γ/2 and returning then costs at least

    √2 ∫ from γ/8 to γ/2 of (r²−1) dr > 1.7γ².

This excludes any violation of the necessary amplitude, even long after the comparison. Use inequalities valid uniformly above 32.

### Discrete prediction for 64 ≤ γ ≤ 160

Take h ≤ 1/8 dividing 216, d ≤ 1/2560 and c ≤ .8. Use n = ceil(12/(γd))+1, nd < .19. Compare with 147's free damped samples starting from 1 with velocity iγs. They have magnitude below 2.25. The same positive kernel proof applied to the scaled error bounds its magnitude by the uniform response to 13.4. In original variables the successive differences of this uniform response start at zero and obey

    Δⱼ₊₁ = [(1−g) Δⱼ + 13.4 d²]/(1+g).

Hence each increment is at most 13.4 d/γ, and .19 × 13.4/64 < .25 closes the bound up to n. The free terminal velocity and discrete gradient cost at most 108(.144²+160² × 2.01² × 10⁻¹⁰). The error ledger of 147 costs at most 216 × .19 × 13.4²/(4 × 64). The nodal potential costs at most 54(1+2.5²)². Predict Hₙ < 2900.

Apply [115's induction](../115-protect/PLAN.md#why-the-small-energy-defects-cannot-add-up-indefinitely) with H = 2900, J = 3016, a > .35. Require D < 2.4, E₀ < 3100, R₀ < 3, S₁ ≤ 20, M ≤ 21.2, λ > 1.4, γ > 8dSD/λ² and 0 < ξ < 1.04η. This would keep every layer below 32 in magnitude, closing positivity forever. No arbitrary rounding or floating-point continuation is covered by these proofs.

## 4. Numerical controls

* For projection of 147 use the positive first interval, gap 8, and both signs of the second. Compare v = iγ Im(T) with 147's v = γ(T−1.01). Take γ = 64 and 160, h = 1/8 and d = 1/2560. Measure through n as defined above. Predict the projected fields stay strictly in the right half-plane. Predict the complex-velocity examples reach the intended winding at n, even though the amplitude threshold is never exceeded. This would test the need for the velocity hypothesis. The 147 proof used γ = 160 only.
* For the physical speed of A and P from 138 hold v fixed while changing γ to .061, .5, 2, 8 and 32. Use h = 1/16, d = 1/40 through time 120. Compare initial and final winding and record the first layer exceeding the discrete amplitude threshold, first nonpositive real part and first nonzero winding. Expect the original late loss at .061, at least one overshoot without any nonzero sampled winding, and no loss of positivity at 32. This is a numerical comparison outside the fine-time guarantee. A first nonpositive real part without an earlier overshoot on a pure kick contradicts the exact implication if verified with sufficient numerical accuracy.

Use midpoint spatial samples. Save `bounds.csv` with rational inequalities, `controls.csv` with exact kernel comparisons and `trials.csv` with numerical observations. Independently check all three, keeping the mathematical arguments distinct from finite tests.
