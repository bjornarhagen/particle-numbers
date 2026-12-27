# 170 · What is the final shape of a protected wave?

Use the continuum equation at **any** fixed L≥25 and γ>0, in particular L=8π and L=216,

    u_tt + γu_t = u_xx + f(u),    f(u)=(1−|u|²)u,
    E = ∫ (|u_t|²/2+|u_x|²/2+(1−|u|²)²/4) dx.

Work with sufficiently regular periodic solutions as in [138](../138-refine/), including C² initial velocities and a constant initial field. Norms below use the spatial integral, without normalization. The inner product is the real part of the complex L² product.

Predict that every launch at or below E=.939 converges exponentially in H¹×L² to **one** member of the family

    Q(x) = ρ ζ∞ exp(iκx),      κ=2πm/L,      ρ=√(1−κ²),      |ζ∞|=1,

at rest, with m the launch winding. This also applies from any later time when the energy test first holds. We propose a uniform exponent and a uniform finite prefactor depending only on L and γ. The rate ε/16 below is explicit. We prove that a finite common prefactor exists, with no numerical estimate on it or on the time to reach the energy test.

## Why there is only one possible shape for each winding

The [156 radial barrier](../156-persist/PLAN.md#a-radial-barrier-on-the-shorter-ring) still holds. The reserved coefficient L/4 is at least 25/4. The integral of 1/(1−r²) on [0,.95] is below 3 by the same four-interval upper sum, so L/4−3√2>√2. Every profile with a zero costs strictly more than .939. Energy is nonincreasing, with E′=−γ‖u_t‖². Thus winding cannot change.

Let a stationary solution Q(x)=r(x) exp(iθ(x)) have energy at most .939. The positive radius r has minimum a and maximum b. The stationary equation Q″+f(Q)=0 gives constant spatial current j=r² θ′ and constant stress |Q′|²/2−(1−r²)²/4. Integration by parts against Q gives

    E(Q) = (L−∫ r⁴)/4.

This forces b>.96, since 25(1−.96⁴)/4>.939. At a maximum r″=j²/r³+(r²−1)r≤0, so b≤1.

Suppose a<b. Comparing stress at the two extrema gives

    j² = a² b² [1−(a²+b²)/2].

At the minimum j²≥a⁴(1−a²). Subtract this lower bound from the displayed value and factor out a²(b²−a²)/2. The remaining factor is 2−2a²−b²≥0. Thus |j|≥ab²/2>0. Since θ′ never changes sign, m≠0. The angular part of the energy is

    (1/2) ∫ r² (θ′)² = π m j ≥ π a b²/2 > √2 a,

using π>25/8. Add the two radial paths from a to b. With F(r)=r−r³/3, their combined gradient and potential cost is at least √2 [F(b)−F(a)]. Since F(a)≤a, the total exceeds √2 F(.96)>.939. This contradiction excludes nonconstant radius.

Constant radius gives constant phase gradient κ and radius ρ as above. The stationary energy and the range of κ obey

    E_m = L(2κ²−κ⁴)/4,        κ² < 1−.96² < .1.

Every m for which |κ|<1 and E_m≤.939 is attained by the stationary solution itself.

## Why all the low-energy waves approach this family

First establish compactness even when different launches are observed at increasingly late times. Uniform energy bounds imply uniform H¹×L² bounds. Indeed average potential bounds the L² norm of 1−|u|² and hence the mean of |u|². The spatial derivative is bounded in L². One-dimensional embedding bounds |u| uniformly. It follows that u+f(u) stays bounded in H¹ because Df is bounded on the range.

For y_tt+γ y_t−y_xx+y=F, put

    X=‖y_t‖²+‖y_x‖²+‖y‖²,
    J=X/2+(γ/2)⟨y,y_t⟩+(γ²/4)‖y‖².

The cross term has magnitude at most (‖y_t‖²+γ²‖y‖²)/4. Thus X/4≤J≤(1+γ²)X. Direct differentiation and integration by parts give

    J′ = −γX/2+⟨F,y_t+γy/2⟩
       ≤ −γX/4+(1/γ+γ/4)‖F‖².

Write u=y+z. Choose F=0 for y with the initial data of u. Then y and its velocity decay exponentially in H¹×L² with common bounds. The remainder z solves the same linear equation with zero data and forcing u+f(u). Apply the estimate to z and z_x to obtain a uniform H²×H¹ bound for (z,z_t). Spatial differentiation here can equivalently be done by finite differences and taking their limit. The equation gives a uniform L² bound on z_tt.

As in [161](../161-delay/PLAN.md#compactness-and-the-limiting-states), translate time by t_j→∞ and take a diagonal subsequence on bounded time intervals. The triples (z,z_x,z_t) are precompact at each time in L² and equicontinuous in time there. The y contribution tends uniformly to zero in the same norms. The limit is an entire solution with strong H¹×L² convergence on compact time intervals. It inherits the equation, energy identity and the same compactness for further time translates. All profiles have energy at most .939 and no zero, so the winding is fixed.

At either end of this entire solution, monotone energy has a limit. Translate to that end and again take a subsequence. Constant energy of the new limit forces stationary data by dissipation. By the classification, both ends have the **same** energy E_m. Thus the entire solution is stationary as well.

It follows that all launches at or below .939 enter and remain in any prescribed neighborhood of their stationary family after a common time depending on that neighborhood, L and γ. Otherwise choose a sequence of counterexamples observed at increasingly late times. The compactness argument would produce a stationary limit at time zero of the translates. Uniform spatial convergence and the barrier preserve the winding along the subsequence. This contradicts the positive distance from the family. No uniform initial bound on second derivatives is needed.

## Why the limiting phase settles

Set w=exp(−iκx)u and M=mean w. After a common entry time |M|>ρ/2. Put ζ=M/|M|, V=w−ρζ and write V=ζ(a+ib), using a,b now for two real functions. The mean of b is zero. Set

    P=(L/(2π))²,  X=‖V_x‖²+‖a‖²,  K=‖w_t‖²,   δ=1/(24P).

Here P>1. The first nonzero frequency gives ‖V‖²≤PX. By uniform approach to the family, we can require ‖V‖∞≤δ at every later time. Indeed the admissible m form a finite set and the map w↦M/|M| is continuous there.

The equation becomes w_tt+γw_t=w_xx+2iκw_x+(ρ²−|w|²)w. The energy above its stationary level is

    Δ = E−E_m
      = K/2 + ‖V_x‖²/2 + 2κ∫a b_x
        + ρ²‖a‖² + ρ∫ a|V|² + ∫ |V|⁴/4.

Denote by A the negative pairing of V with the right-hand side of the w equation. Equivalently it is the derivative of the spatial part of Δ under scaling V↦sV at s=1, with ζ fixed. Thus

    A = ‖V_x‖²+4κ∫a b_x+2ρ²‖a‖²+3ρ∫a|V|²+∫|V|⁴.

Use |2κ∫a b_x|≤4κ²‖a‖²+‖b_x‖²/4 and |∫a|V|²|≤δPX. The quartic integral is nonnegative and at most δ²PX. Since ρ²−4κ²=1−5κ²>1/2, these inequalities yield

    (K+X)/8 ≤ Δ ≤ 2(K+X),      A ≥ 3X/8.

Define B=⟨V,w_t⟩+γ‖V‖²/2. The average V is parallel to ζ, so ⟨V,ζ_t⟩=0. Also ⟨ζ_t,w_t⟩=L|M||ζ_t|². Consequently

    B′ = K−ρL|M||ζ_t|²−A ≤ K−3X/8,
    |B| ≤ (1+γ)P(K+X)/2.

With ε=min(γ/2,1/(8(1+γ)P)) and H=Δ+εB,

    (K+X)/16 ≤ H ≤ 3(K+X),
    H′ ≤ −(3ε/8)(K+X) ≤ −(ε/8) H.

The H¹ norm of V and the L² norm of w_t decay with exponent ε/16. This makes ‖w_t‖ integrable, so w converges in L² to a single constant of modulus ρ. Integrating the same estimate from t to infinity bounds the distance to that constant with the same exponent. The spatial derivative decays too. Undoing the fixed phase gradient gives exponential convergence in H¹×L². All bounds at entry and before it are uniform, so a common finite prefactor depending only on L and γ exists.

## Scope for earlier examples

On length 216, [147](../147-continuum/) gives continuum checkpoints at time .075 for the two engineered packets. On length 8π, [156](../156-persist/) gives one at 13 for the harmonic launch. The argument applies at these checkpoints and at every continuum checkpoint that meets the same energy bound in [160](../160-binary/), [161](../161-delay/), [167](../167-power/) or [168](../168-scale/). It requires no uniform control of the second derivatives of the fine binary profiles. It makes no claim for finite-grid windings or short rings such as [158](../158-phase/).

## Rational checks and attempted counterexamples

Store the checks in `bounds.csv`, `sectors.csv`, `rates.csv` and `controls.csv`. Use a separate implementation to verify the inequalities and the rotation and stress identities behind them. Analytic compactness and convergence still require proof review.

* Use 25/8<π<22/7. For the lower estimate use π/4=atan(1/2)+atan(1/3) and alternating sums ending at the seventh power. For the upper estimate use the positive integral in [147](../147-continuum/). Check both radius branches of the barrier, the stationary estimates, and the coefficients in the energy comparisons. Include a test of weakening the retained radius bound from .96 to .95 in the argument for angular cost. Predict that the latter fails the same check with π replaced by 25/8.
* At (L,γ)=(8π,1/2) and (216,160), predict the only allowable winding magnitudes at energy ≤.939 are {0,1} and {0,1,2,3}, respectively. Check every |κ|<1 candidate and the first excluded frequency. Record bounds on E_m and the predicted norm exponents ε/16. These exponents are lower estimates, with no claim of optimality.
* To test the damping assumption, set γ=0 and try the constant-in-space wave of amplitude √(1+ω²) rotating at ω=1/10 on length 8π. Check the equation and energy. Predict that it remains below the barrier but does not converge. Also check that choosing a single fixed reference phase in measuring perturbations fails to bound the distance to that phase in terms of Δ alone. Use the stationary constants +1 and −1.
* To test the small-gradient restriction, keep L=8π, m=3 and choose zero velocity. Perturb the corresponding stationary wave by V=(cos(x/4)−6i sin(x/4))/100 in its rotating frame, with ζ=1. Predict the perturbed wave has the same winding and **lower** energy than the stationary wave at that winding. Verify this by exact spatial averages. This would rule out local coercivity of the same energy difference at every nonvanishing stationary twist.
