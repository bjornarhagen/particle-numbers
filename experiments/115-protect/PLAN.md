# 115 · Can the numerical wave protect its own winding forever?

[106](../106-barriers/) protected a specified continuum restart. Here the evolution after a checkpoint is the **exact-arithmetic discrete update of [72](../72-slips/)**, starting with two adjacent time layers. The aim is a sufficient condition checked once that excludes all subsequent zeros, even between layers under linear interpolation. The condition can fail on a safe trajectory. We do not assume that floating-point rounding obeys the exact update.

The proof and rules below precede the new runs. Preliminary calculations on archived summaries suggested that the stronger rule could cover all 78 old states of 72 and all 1,248 shorter-time-step cases of [103](../103-neighborhoods/). Those are verification tests. The new checkpoint times and measurements are prospective.

## The recurrence

Let uᵢ be a complex-valued field on a periodic grid with spacing h and length L. Define

    vᵢ = (uᵢ − uᵢ₋₁)/d,     zᵢ = (vᵢ₊₁ + vᵢ)/2,     wᵢ = (uᵢ + uᵢ₋₁)/2,
    Fᵢ = 1−|uᵢ|²,             f(u) = (1−|u|²)u.

The update is (vᵢ₊₁−vᵢ)/d + γzᵢ = Δₕuᵢ + f(uᵢ), where Δₕ uses the nearest neighbors. Assume h,d,γ positive, dγ ≤ 2, c = d/h and a = 1−c²−d²/2 > 0. Write K(v) = h Σ |v|² and G(v) = K(∇ₕv), using the forward difference divided by h. Pairings below use the real inner product with the same weight h.

For the layers b = uᵢ₋₁, u = uᵢ set

    Pᵢ = h Σ |1−conj(b)u|²/4,
    Hᵢ = (1−d²/2) K(vᵢ)/2 − d² G(vᵢ)/8 + G(wᵢ)/2 + Pᵢ.

This is exactly the half-step energy in 72. Expand the two gradients and use (1−|b|²)(1−|u|²) = |1−conj(b)u|² − |u−b|². Since G(v) ≤ 4K(v)/h²,

    Hᵢ ≥ a K(vᵢ)/2 + G(wᵢ)/2 + Pᵢ.

Let H be an upper bound on H₀ and choose J = 1.04 H. We consider H > 0. The case H₀ = 0 forces identical layers with constant modulus-one field. We will close an induction that every Hᵢ ≤ J.

## Bounds on layers already inside the budget

Whenever Hᵢ ≤ J, every pointwise increment has magnitude at most D = √(2d²J/(ah)). The midpoint satisfies

    |wᵢ| ≤ S₀ = √(1+2√(J/h)+D²/4)

by 1−|wᵢ|² = Re(1−conj(b)u) − |u−b|²/4. For the spatial polygon joining the midpoint vertices define the spatial energy

    E(p) = ∫ [|pₓ|²/2 + (1−|p|²)²/4] dx.

Squaring the same identity bounds the nodal potential by Pᵢ + d²(√(J/h)/4+D²/64)K(vᵢ). The potential has Hessian bounded below by −I, so linear interpolation adds at most h²G(wᵢ)/12. This gives

    E(wᵢ) ≤ E₀ = J max(1+h²/6, d²(√(J/h)/2+D²/32)/a).

Some point on this polygon must have radius at most R₀ = √(1+2√(E₀/L)) by the potential term. Choose the least positive multiple S₁ of .001 above R₀ with

    √2 [S₁³/3 − S₁ − (R₀³/3 − R₀)] > E₀.

Reaching S₁ would cost at least this much by integrating |ρₓ| (ρ²−1)/√2 on the two trips between those levels. Thus S = min(S₀,S₁) bounds |wᵢ|. Both layers have magnitude at most M = S+D/2. Importantly, |Fᵢ − Fᵢ₋₁| ≤ 2SD because the difference uses the midpoint times the increment.

## Why the small energy defects cannot add up indefinitely

For N ≥ 0 assume H₀,…,H_N ≤ J. We must allow the next layer to be arbitrarily large until the estimate is proved. For j = 1,…,N subtract the updates centered at j and j−1. The result is

    [4I+d²(Δₕ+Aⱼ)] vⱼ = (2+dγ) zⱼ + (2−dγ) zⱼ₋₁.

Here Aⱼ is the mean real Jacobian of f on the segment between uⱼ₋₁ and uⱼ, at each vertex. Its smallest eigenvalue is at least 1−3M², since the derivative at y is (1−|y|²)I − 2yyᵀ. The operator on the left is therefore bounded below by

    λ = 4(1−c²) + d²(1−3M²).

Require λ > 0. Weighted Cauchy–Schwarz on the right gives

    λ² K(vⱼ) ≤ 4[(2+dγ)K(zⱼ) + (2−dγ)K(zⱼ₋₁)].

Summing over j bounds the interior sum of K(vⱼ) by 16/λ² times Σᵢ₌₀ᴺ K(zᵢ). This matters because dissipation acts on the centered velocities, whereas the energy defects use the adjacent-layer velocities.

The exact identity in 72, obtained by pairing the update with d zᵢ, is

    Hᵢ₊₁ − Hᵢ = −dγ K(zᵢ) + d²/4 · h Σ Fᵢ (|vᵢ|²−|vᵢ₊₁|²).

After summing through N, each interior term has coefficient Fⱼ−Fⱼ₋₁. Its magnitude is at most 2SD. The initial term uses F₀ ≤ 1. The last term uses −F_N ≤ M²−1 and the unconditional H_N₊₁ ≥ a K(v_N₊₁)/2. Nothing here bounds u_N₊₁ in advance. With

    ξ = 1+d²/(2a),     η = 1−d²(M²−1)/(2a),

we obtain

    η H_N₊₁ + d (γ−8dSD/λ²) Σᵢ₌₀ᴺ K(zᵢ) ≤ ξ H₀.

Require η > 0, γ > 8dSD/λ² and ξ < 1.04η. This proves H_N₊₁ ≤ J, closing the induction even for N = 0. It also proves that the centered and adjacent-layer velocities are square summable in time. They tend to zero. Any accumulation point is stationary by the recurrence. We do not require convergence to one specific equilibrium.

## From energy to winding

Let m be the absolute winding of the spatial polygon at u₀. Use [106's rational barrier](../106-barriers/PLAN.md#before-the-first-zero) with parameters ν, Q, r, R and write B for its **lower bound on the cheaper route**. It is a bound on the spatial energy at the first crossing of minimum radius r, while carrying m turns. For m = 0 use the radial bound at zero. No dissipation hypothesis is needed for this geometric step. A continuous path with spatial energy always below B cannot cross r from above.

**Direct bound.** For p = (1−s)b+su with 0 ≤ s ≤ 1, we have

    |1−|p|²| ≤ |1−conj(b)u| + M|u−b|

by inserting conj(p)u between |p|² and conj(b)u. The square root of nodal potential is bounded by √Pᵢ + (dM/√2)√(K(vᵢ)/2). Likewise the square root of gradient energy is at most √(G(wᵢ)/2) + c√(K(vᵢ)/2). Apply the triangle inequality to these two coordinates, then Cauchy–Schwarz and the interpolation allowance. A sufficient test is

    min |u₀| > r,
    (1+h²/6)(1+(c²+d²M²/2)/a) J < B.

**Midpoint bound.** Instead join consecutive midpoint polygons by straight interpolation. The gradient term is convex. The potential adds at most one eighth the squared L² distance between consecutive midpoint polygons to the larger endpoint energy. Their difference is d zᵢ, with interpolated norm squared bounded by 2d²J/a. Thus the path costs at most E₀ + d²J/(4a).

Choose r* = max(r,D/2) and require r* ≤ R. Raising the crossing radius from r to r* loses at most √2 Q (r*−r) from B. Indeed the two omitted radial integrals in 106 have integrands bounded by Q/√2. A sufficient test is

    min |u₀| > r* + D/2,
    E₀ + d²J/(4a) < B − √2 Q (r*−r).

The initial midpoint polygon then has the same winding and clears r*. No later midpoint polygon can reach r*. Every actual point on every time segment stays within D/2 of its corresponding midpoint. Thus the entire piecewise bilinear evolution remains nonzero, and winding is constant.

Use strict additional margins 10⁻⁶ on both the initial minimum and the final energy comparison. Use rational arithmetic, rounding upper square-root bounds up to 16 decimal places and lower bounds down. Use the lower estimate on r in the loss term. Report both rules separately. Either suffices.

## Tests

1. For 72 take the saved displacement and centered velocity as exact decimals. Reconstruct b = u−dv + d²(Δₕu+f(u)−γv)/2 and use this pair as exact initial layers. For 103 use the reported winding, H equal to reported half-step energy plus 10⁻⁶ and initial minimum equal to the reported late chord minimum minus 10⁻⁶. Only the latter exercise is conditional on those summaries. Count all 7,488 targets, including disagreements.
2. Take the fourteen aligned six-mark masks in the order of [111](../111-subsets/PLAN.md#geometry-before-the-new-launches). Use the centered launch of 103, p = 2/9, at two new settings. First use the even pulse, D = 8 for slot width, strength 2.235, damping .061. Then use the septic pulse, width 6, strength 1.925, damping .079. Use (h,d) = (.125,.05) and (.0625,.025) on both. This gives 56 new trajectories. Compare the paired terminal windings across grids, even when both answers are protected.
3. As late-change controls use the original split profile and grid of [92](../92-saddle/) runs 1133 and 1134, h = 1/32, d = .0125, shift .375h, damping .08, strengths 3.9509994349963455 and 3.9509994369963457. The second was known to change near time 96.14. Any early positive certificate before a subsequent numerical slip would challenge the robustness of our comparison to floating-point simulation.
4. Run through 320. Test every multiple of five including zero using reported H plus 10⁻⁴ and chord minimum minus 10⁻⁴. Record the first passing checkpoint, last signed change, last event, actual terminal winding, and first checkpoint passing each bound separately. Request the two full layers at the first success by either rule or at 320 if neither passes. Replay that checkpoint. Require exact agreement of the repeated trajectory readings through that time. As in 103 require winding to agree with both patch diagonals, no ambiguity at 10⁻⁸, final angle agreement and absolute energy and charge errors below 10⁻⁶.
5. Store the chosen two layers by rounding each component to the nearest multiple of 2⁻⁴⁰. Check the claimed upper H and lower chord bounds on the entire rounding box. For each vertex let e = 2⁻⁴⁰ bound the complex error, and let A, D₀, G₀ bound respectively the largest rounded magnitude, time difference and neighboring spatial difference on both layers. A conservative H error is

       L [2e(D₀+e)/d² + 2e(G₀+e)/h² + (2(1+A²)b+b²)/4],    b = e(2A+e).

   This follows by expanding the squares in kinetic energy, both factors in the gradient pairing and the two nodal potential factors. A chord moves by at most e. Verify the winding by exact oriented ray crossings on the rounded current layer. Verify that the whole box retains the same winding. Only the stored checkpoint receives this stronger check. The earlier times remain screens based on the solver summaries.
6. For the 56 new runs require at least 90% verified by 320 and at least half by 180. Count unresolved or failed box tests as misses. Require no later event on a numerically continued trajectory after its verified checkpoint. Report the delay from last change to first certificate, including zero-turn cases with no change separately. Repeated masks and meshes are dependent.
7. Challenge the need for the step restrictions. At d = h try the exact checkerboard uⱼⁿ = (3+4i(−1)^(j+n))/5 on an even ring. Check that H is zero and the update continues the oscillation forever despite positive damping. Require the rule to reject this case at the coercivity check.
