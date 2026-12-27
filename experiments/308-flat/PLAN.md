# 308 · Can a brightness movie recover the missing turns?

In [298](../298-carrier/) the same launch picture could have three turns or four. We found differences in its time derivatives for a special radial phase. What happens when the unknown phase can change in all three spatial directions?

**Predictions.** A calibrated movie resolving the whole tube through the third derivative at release gives the absolute turn count in the model below. Even infinitely precise movies on many narrow angular strips can miss the distinction for a positive time. With two independent periodic directions there are nonconstant clouds giving identical brightness movies everywhere for all time.

## Recover one unknown count

Use one upper tube from 298 with the same equations, coordinates and launch convention. Let A be the known real nonnegative amplitude with bounded support away from the axis, independent of θ. Allow the C⁷ cutoff used there. On the whole tube prepare

    u = 1,   u_t = 0,   v = A exp(iS),   v_t = iωv,
    S = nθ + w,    ω = 3/4.

The unknown real w is single-valued, periodic in θ, with bounded continuous derivatives through order six on the tube. The unknown integer n counts turns on each bright circle. The assumptions rule out a second independent winding hidden in w. We assume classical evolution through the observations.

Write I=|v|², K=∫A²/ρ²>0 and H(t)=∫I(t)/K using volume measure. Normalize the gradient inner product by

    ⟨w,φ⟩ = ∫ A² ∇w·∇φ / K,       ‖w‖²=⟨w,w⟩.

Ignore functions of zero norm. All derivatives below are at release. From [298](../298-carrier/PLAN.md#what-does-a-camera-miss), with a general phase, obtain

    β = ω² H(0) − ∫ (|∇A|² + A² + 16A⁴)/K,
    E = β − H″/2 = n² + ‖w‖²,
    D(φ) = −∫ φ I‴/(4ωK) = ⟨w,φ⟩.

Indeed I″=2ω²A²+2A(ΔA−(1+16A²+|∇S|²)A) and I‴=4ω div(A²∇S). The term linear in n integrates out of E by angular periodicity. It vanishes identically from the divergence. Integrate by parts to obtain D. One can replace I‴/(4ω) by the first time derivative of charge density.

The supremum of |D(φ)| for ‖φ‖≤1 is ‖w‖ by Cauchy–Schwarz and the choice φ=w/‖w‖ when w has positive norm. Hence E minus the **square** of that supremum gives n². This requires a whole field or its equivalent. A camera reading only total brightness sees D(1)=0. The sign cannot always be recovered even in a full movie, by reflection for w=0 as in 298.

### A sharp resolution and error budget

With finitely many orthonormal test functions as regular as w, D gives the coordinates of the projection Pw onto their span. For a nonorthogonal independent set one can first compute the weighted Gram matrix and orthonormalize, paying for the amplification of errors. Write z for the measured vector, y for measured E and assume

    ‖w‖≤R,   ‖w−Pw‖≤T≤R,   |y−E|≤a,   |z−Pw|≤b.

Here vector errors use ordinary Euclidean length. The unresolved tail T needs an independent spatial prior. Put d=|z|. If d>R+b discard the inconsistent reading. Otherwise

    y−a−min(R²,(d+b)²+T²) ≤ n² ≤ y+a−max(0,d−b)².

The largest possible interval length is

    L = 2a + R² − max(0,√(R²−T²)−2b)².

Below the cap at d=√(R²−T²)−b the length is nondecreasing, above it nonincreasing. If the cap is already active at zero use d=0. Therefore |m²−n²|>L suffices for perfect separation.

This threshold is sharp for these summaries when there is a measured direction and, if T>0, an unmeasured one. In orthogonal unit directions e,f respectively choose

    w = s e + T f,   w' = max(0,s−2b)e,   s=√(R²−T²).

The projected difference is at most 2b and the difference of squared norms is L−2a. If the target gap is smaller scale both functions down together to match it. Otherwise the leftover is at most 2a for gaps ≤L. Assign w to the smaller count and take midpoint reports. For T=0 one may take e=log(ρ/3) and omit f. This also covers perfect spatial prior knowledge of the direction of w. The separation of three and four turns requires L<7, the smallest distinct square gap for absolute counts ≥3.

Finite pixel precision does not by itself control the full dual norm. For A from 298 take a smooth test of height one on a layer of width ε next to the outer edge, supported near its middle in z. Its gradient is O(1/ε) and its squared norm O(ε¹⁵). Even a bounded source error with nonzero limit on this edge gives an integral of order ε. One can compensate its total elsewhere. The error in the supremum can thus be infinite. Finite tests avoid division by dark pixels. Ignoring the tail can make their conclusion false.

## Two timed exposures for a known spatial direction

Specialize to w=pℓ where ℓ=log(ρ/3), cut off smoothly outside a neighborhood of the initial tube. It has unit norm. Let C(t)=∫ℓ I(t)/K. Then C‴=−4ωp. Repeat the launch with both +ω and −ω, all else unchanged. These give the same solution evaluated at opposite times by reversibility. Use the same nonnegative normalized exposure schedule for both releases. Denote its moments by μⱼ and its averages by bars.

    E_hat = β − [(H̄₊+H̄₋)/2 − H(0)]/μ₂,
    p_hat = −3(C̄₊−C̄₋)/(4ω μ₃).

Suppose H(0), β, the spatial scales and moments are known exactly. If each exposure integral has error at most δ and |H⁽⁴⁾|≤F, |C⁽⁵⁾|≤G through both exposures, Taylor's theorem gives

    a = (δ+F μ₄/24)/μ₂,    b = 3(δ+G μ₅/120)/(2|ω| μ₃).

Here C′=0. Odd and even combinations eliminate the unwanted terms. The same estimates allow uncertain timing if its contribution is included in δ. For example, shifting sample times by at most η costs at most η times a bound on the corresponding first derivative throughout the enlarged window. With no common schedule or such control, a quadratic term leaking into the cubic measurement can overwhelm it. Shorter exposures reduce truncation while increasing the cost of noise.

## What many angular cameras can miss

Use the amplitude in the upper tube of 298. Define h(x)=max(1−x²,0)⁸, H₁=∫h, H₂=∫h² on [−1,1]. On one cycle [0,2π] set

    λ = H₂/(4H₁²),    c=2/(λH₁),
    f(u) = 1−c h((u−π)/(πλ)),    W(u)=∫₀ᵘ f.

Extend periodically. Direct integration gives 0<λ<1/2, mean f=0 and mean f²=7. W is C⁸ with |W|≤2π since f≤1 and its mean vanishes.

For J≥2 equally spaced cameras at θⱼ=2πj/J compare

    n=3,  w=W(Jθ)/J         with         n=4,  w=0.

Both give E=16 and identical total launch energy, since the mean square of 3+f equals 16. Every axisymmetric test misses D. The phase perturbation is at most 2π/J, yet its gradient energy stays seven. On |θ−θⱼ|<(1−λ)π/J the first field differs from the second only by the constant phase exp(−iθⱼ). There is a separate phase offset in each sector.

Each camera sees the entire radial and height range but only |θ−θⱼ|≤(1−λ)π/(2J). Throughout time 0≤t≤1/J the **full local brightness movies** agree there. The nearest initially mismatched field for comparison up to that camera's phase has radius ≥2 and angular separation at least (1−λ)π/(2J). Its distance is at least twice the sine of this angle, exceeding 1/J since sin x≥2x/π for 0≤x≤π/2. Invoke phase symmetry and finite speed as proved in [298](../298-carrier/README.md#when-we-look-down-the-axis). This also preserves the local current and charge. Interference across strips with a shared phase reference would detect their relative offsets. Increasing J here changes the disturbance, its higher derivatives and the guaranteed duration. Angular gaps remain essential.

## When a whole movie misses the count forever

Change the geometry to two flat periodic coordinates x,y of period 2π and real z. Use the same equations and

    u=U(t,z),    v=B(t,z) exp(i(nx+py)),
    U(0)=1,  U_t(0)=0,   B(0,z)=h(z)/4,    B_t(0,z)=iωB(0,z).

The Laplacian contributes B_zz−(n²+p²)B. Interchanging the two integers leaves the reduced equations and all starting data for U,B identical. The brightness, charge and energy density agree everywhere at every time. The x winding on a bright loop changes from three to four when exchanging (3,4). The two phase current components reveal the exchange. Here the second winding p is independent. The function py is not a single-valued real perturbation.

For completeness these reduced solutions continue through all finite times. In the conserved energy per unit periodic area the potential plus transverse energy is

    (1−|U|²)²/4 + (n²+p²+1−g+g|U|²)|B|²/2 + 4|B|⁴,

with g=9/2. All terms are nonnegative for our pairs. Integration by parts using the equations gives conservation. The other terms control the squared L² norms of velocities and z derivatives. On bounded time intervals the perturbations stay within a bounded interval of z by finite speed. Integrating the spatial derivatives from its edge bounds the fields there. The one-dimensional wave integral then bounds successive derivatives by differentiation and Gronwall, allowing continuation. This example changes both the geometry and the available winding directions.

## Tests before scoring

Use standard Python and rational arithmetic. No numerical pilot. The noise budgets are examples conditional on derivative bounds, without claiming those bounds for any actual exposure. We use no new simulation or detector data.

1. In `budgets.csv` compare three and four turns for R=4, T²=0,7,12,15,16, a=0,1/4,1 and b=0,1/4,1/2,3/4. Save L and whether the two counts are separable. Predict exactly six successes in 60. Include the exact collision at a=T=0,b=1/2 with log coefficients 4 and 3. Check T²=7 defeats all readings in this table even with zero noise.
2. Append exposure cases for R=4,T=0, uniform times on [h/2,3h/2], h=1/128,1/256,1/512,1/1024,1/2048. Assume F=10⁵,G=10⁶ in normalized units, δ=10⁻¹⁰,10⁻⁹,10⁻⁸. Predict certification only at h=1/256,1/512,1/1024 for the smallest error, only 1/256 and 1/512 for the middle error and nowhere for the largest. A failed certificate leaves the actual exposures open.
3. In `controls.csv` test J=2,4,8,16,32,64. Save the angular fraction covered by the cameras, the guaranteed time, the upper bound on phase error divided by 2π, the mean and mean square of 3+f and the squared unresolved norm. Verify the exact values and the strict angular clearance via λ<1/2. For the flat geometry independently check the second launch derivative I″/I at z=0 equals 2(ω²−18−n²−p²) for (3,4),(5,12),(19,49) and their exchanges. Changing (3,0) to (4,0) instead must lower this ratio by 14.

In `flat.py` use the closed separation formula, endpoint powers for time moments and binomial expansion for h. Use `check.py` to maximize the feasible interval at its breakpoints, integrate around the exposure center, and integrate the bump by recurrence. Require exact agreement. Keep every miss and reject each numerical forecast separately. Analytic results on continuous fields, unreachable camera regions and all times rely on the arguments above.
