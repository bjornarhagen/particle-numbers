# 125 · Does the final winding also predict the shape?

Keeping the same integer forever still allows a field to move, settle into a nonuniform shape or drift in its overall angle. We ask when a [115 certificate](../115-protect/) rules these out for the **exact discrete recurrence**. We derive a sufficient criterion before testing it on the archived cases. The new result concerns each individual continuation. Different states in a rounding box may settle to different overall angles.

## Claim and inputs

Use the hypotheses and successful direct or midpoint test of 115 on a periodic ring with n sites, h = L/n ≤ 1, time step d and positive damping γ. Write m for the signed winding and

    θ = 2πm/n,      ρ² = 1−4 sin²(θ/2)/h²,      K = 2π₊|m|/L,

where π₊ = 3.141592653589794. Under the additional tests below the field at time index ℓ satisfies, for some fixed angle α,

    uℓ(j) → ρ exp(i(α+jθ)).

Convergence is exponential in the number of time steps after an unspecified transient, for this fixed grid. We give no common rate across grids or upper bound on the transient. For m = 0 the original certificate suffices when h ≤ 1.

The proof has three parts. First constrain every possible limiting shape using a lower radius bound. Then show the only stationary states left are uniform twists. Finally prove actual convergence, including the overall phase.

## 1. Limit points and their minimum radius

Write H for the initial energy upper bound in 115, J = 1.04 H and a = 1−(d/h)²−d²/2. That proof gives a bounded orbit with adjacent-layer speeds tending to zero. Thus any limit point of two-layer states has the form (u,u). Taking the limit in the recurrence along that subsequence gives

    uⱼ₊₁+uⱼ₋₁ = [2−h²(1−|uⱼ|²)] uⱼ.

The half-step energy of identical layers equals the nodal spatial energy

    E = h Σ [|Dⱼ|²/2+V(uⱼ)],   Dⱼ = (uⱼ₊₁−uⱼ)/h,   V(u) = (1−|u|²)²/4.

Use E ≤ J. For extra margin also use 115's endpoint estimate with the cruder amplitude cap available directly from J,

    d₀² = 2d²J/(ah),    M₀ = √(1+2√(J/h)+d₀²/4)+d₀/2,
    η₀ = 1−d²(M₀²−1)/(2a),    ξ = 1+d²/(2a).

Put J₀ = min(J,ξ H/η₀) if η₀ > 0, and J₀ = J otherwise. Indeed M₀ is at least the cap M used in 115, so this substitution only weakens its endpoint bound. We have E ≤ J₀. The piecewise linear polygon through the sites has spatial energy at most κ = (1+h²/6)J₀ by the interpolation estimate of 115.

Use the [106 barrier](../106-barriers/PLAN.md) with ν, Q = 1−ν², r = √2ν, R and rational lower threshold B. The successful test forces every limit polygon to have minimum radius at least r. For the midpoint rule use convergence of the difference between actual layers and their time midpoints. If m ≠ 0 then r > 0, so every limit still has winding m. If m = 0 the radial cost of a zero is at least B, whereas κ < B by the successful test. This also gives nonzero radius and preserves the winding in the limit.

For m ≠ 0 choose s > r with s ≤ R and

    κ + √2 Q(s−r) < B.

Then the minimum radius of every limit polygon is greater than s. For a minimum t in [r,s], apply the same [radial estimate](../115-protect/PLAN.md#from-energy-to-winding) at t. If the maximum never exceeds R, the small-radius energy branch still applies. Otherwise the two trips from t to R lose at most √2 Q(t−r) in the lower energy bound. Both contradict κ. This argument applies directly to the limit shape without assuming the trajectory previously exceeded s.

For reproducible decisions take s to be the largest multiple of 10⁻⁶ no greater than .8, the lower bound on R, and

    r₋ + (B−κ−10⁻⁸)/(√2₊ Q).

Use the rational lower estimate of π from 106 for ν. Bound square roots of rational numbers by rounding outward in units of 10⁻¹⁶. Use r₋ rounded down here and r rounded up for comparison with s. If this choice fails, report the obstruction.

## 2. Which stationary polygons are possible?

Let b and M be the least and greatest vertex radii. At a largest vertex, the stationary equation and the triangle inequality give M ≤ 1. The imaginary part after multiplication by the conjugate of uⱼ gives constant spatial current

    I = Im(conj(uⱼ) uⱼ₊₁).

No bond contains the origin. All principal bond angles therefore have the same sign, or they are all zero. Hence |I| ≤ 2π|m|/n ≤ hK by summing |sin(angle)| ≤ |angle| and using M ≤ 1. For m = 0 all phases coincide. At the smallest radius the two neighbors then sum to at least 2b in that direction. The stationary equation forces b ≥ 1, proving uniformity in this case.

For m ≠ 0 require √2 s² > hK. An obtuse or right-angle bond would have length at least √2 s, and the closest point to zero would be in its interior. The area formula would give |I| greater than √2 s². Thus all bond cosines are positive.

### Extremum test

Project the stationary equation at a minimum onto the radial direction. The real projection of each neighbor is at least √(b²−I²/b²) when the radicand is positive. If it is negative the resulting squared inequality holds automatically. At a maximum the projections are at most √(M²−I²/M²). The factor 2−h²(1−|uⱼ|²) is positive. Squaring and simplifying gives

    g(b²) ≤ I²/h² ≤ g(M²),     g(x) = x²(1−x)[1−h²(1−x)/4].

The logarithm of g is strictly concave on (0,1), by taking the logarithm of each positive factor. If g(s²) > K² then b < M is impossible. In fact b² would be strictly between s² and M² and g(b²) strictly above min(g(s²),g(M²)) ≥ I²/h². The same conclusion holds if M = 1, as then I = 0. Use this as the first test.

### A second test from an exact energy identity

Small values of s can make the preceding test inconclusive. Define

    Fⱼ = ∇V(uⱼ),      Bⱼ = Dⱼ₋₁ · Dⱼ/2 − V(uⱼ).

The static equation is Dⱼ−Dⱼ₋₁ = hFⱼ. Subtraction gives the exact identity

    Bⱼ₊₁−Bⱼ = (|uⱼ₊₁|²−|uⱼ|²) |uⱼ₊₁−uⱼ|² / 4.

To see this, expand the left as (uⱼ₊₁−uⱼ)·(Fⱼ+Fⱼ₊₁)/2 minus the potential change. Thus the total variation of Bⱼ is at most half the sum of cubed edge lengths, bounded by hJ₀√(2hJ₀). Its mean is at least −J₀/L since Dⱼ₋₁·Dⱼ ≥ −(|Dⱼ₋₁|²+|Dⱼ|²)/2. On a ring the range is bounded by half the total variation. Consequently every Bⱼ ≥ −D₀ with

    D₀ = J₀/L + hJ₀√(2hJ₀)/2.

At a vertex of least radius b, write x₊ and x₋ for the radial components of the two outward slopes (uⱼ±₁−uⱼ)/h. Their tangential magnitudes are at most K/b. Using positive bond cosines, the two neighbor projections are at least √max(0,b²−h²K²/b²). Thus x₊,x₋ ≥ −hK²/b³, using √max(0,1−t) ≥ 1−t. Their sum is −h b(1−b²) ≤ 0, so both absolute values are at most hK²/b³. We obtain

    Bⱼ ≤ K²/(2s²) + h²K⁴/(2s⁶) − (1−b²)²/4.

For U in {1/16,1/8,1/4,1/2} with g(U) > K², the extremum argument implies b² < U in any nonconstant-radius solution. Thus a second sufficient condition for a constant radius is

    D₀ + K²/(2s²) + h²K⁴/(2s⁶) < (1−U)²/4.

Record both tests independently. Either can establish uniformity. Once the radius is constant, fixed current and acute angles give identical increments θ around the ring. Substitution in the stationary equation gives the formula for ρ² above.

## 3. Why the whole field converges to one phase

Use K < 1 and (1−K²)(1−h²K²/2) > 2K² as explicit final tests. They follow here from g(x) > K² somewhere and g(x) ≤ 4/27, or K = 0. Since ρ² ≥ 1−K² and cos θ ≥ 1−h²K²/2, these guarantee ρ² cos θ > 2 sin² θ/h².

The static energy Hessian at a uniform twist is real symmetric. Write a variation in the rotating spatial frame as xⱼ+i yⱼ, factoring out the phase exp(i(α+jθ)). Its quadratic form is

    cos θ ‖∇ₕ(x+i y)‖² + 2ρ²‖x‖²
      + 2 sin θ/h² · h Σ xⱼ (yⱼ₊₁−yⱼ₋₁).

The cross term has magnitude at most 4|sin θ| ‖x‖ ‖∇ₕ y‖/h. The final tests make the form positive except when x is zero and y constant. This kernel is exactly the overall phase. The largest eigenvalue is at most 4/h²+2 by the Laplacian bound and the potential Hessian at radius at most one.

For each Hessian eigenvalue μ the linearized two-layer update has characteristic polynomial

    (1+γd/2) z² − (2−d²μ) z + 1−γd/2.

At μ = 0 the root 1 is simple and the other root has modulus less than one. At μ > 0, d²μ < 4 by a > 0. The polynomial is positive at ±1 and the product of the roots is in [0,1). Complex conjugates therefore have modulus below one. Real roots must both lie inside (−1,1), since neither endpoint separates them and both cannot lie outside on the same side.

All accumulation points lie on the circle of stationary twists. Boundedness therefore forces the distance to this circle to tend to zero. Near the circle fix the phase of **both** layers by requiring the mean of the current layer after removing exp(i jθ) to be real and positive. This is smooth there because the limiting mean modulus is ρ > 0. The update commutes with overall rotation. On the resulting slice its derivative is the two-layer derivative modulo the one-dimensional tangent to the circle. The simple root 1 is removed. Every remaining eigenvalue has modulus below one.

For a finite matrix with this property its powers tend to zero, as is seen on each Jordan block. Some fixed iterate of the slice map thus has derivative norm less than 1/2 at the fixed point. By continuity this iterate contracts distances to the point by a factor below 1 on a small ball. The finitely many intermediate iterates are locally Lipschitz. The orbit eventually enters the ball and converges exponentially on the slice. The phase increment on a step is a smooth function of the slice state near that point and vanishes there. Its absolute values have an exponentially small tail. Summation proves convergence of the overall angle modulo 2π, with the same kind of tail bound.

## Tests and attempted counterexamples

Apply the tests to all 58 chosen boxes of 115, all four launches each of 119 and 121, and the individual and assembled decisions of 120. Keep failures of the required earlier conditions separate. Use the exact energy upper bound in the upstream certificate or reconstruct the same bound from its rational parts. For assemblies use the recorded worst-case bounds. Report the simpler extremum test separately and identify what the second test adds. Target all protected exact-launch and assembly cases and at least half the protected 115 cases. The 115 outcomes were known during design. Claims depend on the corresponding upstream certificates, including their required full replays. For a family with only an absolute winding specified, the direction of the limiting twist follows the actual signed winding.

Challenge the need for the assumptions.

1. At n = 6 and h = 5/2 take alternating radii 1/5 and 4/5 with phase increment 2π/3. Check the static equation exactly and the positive distance of every edge from zero. Its two turns persist under the exact update initialized on two identical layers. This example violates the mesh and acute-angle assumptions.
2. At n = 8 and h = 1 use the stationary plane wave of winding one. Test xⱼ = cos(jπ/4), yⱼ = −2 sin(jπ/4) in the Hessian. Expect a negative direction despite a nonzero radius. Verify the resulting growing linearized mode at d = 1/40, γ = .06. This is a linear statement.
3. Seek a more difficult stationary example on a fine enough grid, with **acute bonds and winding one**. A preliminary floating-point root search on even rings suggested the following candidate at n = 18, h = 1. It is a selected verification problem. Write u₀ = a real and u₁ = (a+a³)/2 + i b. Iterate uⱼ₊₁ = (1+|uⱼ|²)uⱼ−uⱼ₋₁ through j = 8. Complete by reflection u₋ⱼ = conj(uⱼ). The two remaining constraints are

       F(a,b) = (Im u₉, (1+|u₉|²) Re u₉ − 2 Re u₈) = 0.

   Use a square of radius 10⁻¹² about c = (.31871118605925614, .6130570663144829). Use the approximate inverse Jacobian

       B = [ −.21661426726533559    −.024660994148996248 ]
           [  .03265306587211342     .0036796939830878936 ].

   Verify B is nonsingular. With outward interval arithmetic bound every row sum of absolute entries of I−BF′ on the box by 1/2, and the infinity norm of BF(c) by half the box radius. These tests make x ↦ x−BF(x) a contraction mapping the closed box into itself. Repeated application is Cauchy by the geometric bound on successive steps, so a zero exists. Verify that the interior sites of the first half lie in the open upper half-plane, that the opposite site is negative real at the root, all adjacent inner products are positive, and at least two vertex radii differ. These properties give a nonuniform stationary one-turn field, even though its winding and spacing admit a uniform twist. Check why it is excluded by the certificate.
