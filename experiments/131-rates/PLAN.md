# 131 · Why can the shape take so long after the winding settles?

The [125 argument](../125-limits/PLAN.md) gives exponential convergence near a stationary twist on the fixed wave grid. How fast? We ask for the slowest possible asymptotic rate near a given twist, and which damping makes that rate fastest. This says nothing directly about the early choice of winding, how long it takes to enter this neighborhood, or how the certified region changes with damping.

## Prediction and a coincidence to challenge

For low winding on a long ring of length L with a conventional small step, expect an optimal local damping close to 4π/L. At L = 216 this is .05818, within 4% of the .06 used in [119](../119-launch/). At the lengths of [120](../120-exact/) and [128](../128-seven/) the same damping should be far **above** the optimum. With γ fixed and L increasing, expect the slowest local time for reduction by a factor of e to grow like γL²/(4π²).

These estimates and the exact formula below motivated the choice of tests. They are deductions, not empirical evidence for tuning the earlier .06. Check two ways the simpler formulas can fail. Increase winding in proportion to length. Separately, take a step near the stability limit so the highest spatial frequency may be the bottleneck.

## A rate for each spatial frequency

Use the [115 recurrence](../115-protect/PLAN.md) with n ≥ 3 sites, h = L/n > 0, d > 0 and 0 < γd ≤ 2. Write

    g = γd/2,    θ = 2πm/n,    ρ² = 1−4 sin²(θ/2)/h².

Assume |m| < n/2, ρ² > 0, d²(4/h²+2) < 4 and

    ρ² cos θ > 2 sin² θ / h².

These conditions suffice for local relaxation at the stationary twist uⱼ = ρ exp(i jθ). They hold in the setting of the 125 convergence criterion. We are free to study this stationary solution without proving that a particular launch reaches it.

In the rotating frame let a perturbation be xⱼ + i yⱼ. At spatial frequency φ = 2πl/n, with X = sin²(φ/2), put

    a = 4 cos θ / h²,   b = 16 sin² θ / h⁴,   c = 2 sin θ sin φ / h².

From the Hessian of 125 the matrix on Fourier coefficients of x and y is

    [ a X + 2ρ²      i c ]
    [    −i c        a X ].

Thus the eigenvalues, using c² = b X(1−X), are

    μ±(X) = a X + ρ² ± √(ρ⁴ + b X(1−X)).

The Fourier decomposition of real x,y pairs conjugate frequencies. The endpoint matrices at zero and, for even n, the half frequency are real. Both eigenvalues are strictly increasing in X. The absolute derivative of the square root is at most b/(2ρ²) < a by hypothesis. The only zero is the lower eigenvalue at X=0, from a constant phase change. The smallest and largest **positive** eigenvalues are

    μ₀ = min(2ρ², μ−(sin²(π/n))),
    μ₁ = μ+(sin²(π floor(n/2)/n)).

We have d²μ₁ < 4 by the upper bound 4/h²+2 on the Hessian norm. Set

    C = max(|1−d²μ₀/2|, |1−d²μ₁/2|) ∈ (0,1),
    q = √(1−C²).

Indeed μ₀ < μ₁ by strict increase. This includes the case where the high-frequency end sets the maximum. For evaluating q use d√(μ(1−d²μ/4)) at the maximizing endpoint to reduce cancellation.

## Damping the slowest mode

For an eigenvalue μ the time roots z obey

    (1+g)z² − 2(1−d²μ/2)z + 1−g = 0.

At μ = 0 ignore the neutral root 1 from the overall phase. The remaining root (1−g)/(1+g) is no larger than the square root of the product of either other pair. A complex pair has that square root as its modulus. A real pair has larger modulus increasing in |1−d²μ/2|. Thus after removing the overall phase the spectral radius is

    R(g) = √[(1−g)/(1+g)]           for 0 < g ≤ q,
           (C + √(g²−q²))/(1+g)     for q < g ≤ 1.

The first expression strictly decreases. On the second branch the sign of the derivative is that of g+q²−C√(g²−q²), which is positive. Therefore the **unique** fastest damping for this criterion is

    γ* = 2q/d.

R is the factor per step on an exponential scale. The time for a factor of e in that exponential is τ = −d/log R. A repeated root at the optimum can introduce an additional linear factor in the step count. This optimum need not minimize any particular finite-time error.

### Is the slow rate real for the nonlinear update?

Use the phase slice of 125. Take the norm of the pair of layers relative to the stationary pair on that slice. In local coordinates let the map be F(x) = A x + O(‖x‖²) with F(0)=0. It is smooth there and A has the roots just used except the single neutral root 1. For any s with R < s < 1, ‖Aⁿ‖/sⁿ tends to zero by the finite Jordan form. Some iterate of F therefore contracts distances to zero by a factor at most s to the power of the number of steps in that iterate, on a small ball. Bounding the intermediate iterates gives

    ‖Fʲ(x)‖ ≤ K sʲ ‖x‖

for small x. Once in any such ball the orbit converges to zero. It eventually enters the smaller neighborhoods for each s closer to R. Hence the limsup of ‖Fʲ(x)‖^(1/j) is at most R for any sufficiently small start.

Take an eigenvalue z of modulus R and a nonzero complex **left** eigenvector p. Choose s between R and √R. Then

    z^(−j−1) p Fʲ⁺¹(x) − z^(−j) p Fʲ(x) = O((s²/R)ʲ ‖x‖²).

Summing gives a limit p x + O(‖x‖²), which is nonzero for arbitrarily small real starts along any fixed direction with p x ≠ 0. Their norms are bounded below by a positive multiple of Rʲ. Thus for these nonlinear solutions the root limit equals R. This includes the repeated-root case. It does not require every perturbation to decay at this rate. The removed overall phase can tend to a different constant.

## Long rings and the appearance of π

Keep h,d fixed and let L = nh tend to infinity. When m stays fixed, expanding the lower branch at X=0 gives μ₀ ∼ (2π/L)². More generally, let m/L tend to a fixed density for which ρ² and the strict positivity condition hold with room to spare. Put

    κ = lim [cos θ − 2 sin² θ/(h²ρ²)] > 0.

Then μ₀ ∼ κ(2π/L)² by the same expansion. The high endpoint stays away from both zero and 4/d², so C comes from μ₀ for large n. It follows that

    γ* ∼ 4π√κ/L,     τ(γ*) ∼ L/(2π√κ).

At fixed positive γ in the allowed range the larger real root is 1−d μ₀/γ+O(μ₀²). Thus

    τ(γ) ∼ γL²/(4π²κ).

π entered through the period of the first Fourier mode. The e in the time definition is the choice to measure natural exponential decay.

## Numerical tests and attempted failures

1. Record the exact-formula predictions in `modes.csv`, using floating-point arithmetic for illustration. Test these settings, including the endpoint lengths of all the large-ring classes, without assuming a launch selects a given twist.

   | L | h | d | m | γ |
   | ---: | ---: | ---: | --- | ---: |
   | 216 | 1/16 | 1/40 | 0,1,2,3 | .06 |
   | 162 | 1/16 | 1/40 | 0,1 | .079 |
   | 2508,5568 | 1/8,1/16 | 2h/5 | 1,3 | .06 |
   | 2544,4320 | 1/16 | 1/40 | 0,3 | .06 |
   | 216,432,864 | 1/16 | 1/40 | L/27 | .06 |
   | 6 | 1 | .81 | 0 | .06 |

   Require the .06 coincidence above at L = 216 for m = 0 and 1. Test whether the slow time at .06 exceeds 9,000 units at every listed L ≥ 2,500 and whether γ* lies within .1% of 4π/L there. Expect the L/27 windings to reduce γ* by more than 5% relative to 4π/L. At L = 6 predict that the **high** end controls R and that using the lowest mode alone gives a suboptimal damping. Check both endpoints against numerical spectra of all spatial modes and test optimality independently near the minimum.
2. Use the actual nonlinear recurrence near L = 216 twists of m = 0 and 1. Put φ = 2π/n and use the lower first mode in the rotating frame,

       xⱼ = c sin(φj)/(a X+2ρ²−μ₀),     yⱼ = cos(φj).

   Add ±ε(xⱼ+i yⱼ) in that frame to **both** starting layers, for ε = .001,.0001. Test γ = .054, γ*, .06 and the cancellation damping below. Take their centered difference divided by 2ε and project back onto this mode. Compare with the scalar linear recurrence starting at steps −1 and 0 with value one. Measure the root-mean-square error of the **whole** centered field, divided by the mode's root-mean-square norm. Record samples at 0, 1, the nearest step to τ(γ*) and 2τ(γ*), the cancellation horizon J, J+1 and the nearest steps to 4τ(γ*) and 8τ(γ*). Target error below .0001 at every sample. Check winding and minimum radius of both trajectories at those samples. Store these in `trajectories.csv`.
3. Try to beat γ* in a single snapshot. At the same two windings on L = 216 the low endpoint governs, so C = 1−d²μ₀/2 > 0. Write β = acos C. With equal initial displacements the undamped mode at step j is cos((j+1/2)β)/cos(β/2). At the nearest integer J to π/β−1/2 it is negative. At γ* the solution is [1+j(1−R)] Rʲ, positive. Continuity therefore gives a damping strictly between zero and γ* at which the linear reading at J vanishes exactly. Locate one such value by bisection and report the residual one step later. It cannot also vanish there by the nonzero root product. Use `controls.csv` for these two cases. Predict that the nonlinear centered reading at J will be closer to zero at this damping than at γ*, yet its asymptotic spectral radius will be larger. No claim about a whole two-layer norm follows from a single reading.

The independent checker will enumerate numerical Hessian blocks, check the scalar recurrence, and repeat the finite nonlinear measurements using a different expression for the discrete update. The numerical observations illustrate the theorem. They are not rigorous enclosures of trajectories.
