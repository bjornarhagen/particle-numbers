# 138 · When does a grid give the continuum integer?

**Transferring the leading spatial error transferred the entire late sequence in all six comparisons.** In one case the integer went from 0 to −1, back to 0, then to −1 again. The endpoint concealed the temporary recovery. Further refinement on the six-mark ring revealed an unexpected pair of opposite zeros in a different region.

These are numerical observations. The [proof below](#a-sufficient-condition-for-settling-the-grid-question) shows what one still has to check in the continuum equation to guarantee the same permanent winding on all sufficiently fine grids.

## Move the error to another grid

Sample the same physical launch as [133](../133-mesh/). P has marks at 0, 7 and 10. A adds marks at 12, 16 and 18. We translated 133's A to align the shared triple. Keep the time step at .025. Use q sites per unit length and let h = 1/q. In the original spatial second difference Δₕ replace

    Δₕ   by   Δₕ − α h² Δₕ²/12.

For a fixed smooth wave mode the leading error scales with (1−α)/q². To keep it unchanged when doubling q, use 4α−3 on the finer grid. This matches just one term of the [propagation formula](PLAN.md#same-launch-different-propagation). We made the following comparisons without adjusting any coefficients to the results.

| α at q = 8 | α at q = 16 | Signed zeros after time 42 on both | Turns at 120 | Largest field difference on P |
|---:|---:|---|---:|---:|
| 0 | 0 | −,+ on coarse and − on fine | 0 and −1 | 1.556 |
| .25 | −2 | −,+ | 0 | .0181 |
| .50 | −1 | −,+,− | −1 | .0245 |
| .75 | 0 | − | −1 | .0304 |

The histories held on both A and P. For each adjusted coarse calculation its matched fine run was also the closest of the three fine candidates on the 189 field probes. Even the worst matched difference was below .031. Every off-target difference exceeded .59. The two masks share almost the same local field, so these six successes include closely related tests.

At the middle setting the coarse loss came at about 44.354, the gain at 46.865 and the next loss at 48.048. The matched times on the fine grid were 44.350, 46.877 and 48.026. Simply counting turns at the end cannot tell whether the gain disappeared or was undone. More than one branch of the late history can give the same answer.

## Refine three different ways

The [plan](PLAN.md#runs) also specified a resolution ladder for each mask. L uses the centered time step with d = h/5 and either the original operator (α = 0) or its leading correction (α = 1). R uses a seven-point spatial second derivative and fourth-order Runge–Kutta with d = h/2. The table gives the maximum absolute difference between the two indicated resolutions on the P probes.

| Method | 8 to 16 | 16 to 32 | 32 to 64 | P loss time at q = 64 | P position at loss |
|---|---:|---:|---:|---:|---:|
| L, α = 0 | 1.4741 | .51587 | .16169 | 44.236162 | 43.805287 |
| L, α = 1 | .2354 | .05852 | .01452 | 44.231760 | 43.807364 |
| R | .0559 | .00260 | .00013 | 44.232023 | 43.807279 |

All 22 forecasts of −1 turn at 120 passed, with estimated energy below .385 in each. **Only 14 of 22 full late histories passed.** These counts cover the three ladders excluding the two known coarse exceptions. The two extra q = 16, r = 40, α = 0 replications also gave −1 with the predicted single late loss. Every replicated location and time in the [archived exact grid tests](../133-mesh/contacts.csv) agreed within 6 × 10⁻¹² after translation. The two fine-grid spread tests on P passed. Both failed on A because A had more than one loss.

### Why an extra pair was easy to miss

Each of the eight missed histories on A included **two additional zeros at the same recorded time**, one gain and one loss. For example, R at q = 64 gave

| Time | Position | Change |
|---:|---:|---:|
| 42.710230 | 115.684793 | −1 |
| 42.710230 | 116.315207 | +1 |
| 44.232023 | 43.807279 | −1 |

The first two positions are reflections about 116. This was an observation after scoring. In the rectangle |x−116| ≤ 1 and 42 ≤ t ≤ 43 the backwards cones of the **continuum** equation fit in [72,160]. Here the pulse centers are 84, 100, 132 and 148. They reflect about 116. By the uniqueness argument below, the continuum field is even about this axis inside the rectangle. Any simple zero there has a partner with the opposite sign at the same time. The axial spatial derivative vanishes, so a simple zero cannot sit on the axis. This explains the pairing if such a zero exists. It does not prove that the continuum pair exists.

On the original centered operator this pair was absent at q = 32 and appeared at q = 64. The q = 64 distance from the axis was .151 for the original operator, .319 for the corrected one and .315 for R. Determining how the pair appears is a separate question.

One detector warning remains visible in [trial 3](trials.csv). The first audit stopped because it required no warnings. In a diagnostic replay the two spatial endpoints of bond 927 at tick 685 coincided at both times. The polynomial testing collinearity vanished identically. This patch reduces to a time chord at the symmetry axis. The [checker](check.py) now tests that witness separately. The entire straight line misses the origin by over .006 for the recorded floating-point endpoints. The independent replay also checks that all four corners obey Re u + 2 Im u > .009. The two neighboring events are on bonds 925 and 929. No trial was replaced or rescored.

### Where the extra marks can matter

At q = 32 and 64, R on A and P disagreed by less than 7 × 10⁻¹⁴ on the local probes around the shared loss. Moving an extra pulse into slot 11 of P instead produced a change of about .106. The backwards cone argument below explains exact agreement for A and P in that window in the continuum model. The numerical stencils have a wider reach. The largest A versus P discrepancy on the probes over all methods and grids was 2.10 × 10⁻¹¹.

## A sufficient condition for settling the grid question

**If the continuum energy falls below .88 at any finite time, its winding from then on agrees with the permanent winding of every sufficiently fine original centered grid.** This applies with d/h ≤ .8 as both steps shrink. No alignment of the grid in space or time is needed beyond sampling the same physical launch at the grid points. The result is conditional. Substituting a computed discrete energy for the continuum energy would leave a gap.

There is also a statement about individual changes. On any compact time interval with no continuum zeros at the two ends and only simple zeros inside, the bilinear grid zeros eventually match the continuum zeros one for one, with signs and locations converging. A simple zero means the two real columns u_t and u_x at that point are linearly independent. This hypothesis can fail near a change in the number of events.

Here is a proof for the launch in the [plan](PLAN.md), on a periodic ring of length L = 216, with exact arithmetic and the original update α = 0. The modified operators and Runge–Kutta comparisons are separate numerical tests.

### Smoothness and the reach of the pulses

The initial field is 1 and the velocity i s(x) is twice continuously differentiable. Both the first and second derivatives of the pulse vanish at its ends and its center. Set v = exp(γt/2)u. Then

    v_tt − v_xx = G(t,v) = (1+γ²/4 − exp(−γt)|v|²)v.

At (x,t) its solution is the sum of

* 1,
* half the integral of i s(y)+γ/2 from x−t to x+t,
* half the integral of G(a,v(y,a)) over 0 ≤ a ≤ t, |y−x| ≤ t−a.

Use periodic extensions in y. Differentiation verifies this formula. On any fixed bounded range of v, G is Lipschitz in v on compact time intervals. On a short first interval the integral map takes a sufficiently large closed ball of continuous functions into itself and is a contraction since the cone area is t². The double integral gains one continuous derivative by the boundary formulas. Iterating this regularity argument gives a C³ solution. The same iteration on any backwards cone gives uniqueness from the data in its base.

The continuum energy is

    E(t) = ∫ [ |u_t|²/2 + |u_x|²/2 + (1−|u|²)²/4 ] dx.

Pair the equation with u_t and integrate by parts to obtain E′ = −γ ∫ |u_t|² dx. This bounds the magnitude at some point by √(1+2√(E(0)/L)) at each time. The spatial derivative term bounds the variation from there by √(2LE(0)). Thus on any finite time horizon v stays bounded. On a new short time slab retain the already known part of the integral. It stays uniformly bounded by the previous bounds and the full cone area. The area of the unknown part is at most the squared slab width, giving the same contraction argument uniformly up to the horizon. This proves continuation and the regularity just used.

In particular A and P coincide on the entire window 42 ≤ x ≤ 46, 42 ≤ t ≤ 47. All base intervals fit inside [−5,93] and the launches agree there. This determines the field in the window even if a zero is degenerate. It does not fix what happens outside the window.

### Accuracy for fixed time

Sample the exact solution at every grid point and time. Its residual ρ in the centered equation, in acceleration units, is uniformly o(h) on each fixed finite interval. For either second difference the odd third-order terms cancel, leaving a little-oh remainder by uniform continuity of the third derivatives. The centered first difference for damping has error O(d²). The ratio d/h is bounded above.

Let eᵢ be the displacement error and set vᵢ = (eᵢ−eᵢ₋₁)/d and mᵢ = (eᵢ+eᵢ₋₁)/2, reusing v with an index for the error velocity. Use the weighted norm ‖a‖² = h Σ |a|². With P = I−Δₕ the [119 error argument](../119-launch/PLAN.md#enclose-the-exact-trajectory) gives

    Dᵢ = ‖vᵢ‖²/2 + ⟨eᵢ₋₁,P eᵢ⟩/2
       ≥ [(1−d²/h²−d²/4)‖vᵢ‖² + ‖mᵢ‖² + ‖∇ₕmᵢ‖²]/2,
    √Dᵢ₊₁ ≤ (1+C d)√Dᵢ + C d ‖ρᵢ‖.

Here ∇ₕ is a forward difference. The constants stay bounded as the grid is refined so long as the current grid field stays in a fixed ball. Indeed the coefficient of ‖vᵢ‖² in brackets stays bounded away from zero and F is Lipschitz there. For the first step the initial layers give u₁ = 1 + i d (1−γd/2)s, matching the exact Taylor terms through order two. Thus e₀ = 0 and √D₁ = O(d²).

Iterating to any fixed time T gives a bound by exp(CT) times O(d²)+CT max ‖ρᵢ‖, hence √Dᵢ = o(h). The pointwise displacement error is bounded by ‖eᵢ‖/√h = o(√h). This closes the ball assumption by induction using a radius one larger than the exact maximum on that interval. Moreover

    ‖∇ₕ eᵢ‖ ≤ ‖∇ₕmᵢ‖ + (d/h) ‖vᵢ‖ = o(h).

The velocity and spatial difference errors are therefore also o(√h) pointwise. Interpolation gives uniform convergence of the bilinear fields and their cellwise first derivatives to u and its first derivatives, including the one-sided versions at the cell edges. The derivatives of the interpolated exact samples converge by uniform continuity. This argument provides no practical numerical size for the first adequate grid.

### Simple zeros

On the stated interval every continuum zero is isolated. Compactness leaves only finitely many. Take small disjoint closed disks about them. Uniform convergence excludes other zeros off their interiors. For a disk centered at a zero let A be its invertible derivative matrix in (t,x) coordinates. Shrink the disk so that the map y ↦ y−A⁻¹u(y) has derivative norm below 1/4. With the bilinear field in its place the piecewise derivative norm is below 1/2 on all sufficiently fine grids. Splitting a segment at grid lines and using continuity gives the same Lipschitz bound throughout the disk. The image of the center approaches the center, so this contraction maps the disk into itself and has one fixed point. The point converges to the continuum zero and the derivative determinants on its incident cells have the original sign. At an edge or vertex count this zero once. The sign also follows by deforming the boundary to the continuum boundary without meeting zero.

### Why the winding can survive for all future times

A periodic profile dipping to radius ε near zero either stays below .9 or reaches .9 and returns. In the first case its potential energy is at least 216(1−.9²)²/4. In the second, applying the arithmetic–geometric mean bound on the two trips between these radii gives spatial energy at least

    √2 ∫ from ε to .9 of (1−s²) ds.

Indeed the derivative of the radius is bounded by the norm of the spatial derivative. At ε = 0 both bounds exceed 1.04 × .88. They still do for all sufficiently small ε > 0. Thus if E(T) < .88 the continuum minimum radius stays away from zero at and after T.

Take a grid step pair ending just at or after T. By the finite-time convergence above its [115 half-step energy](../115-protect/PLAN.md#the-recurrence) tends to E(T). In the expression for that energy, velocities and midpoint gradients converge uniformly to sampled values at T. The d²‖∇ₕvᵢ‖² correction for the actual grid velocity vanishes because d/h is bounded and neighboring velocities differ by o(1). The sums converge by integration of continuous functions. Consequently one may use H = .88 and J = 1.04 H in [115's induction](../115-protect/PLAN.md#why-the-small-energy-defects-cannot-add-up-indefinitely) on all sufficiently fine grids.

To see that its conditions hold, a = 1−(d/h)²−d²/2 stays bounded away from zero. The step bound D = √(2d²J/(ah)) is O(√h). The spatial midpoint energy bound E₀ of 115 tends to J, so its radial bound S₁ on midpoint magnitude stays bounded. Thus M stays bounded, λ stays positive and bounded away from zero, 8dSD/λ² tends to zero, and ξ and η tend to one. This suffices since γ > 0. The midpoint polygons then have spatial energy at most J+o(1) at **every** subsequent step. The preceding radial argument keeps their minimum radius uniformly positive. Each full time segment stays within D/2 of its midpoint, excluding all further zeros. The initial polygon of this argument has the same winding as u at T by uniform closeness, proving the claim.

### What remains open

A rigorous enclosure of the continuum field, velocity and spatial derivative at one time could certify the low energy and identify the integer by comparison with a known nonvanishing profile. A statement about the full history needs an additional test for simple zeros and nonvanishing endpoints. The probe comparisons and the error estimate with its potentially large exp(CT) do not supply those checks.

## Reproduce

Run `python run.py 138` at the project root. Run `python -B experiments/138-refine/check.py --details` for the archived comparisons and add `--replay` for separate evaluation of both methods. The quick checks depend on the archived floating-point trajectories. The replay uses different spatial arithmetic, a ray-crossing winding count and subdivision of bilinear candidates, allowing 2 × 10⁻⁶ for absolute discrepancies in stored field probes, event corners and terminal diagnostics. It is still a floating-point check.

The [trial table](trials.csv) gives the grid and terminal diagnostics. In [events.csv](events.csv) each late zero has its tick, left bond index, sign, time, position and four complex corners ordered around the cell with time first. [local.csv](local.csv) stores the complex field probes without phase alignment. Position and time use physical units.
