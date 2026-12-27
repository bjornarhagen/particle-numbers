# 106 · How much energy must a wound ring spend to reach zero?

[72](../72-slips/) could rule out a future zero on 46 of 78 continuum restarts. Its bound asks how cheap a zero can be. Here we also charge for the phase gradient **on the way** to zero. This might protect rings that already spend more energy on their turns than a zero alone would cost.

This plan precedes our inspection of the [103](../103-neighborhoods/) results. We already know from a preliminary floating-point calculation that all 78 reported energies in 72 should clear the new bound. The test on 72 will use the saved decimal vertices themselves. Its purpose is verification.

## Conditions

Use a continuous evolution of a complex field on a circle of length L with nonincreasing energy

    E = ∫ [ |uₜ|²/2 + |uₓ|²/2 + (1−|u|²)²/4 ] dx.

Assume finite spatial H¹ energy and continuity in space and time. Imagine restarting the damped wave of 72 from specified piecewise-linear data. We make no assertion about reaching these data in the continuum from the original launch. We make no assumption of future monotonicity for a numerical solver.

## Before the first zero

Let m be the absolute winding. For m > 0 choose 0 < ν < 1/√3 and put

    r = √2 ν,    Q = 1−ν²,    j = ν Q,    c = ν²/2−3ν⁴/4.

Require the initial minimum radius to exceed r. Before a first zero, the minimum must hit r while the field still carries m turns. Orient it by conjugation if necessary. Write u = ρ exp(iθ). Completing the square in θₓ extracts 2πmj from the energy. The remaining potential after adding Lc is

    F(ρ) = (1−ρ²)²/4 − j²/(2ρ²) + c
         = (ρ²−Q)² (ρ²−r²)/(4ρ²).

At this first crossing ρ ≥ r. Choose r < R ≤ √Q. If the maximum radius is at most R, potential alone costs at least A = L(1−R²)²/4. Otherwise each of two arcs from a minimum to a maximum costs at least ∫ᵣᴿ √(2F) dρ by the arithmetic–geometric mean inequality applied to ρₓ²/2 + F. The second bound is

    B = 2πmj − Lc + √2 [Q(s−r atan(s/r)) − s³/3],
    s = √(R²−r²).

Thus E < min(A,B) suffices to exclude any future zero. For m = 0 use ν = 0 and the radial bound directly at a zero, with the term containing atan set to zero. For any m this zero-turn bound is also a valid comparison.

Use p = 3.141592653589793 < π and ν = p max(2m−1,0)/L. For t = R² the inequality atan(r/s) ≥ rs/t gives the following lower estimate for B by atan(s/r) = π/2 − atan(r/s).

    p (2m−1) νQ − Lc + √(2(t−r²)) [Q(1+r²/t)−(t−r²)/3].

Use rational arithmetic and round the square root down to 16 decimal places. Bisect [r²,Q] 40 times to balance this lower estimate and A. Use the last midpoint. Any interior choice gives a valid bound. If ν is out of range, count no success for this rule. Require a strict energy margin of 10⁻⁶. Use the same margin for radius tests.

## Two kinds of input

1. For 72 use the exact decimals of the final displacement and centered velocity. Check the winding, smallest distance from zero on every chord, and exact energy of linear interpolation on each edge. Also apply the estimate below to the separate half-step reading.
2. For 103 the full fields are absent. Use the recorded half-step energy and late chord minimum. These tests are conditional on those two numbers and the computed winding. Inflate the energy and reduce the chord minimum by 10⁻⁶ each as a sensitivity allowance. This allowance is not a proved error bound. The restart uses the midpoint of the last two displacement layers and their difference divided by the time step. No filtering.

For the last two layers b,u put w = (u+b)/2, v = (u−b)/d. Write K(f) = h Σ|f|² and G(f) = K(∇f) for the forward difference divided by h. The half-step ledger in 72 satisfies

    P = h Σ |1−conj(b)u|²/4,
    H = (1−d²/2) K(v)/2 − d² G(v)/8 + G(w)/2 + P
      ≥ a K(v)/2 + G(w)/2 + P,    a = 1−(d/h)²−d²/2.

Require a > 0. Then |u−b|² ≤ D² = 2d²H/(ah) at every vertex. Thus if the minimum chord of u exceeds r + D/2 the midpoint polygon also clears r and preserves winding. The nodal potential at w exceeds P by at most (√(H/h)/4 + D²/64)d² K(v). Linear interpolation adds at most h² G(w)/12 to the potential because the Hessian of (1−|w|²)²/4 is bounded below by −1.

For the piecewise-linear velocity, ∫ |v|² dx = K(v) − h² G(v)/6. All planned grids have (d/h)² ≤ 2/3. The exact correction therefore pays for the negative term in H. The resulting energy upper bound is

    H max(1+h²/6, 1 + d²(1/2 + √(H/h)/2 + D²/32)/a).

Compare with a weaker bound using only ∫ |v|² dx ≤ K(v), replacing the second argument of max by (1 + d²(√(H/h)/2 + D²/32))/a.

## Tests

* Primary transfer test across **all 7,488 target trajectories** of 103. Require at least 80% to clear the midpoint bound. Count unresolved runs as failures. Report results by width, mesh, winding, and nonzero turns. The additional winding term must rescue at least 12 resolved nonzero records over the optimized radial bound for a separate claim of improvement. Repeated masks and symmetry controls are dependent. Also give counts for the ordinary middle grid alone. Report cases where different grid outcomes each receive protection.
* On every 72 trajectory compare the recovered half-step ledger with the saved value and the exact energy of its reconstructed midpoint with both upper bounds. Compare the direct test on the final centered data with the original 72 test and with the optimized radial bound.
* For each L = 216, 256, 288, 432, 576 and m = 0,…,8 test the threshold against a nearly saturating dip reaching exactly r. Use ρ² = r² + z² with z = √(1−3ν²) tanh(√((1−3ν²)/2) dist(x,0)) and θₓ proportional to ρ⁻² with total angle 2πm. For m = 0 use a real field. Compare with an independent numerical integral. Include any other encountered lengths and windings in range.
* Try to break the rule by removing the initial radius condition. At L = 256 place a plateau of length 1/2 at radius .01 with linear ramps of length two to radius one. On the plateau replace u by .01[(1−λ)exp(2πi·5x/(1/2)) + λ] for λ = 0,…,1 in steps of 1/16. Check the energy, winding and minimum radius. A decreasing-energy path is a test of the energy argument alone.
* Try to break the midpoint estimate by ignoring its restriction on d/h. Use constant w = 1, alternating imaginary v of magnitude .25 on a 256-unit grid at h = 1/16, and step ratios .4, .8, .9. Check the exact energy against both estimates, including the intentionally invalid application at .9.
