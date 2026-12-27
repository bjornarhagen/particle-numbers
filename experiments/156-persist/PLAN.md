# 156 · Can the two harmonics make a permanent turn?

[153](../153-odd/) addresses a finite time. Extend this to an all-future-time result using a longer ring and moderate damping. Keep the initial velocity purely imaginary and the initial field constant. Require an explicit trajectory bound, an integer winding test and a terminal barrier against all future zeros.

## Choice of data

The equation on a ring of length 8π is

    u_tt + (1/2)u_t = u_xx + f(u),   f(u) = (1−|u|²)u,
    u(0,x) = 1,    u_t(0,x) = i (2 sin(x/4) + sin(x/2)).

This longer ring can carry a uniform twist at low energy. The stationary profile √(15/16) exp(−ix/4) has energy 8π(1/32−1/1024), about .761. This gives room below the zero barrier proved later. We do not assume convergence to that profile.

We chose this example from a binary64 pilot with the ten amplitude pairs of 153 at γ = .061, .5 and 1.5. Use one cycle on 128 sites, spacing 8π/128, centered steps .02 and the usual older layer 1−d(1+γd/2)u_t(0). At times 0,.1,…,39.9 record sampled winding and estimate energy from the centered velocity, adjacent differences and nodal potential. At γ = .5 the pairs (2,1),(3,2),(5,2),(8,3) had nonzero winding and sampled energy below .77. At γ = 1.5 the pairs (8,3),(10,4) did so below .9. None at γ = .061 did so below .9. We selected the smallest pair with a positive screen. This was an exploratory screen with uncontrolled error. No other pilot informed the parameter or endpoint choices.

## Reference and full residual

Use a piecewise time polynomial as in [153](../153-odd/PLAN.md#a-reference-curve-for-every-time), with H steps per unit, time variable s from 0 to 1 on each step, modes exp(i l x/4) for −K ≤ l ≤ K, time degree p and coefficient scale S = 2^b. Start with a[0,0] = S, a[1,±1] = ±S/H and a[1,±2] = ±S/(2H). All other initial coefficients of degree zero and one vanish. Set the next start to the column sums and the sums weighted by time degree respectively. Both w and w_t are continuous across boundaries.

Form the coefficients C of w² conj(w) before division by S³. Conjugation reverses spatial frequencies because the coefficients are real. The continuum residual in units of 1/(16S³) has integers

    R[j,l] = 16 C[j,l] + S² [
        16H²(j+2)(j+1)a[j+2,l]
        + 8H(j+1)a[j+1,l]
        + (l²−16)a[j,l] ].

Take absent entries as zero. Construct degree j+2 by rounding the cancelling value to nearest, ties up, for 0 ≤ j ≤ p−2 and |l| ≤ K. Keep the entire residual through degree 3p and spatial index ±3K.

## An error norm that uses the damping

Let α = 1/4, γ = 2α, m = 3/2. All norms in this part use mean square over the period of length L = 8π. The physical energy below uses the integral, without division by L. For e = u−w write z = e_t+αe and

    Y² = ‖z‖² + ‖e_x‖² + m² ‖e‖².

The one-dimensional argument in [153](../153-odd/PLAN.md#error-bound-through-the-final-time) gives ‖e‖∞² ≤ (1/m²+L/m)Y² < 25Y². Use π < 22/7 as verified in [147](../147-continuum/). In particular, Y < 1/4096 implies ‖e‖∞ < 5/4096.

On each interval form the complete polynomial |w|². Let U be the sum of absolute values of its coefficients and V = max(0, 2 times its constant coefficient − U). These bound |w|² from above and below. Require U ≤ 36. While Y < 1/4096, the squared radius of every point of the segment from w to u lies between V−1/64 and U+1/64 since (12+5/4096) × 5/4096 < 1/64.

Let A = 1+α²+m² = 53/16. Adding (α²+m²)u to f(u) = (1−|u|²)u gives a function with real derivative eigenvalues A−|u|² and A−3|u|². Its Lipschitz bound along the segment is

    B = max(A−V+1/64, 3(U+1/64)−A).

Denote the signed residual of w by r. From z_t = e_xx−αz+α²e+f(u)−f(w)−r and e_t = z−αe, integrate by parts to get

    (Y²)′/2 = −αY² + ⟨z, f(u)−f(w)+(α²+m²)e−r⟩
             ≤ λY² + ‖r‖Y,      λ = B/(2m)−α.

Thus Y′ ≤ λY + ‖r‖, using a positive regularization at Y = 0. Take λ⁺ = max(0,λ). On any partial interval a bound on Y is

    ((8H+λ⁺)/(8H−λ⁺))⁴ (Y_start + I),
    I = Σ_j ceil(√(Σ_l R[j,l]²)) / (16 S³ H (j+1)).

Require λ⁺ < 8H. The multiplier bounds exp(λ⁺/H) by (1+x)/(1−x) ≥ exp(2x) for 0 ≤ x < 1. The integral of ‖r‖ is bounded by I using Parseval on each time coefficient, then the triangle inequality and the integral of s^j. Round the resulting Y upper bound up to multiples of 2⁻¹²⁸. Requiring Y < 1/4096 on each step closes the continuity argument, so the starting bound advances to the next step.

## Terminal energy and winding

Let c_l and v_l denote the Fourier coefficients of w and w_t at the endpoint and d_l those of 1−|w|², all including their scale factors. Set

    J = Σ_l ( |v_l|² + (l/4)² |c_l|² + |d_l|²/2 ).

Then the reference energy is 4πJ. To bound the actual energy, use the triangle inequality in the joint norm of (u_t, u_x, (1−|u|²)/√2). The first two components differ from the reference by joint norm at most √(1+α²/m²) Y, using e_t = z−αe. The last differs by at most (12+5/4096)Y/(m√2). The two squared constants sum to less than 36, giving

    E(u) ≤ 4π (√J + 6Y)².

Test this with π < 22/7 and Y < 1/4096. For winding require |c_−1| > Σ_{l ≠ −1} |c_l| + 5/4096. Linear interpolation to the single negative harmonic then avoids zero and gives winding −1, including for all velocity perturbations passing the Y tests.

## A radial barrier on the shorter ring

Suppose the field at some time vanishes. Put R = max |u|. For R ≥ .95, the cost of going from zero to .95 and back is at least √2(.95−.95³/3) > .939 by [138's argument](../138-refine/README.md#why-the-winding-can-survive-for-all-future-times). Use √2 > 1.4142.

For 0 ≤ R ≤ .95 first retain the minimum potential density (1−R²)²/4 around the entire ring. Pair the remaining potential with gradient cost on the two paths. Using √(a²−b²) ≥ a−b²/a at a = 1−s², b = 1−R², gives

    E ≥ 2π(1−R²)² + √2 ∫₀ᴿ √((1−s²)²−(1−R²)²) ds
      ≥ √2(R−R³/3) + (2π−√2 ∫₀ᴿ 1/(1−s²) ds)(1−R²)².

The last integral is below 3 by right endpoint rectangles on [0,.5], [.5,.8], [.8,.9], [.9,.95]. The coefficient of (1−R²)² thus exceeds √2 because π > 3. Since (1−R²)² ≥ 2/3−R+R³/3, the energy is at least 2√2/3 > .939. Therefore an energy below .939 excludes zeros thereafter by monotonicity. The continuum solution is global as in [138](../138-refine/README.md#smoothness-and-the-reach-of-the-pulses).

## Tests and failure conditions

Try (K,p,H,b) = (32,10,8,48), then (128,16,16,80) if needed. Start the exact case with Y = 0 at time zero. On the first failure of U ≤ 36, λ⁺ < 8H or the Y bound, retain the failing row and abandon that reference. Otherwise at each integer T = 8,…,24 test the two terminal conditions. Stop at the first T for which both the energy and harmonic dominance bounds pass. For the energy test take √J rounded up to multiples of 2⁻⁸⁰. Report every tested T and all failed attempts. Failure at T = 24 without a usable certificate ends that attempt.

Predict that the first ladder entry fails and that the second succeeds by T = 24 if reached. For the first successful reference, re-run the error propagation for initial velocity perturbations of root mean square at most 2⁻ʲ with j = 16,24,32,40,48,56,64,72,80, keeping u(0) = 1. Require smooth periodic perturbations without any symmetry assumption. Predict that at least one perturbation size passes at the same T. The energy and dominance bounds use a uniform Y cap, so every such pass gives the same permanent −1 turn. A failed bound leaves the actual result open.

As exact controls, changing the sign of the second harmonic reflects x to 4π−x and gives the opposite integer, preserving the initial velocity distribution. Removing either harmonic restores a reflection fixing both initial data, hence forces zero winding whenever defined by the same argument as [153](../153-odd/).

Retain the decision ledger in `attempts.csv`, the polynomial coefficients and per-step error bounds in `steps.csv`, and the endpoint comparisons in `targets.csv`. The full independent replay must test initial data, joins, all coefficients of the residual including both truncation tails, the radius bounds, each Y update, energy and harmonic dominance. Distinguish a fast audit conditional on saved residuals from complete verification. This study concerns a selected continuum example. It would not identify the winding for the original binary launch, or prove an eventual limit for the shape of the field.
