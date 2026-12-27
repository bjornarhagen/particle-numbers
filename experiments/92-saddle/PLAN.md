# 92 · Why does a distant turn arrive late?

In [86](../86-cones/) a minute change in launch strength could unlock an extra positive turn after time 80. We had already seen the delays at the upper ends of those brackets. [83](../83-thresholds/) also brackets a change at stronger damping. We have not measured the new offsets or the growing mode below. This plan separates three questions.

1. Can one reference trajectory and one crossing predict several later crossings without fitting a slope?
2. Do nearby fields actually separate at the predicted rate and in the predicted direction, well before crossing zero?
3. Does the explanation survive changing the observation time, solver, boundaries and launch precision?

## Prediction under test

Keep the [72 equation](../72-slips/PLAN.md), in its dimensionless units,

    u_tt + γ u_t = u_xx + (1 − |u|²)u.

Near a dividing trajectory we hypothesize slow motion along a family of stationary profiles with one growing direction. A deviation initially proportional to a launch difference δ should grow like δ exp(∫λ dt). Reaching a fixed size from ten times closer should take another ln(10) in integrated growth. Changing the subsequent trip from that size to a zero can spoil a crossing forecast even if the small-signal growth is correct.

For a **local** candidate use the Langer–Ambegaokar stationary profile as given by [Qian, Ren and Sheng, Appendix A, Eq. A1](https://web.math.princeton.edu/string/references/supercond.pdf#page=17). Their time evolution and physical setting differ from ours. Write z = y − c, a = √(1 − 3k²), b = a/√2, T = tanh(bz), S = sech(bz) and E = exp(i(φ + kz)). For |k| < 1/√3,

    U = E (aT − i√2 k)
    U'' + (1 − |U|²)U = 0
    Im(conj(U) U') = k(1 − k²).

We do not impose this state or its phase increment around the ring. For a frozen infinite-line profile the spatial linearization is L v = v'' + (1 − 2|U|²)v − U² conj(v). Substitution of v = ES(P T + iQ), with real P and Q, uses S' = −bST and (ST)' = bS(2S² − 1). The coefficients of EST and iES transform by

    [ −3a²/2     3√2 ka    ]
    [  √2 ka     a²/2 − 4k² ] .

The trace is −(1 + k²) and the determinant is −3a⁴/4. The positive eigenvalue, coefficient ratio and growing rate for our second-order equation are

    Λ = (√((1+k²)² + 3a⁴) − (1+k²))/2
    P/Q = 3√2 ka/(Λ + 3a²/2)
    λ = (√(γ² + 4Λ) − γ)/2.

Independently check this direction against the largest eigenpair of the real, two-component spatial linearization on [−24,24] with zero perturbation at both ends. Use k = −.50, −.35, 0, .20, .44 and h = .2, .1. Require absolute eigenvalue error < .001 and absolute cosine > .999 on the finer grid. This checks the formula in a static problem. Applying it to an evolving region is the risky step.

## Find each numerical transition separately

Use the unmodified split launch of [86](../86-cones/cones.py), u = 1 and u_t = i s(x). Use y = x − 128 wrapped into [−128,128), so the broad fall is at y = 0. A cyclic translation puts that region at the center of the array. The 256-unit ring, subtracted mean and normalization stay fixed. A denotes the multiplier of the angular velocity. The ratio r is time step d divided by spacing h.

* At γ = .08 take h = 1/32, 1/64, 1/128, r = .4 and .8, and grid shifts .375 and .875 in units of h. Add h = 1/256 at r = .8 and shift .375. Start from the matching lower and upper strengths in 86 and bisect 20 more times.
* Transfer the test to γ = .12, h = 1/32, 1/64, 1/128, r = .4 and .8, shift .375. Start from [5.15,5.95] as indicated by 83 and bisect 38 times. Score this family separately. Its bracket is known. Its delay law is untested.

Rerun the two endpoints. Classify by positive **net** slip inside |y| ≤ 12 by time 192, both ends of the bond inside. Save every spacetime patch anywhere on the ring. Check the oriented triangle counts on both diagonals against direct winding at every solver step. A segment or diagonal within 10⁻⁸ of zero, count mismatch, maximum half-step energy ledger error above 10⁻⁶ or peak absolute charge differing from the initial half-step value by more than 10⁻⁶ makes a run unresolved. Use the [corrected segment projection](../95-chords/PLAN.md) on the six edges and diagonals and verify their threshold decisions independently. There is no .7 late-distance test in this study. Stop that search on a bad bracket or unresolved bisection. Retain the failure and report any sampled reversal. A sequence of bisections cannot rule out narrow additional transitions.

Call the final midpoint A*. The expected final width is about 2.91 × 10⁻¹². This is the search width for a finite-time decision on one mesh. **It is not the uncertainty in a common continuum strength.** Report the absolute shifts across h, r and sampling origin, as well as timing differences at offsets relative to each mesh's own midpoint.

Run A* and pairs A* ± δ with δ = 10⁻⁴, …, 10⁻¹⁰ through time 192. Expect exactly one positive event on the plus side and none on the minus side in the distant window. On both dampings extend these 15 runs to 384 for h = 1/128, r = .8, shift .375. Compare decisions at 80, 120, 144, 192 and where available 384. Retain events outside the window as well. Do not use late events to adjust the bracket.

## One anchor, three held-out offsets

For each unambiguous single positive slip find the barycentric time of the zero on each triangulation of its spacetime patch. Use their mean, report their separation and compare to the end of the recorded solver step. The step bounds interpolation times on this patch. It supplies no bound on the continuum trajectory.

From A* alone sample the local field, velocity and its launch derivative every .25 through time 192. Sample positions every .125 with the original mesh shift. In |y| ≤ 4 locate the lowest squared magnitude and use the vertex of its three-point parabola for c and the minimum power. Take k = −√(minimum power/2) since phase decreases along the broad fall. Take φ from the phase of the interpolated field there minus π/2. An edge minimum, nonpositive curvature or power, or |k| ≥ 1/√3 gives no rate. No clipping or extrapolating missing rates.

Let t₆ be the measured crossing at +10⁻⁶. Predict the first time t after t₆ with

    ∫[t₆,t] λ(k(s),γ) ds = ln(10⁻⁶/δ).

Use linear interpolation and cumulative trapezoids. The primary test requires a valid bracket, the expected two sides at the anchor and each test offset and **all** absolute crossing errors ≤ 1.5 time units for +10⁻⁷, +10⁻⁸ and +10⁻⁹ on every mesh at γ = .08. Apply the same rule separately at .12. Missing forecasts or observed crossings fail the test. Report mean and worst absolute errors and signed errors by offset. +10⁻¹⁰ is a precision stress test. Do not move the anchor after observing results.

Compare with a straight line in log offset through +10⁻⁵ and +10⁻⁶, constant λ at the anchor, constant λ for zero current, and the measured gain of the field derivative on A*. The latter replaces the integral by ln(||v_A(t)||/||v_A(t₆)||). Score all on the same targets. An accurate fit also attained by simple extrapolation gives little evidence for a unique mechanism. These conditional predictions require threshold searches and a reference evolution.

## Separate growth from the recorded zero

Compute the exact linearization of each discrete update on A*. Use v_A = ∂u/∂A with zero initial displacement and the angular velocity at A = 1 as initial imaginary velocity. The derivative of the force is (1 − |u|²)v − 2u Re(conj(u)v). For independent measurements use the two finite-amplitude runs, with no dependence on the slip detector. Norms below are root mean squares over the fixed |y| ≤ 6 sample, and cosines use the real inner product of the two field components.

* Find the first time D = ||u₊ − u₋||/2 crosses .005 upward. Apply the same integral and controls with the corresponding departure time at 10⁻⁶ as anchor. Require all three errors ≤ 1.5 on every mesh, separately from the crossing test. Repeat at .002 and .01 to expose threshold sensitivity. Also report first dips below .25 and .10 in the plus field. All are linearly interpolated on the .25 sample clock.
* On each held-out pair, check ||(u₊ − u₋)/2 − δ v_A||/(δ ||v_A||) while the prediction δ ||v_A|| is between 10⁻⁶ and 10⁻³, up to the first .005 departure. Require nonempty samples and mean error ≤ .03 per pair. This tests both linearity and numerical sensitivity.
* Test the stationary profile, mode and growth on the midpoint throughout [t₆ − 8, t₆ + 8]. Require the complete sampled interval. Separately score mean relative RMS field error ≤ .05, mean RMS error in the current ≤ .05 and mean ||u_t||/||u|| ≤ .03. Use centered differences on the .125 sample for the current. Call k effectively constant only for a range ≤ .01. A profile can match while its parameter drifts.
* Require mean absolute cosine ≥ .95 between v_A and the predicted growing mode and mean relative error ≤ .10 between λ and the centered two-unit log derivative of ||v_A||. Compare cosines with iU, U' and the zero-current growing direction at the same center and phase. Report these tests separately even when the timing works. For convergence require crossing-time spreads ≤ .25 across the meshes at each held-out relative offset. Also compare predictions using every second time sample.

## How to try to break the explanation

At h = 1/64 and 1/128, r = .8, shift .375, both dampings, run these challenges.

* Double the length to 512. Insert 128 units of the adjacent constant plateau at each of y = −90 and +90. Keep the old velocities and normalization exactly. Replay the original A* and both signs at offsets 10⁻⁶, 10⁻⁸ and 10⁻¹⁰. Verify exact equality on |y| ≤ 6 through time 88 from the stencil reach 6 + 88/.8 = 116 and the unchanged central 119 units. Report first observed discrepancy and any later change of side or time. A time difference above .25 at a nonzero offset or a changed side defeats box robustness. The altered global launch can change total energy and charge.
* Add deterministic smooth velocity errors with RMS 10⁻⁸. Use two unit-RMS sums of 12 sine waves with equal weights, wavenumbers 2πm/256 for m = 1,…,12 and independent uniform phases from NumPy PCG64 seeds 9201 and 9202. Take both signs ε = ±10⁻⁸ at δ = −10⁻⁸, 0, +10⁻⁸. For each shape propagate its derivative v_s on A*. Use the sample nearest t₆ − 4 and predict the positive side when δ + ε Re〈v_s,v_A〉/||v_A||² > 0. Mark estimates within 100 bisection widths of zero undecided. Require all decided sides correct, report coverage and compare with ignoring the perturbation. There is no random forcing after launch.
* At h = 1/128 only, change arithmetic by multiplying A by the already normalized velocity at unit strength. Compare both signs at 10⁻¹⁰ and the original midpoint. Report any shift in side and timing. This is a limited roundoff check. It cannot bound all numerical errors.

The study has at most 893 trajectories and two concurrent workers. Preserve the search decisions, every crossing patch, sampled local diagnostics, representative complex midpoint profiles and forecasts. Distinguish numerical calibration, held-out delay tests and precision challenges in reporting. A successful result would concern this one type of fall in a classical field, with no claim about a particle species or universal constant.
