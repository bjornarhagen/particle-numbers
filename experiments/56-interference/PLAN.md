# 56 · What remains when opposite packets cancel?

Use the complex field of [02](../02-box/) in one space dimension with damping off. We test opposite **phase** displacements of the same shape. The whole field is u and the resting vacuum is u = 1.

* Set f(x) = cos⁸(πx/12) for |x| < 6 and zero elsewhere. Let L = f(x + 12 − t), R = f(x − 12 + t), θ = A(L − R). Start the nonlinear wave with u = exp(iθ) and its exact time derivative at t = 0. Test A = 0.025, 0.05, 0.10, 0.20, 0.40 and 0.80 radians. Evolve both Cartesian components. The nonlinear force is (1 − |u|²)u.
* Compare with the freely traveling phase prediction exp(iθ). For a single packet this is exact at any A. For the pair it predicts u = 1 everywhere at t = 12, but uₜ = −2iAf′. At t = 24 it predicts two separated packets with the original displacements exchanged. Run two numerical controls, the linear scalar wave θ at A = 1 and a single nonlinear packet exp(i A L) at A = 0.80.
* Use a centered second-order scheme on [−72, 72] with spacings 1/8, 1/16, 1/32 and 1/64, and time step half the spacing. The stencil reaches at most one new site per step. Starting inside |x| ≤ 18 it cannot reach the boundaries by time 24. Sample whole-line norms and energy every half time unit. Save the field and its velocity at 12 and 24 on a shared grid from −20 to 20 at spacing 1/8.

## Decisions before running

Use spatial L² norms. Divide the error in field by the norm of the initial phase displacement and the error in velocity by the norm of the initial phase velocity. Apply these rules to the finest grid unless otherwise stated.

1. For each control, require the largest normalized error across the two quantities and two times to be below 0.001 and to decrease by a factor between 3.5 and 4.5 on the last refinement. Require relative energy drift below 0.00005 in every finest-grid run.
2. For the weakest pair, require both errors below 0.05 at both times, with speed norm at overlap within 0.03 of √2 times the initial speed norm. For the strongest pair predict a departure above 0.10 in at least one of the two normalized errors at time 24. Compare against the single-packet control to check for distortion during free travel.
3. A competing explanation for apparent cancellation is that the field changes length during overlap. At t = 12 and 24, fit the slope of log ‖|u| − 1‖ against log A over the three smallest amplitudes. Predict 1.9 to 2.1. Independently predict the signed length change A²ρ by solving

```text
ρₜₜ − ρₓₓ + 2ρ = 4 f′(x + 12 − t) f′(x − 12 + t)
```

   with zero initial data using Fourier modes and time quadrature. Require the spatial error in |u| − 1 at A = 0.025 to be within 2% of the norm of this prediction at both times on the shared grid. A nonzero response that agrees in sign, position and scale challenges an explanation based only on discretization error.

Keep failed tests visible. This experiment concerns displacements and velocities. It supplies no spatial vortices and does not test whether two topological defects annihilate.
