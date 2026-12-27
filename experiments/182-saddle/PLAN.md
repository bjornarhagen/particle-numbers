# 182 · Where does the lasting turn come from?

At q=1 the first turn gained at tick 1,840 is lost at tick 1,855. The pair can disappear without changing the net count, as suggested by [165](../165-fold/). On the other hand the two endpoints q=0 and q=1 are in different basins by [181](../181-basin/). Is there a local shape that explains waiting for a **lasting** difference between the two sides?

Use the grid, launch and slot 1 gain q of 165 with fixed calibration. Follow each trajectory to tick 6,000, time 150. Distinguish the first difference between two winding records from the last time the records agree. The first can be reversed. The last is known only through our final tick.

## Find a candidate transition

First use q=j/64 for 0≤j≤64. Save the windings at ticks 1,688, 1,940, 2,400, 4,000 and 6,000 and the final half-step energy H from [115](../115-protect/PLAN.md). Record first and last winding changes after tick 1,688 if any. Use complex binary64 time stepping. Starting at tick 1,688, measure winding on each polygon by its oriented angle sum. At the last tick report minimum chord distance to zero. An unresolved final winding, distance below 10⁻⁶, a nonfinite field or a maximum radius exceeding 8 invalidates a terminal classification. Use a second implementation with real components and signed ray crossings for replay.

1. Predict both archived endpoints, namely W=−2 and −1, and all coarse final H<.75. Predict the only final windings on the coarse sweep will be those two. Test separately if there is exactly one change in the ordered list.
2. Test if the local net count of [165](../165-fold/sweep.csv), added to W at 1,688, supplies the final W. Test separately whether this rule gives W at 1,940 and whether W at 1,940 alone predicts the final W. I expect at least one failure of the final prediction using the local window. Test also for a change of **final** winding across j=62,63,64 around the [165 lower edge](../165-fold/README.md#the-first-downward-transition). I expect none across those three samples.
3. Take the last adjacent coarse pair with W=−2 on the left and −1 on the right at tick 6,000. Bisect 32 times, retaining that pattern. Stop the search if no bracket exists or a bisection gives another winding or unresolved classification. Keep failures. Record any energy above .75 separately. Take the final midpoint q₀ as a numerical reference. Bisection selects a finite-time transition on one mesh. It need not locate either extremal boundary of 181.

Run the midpoint and symmetric pairs at q₀±δ for δ=10⁻⁵,10⁻⁶,10⁻⁷,10⁻⁸,10⁻⁹,10⁻¹⁰. Expect opposite terminal windings as in the search. For each pair seek the time of the first tick after their **last equal winding** at or after tick 1,688. Require W=−2 on both sides immediately before this last separation and W=−2 on the left and −1 on the right from the separation on. Test this pattern against all later ticks through 6,000. If it fails still record the final separation time when available. Save also the first disagreement at or after 1,688 and the count of later returns to agreement.

## Three rates fixed before looking

Use the [stationary dip and growing mode of 92](../92-saddle/PLAN.md#prediction-under-test). At phase gradient k put

    a² = 1−3k²,     T = tanh(az/√2),     B = sech(az/√2),
    U(z) = exp(i(φ+kz)) (aT−i√2 k),
    Λ = (√((1+k²)²+3a⁴)−(1+k²))/2,
    λ(k) = (√(γ²+4Λ)−γ)/2,      γ=.06.

The shape solves the continuum stationary equation on an infinite line. For motion near this shape the linearized spatial equation has a positive eigenvalue Λ, hence a growing mode with rate λ in equation time units. We test its relevance on this finite ring and grid. We do not assume convergence to the profile.

**Global prediction.** Suppose k=−p with p>0, and approximate the whole ring at the transition by this profile over [−L/2,L/2], L=216. The complex factor aT+i√2 p lies above the real axis. Its phase change tends to −π+2 atan(√2 p/a) as the ends move away. Use this limiting drop and require the total turn on the two-turn side to be −4π. This gives

    p L = 3π + 2 atan(√2 p/√(1−3p²)).

Solve on [.04,.05], checking the opposite endpoint signs and positive derivative of the left side minus the right. This predicts the growth clock using only the length, the two hypothesized outcomes and the damping. It sets a particular far-field phase gradient. It does not make the dip an exact periodic stationary solution. Compare to **k=0** and to a **local** rate estimated along the reference trajectory exactly as below.

## Departure before the integer changes

Use fixed coordinates y=(j−2960)h with h=1/16. This location is in the stretch where the seven extra events of [155](../155-stencil/) occurred. Sample the wave every .25 time units (10 ticks). On |y|≤6 measure half the RMS difference between the two fields of each pair. Seek its **first** rise through .005 using linear interpolation, starting from launch. Repeat with .002 and .01. No winding or zero locations enter this observation. Keep a missing clock separate. Expect the .005 departure before the last separation.

For the local rates find the smallest power |u|² on |y|≤4 on q₀, fit the minimum power and center by the parabola through it and both immediate neighbors, and use k=−√(minimum power/2) as in 92. If the minimizing site is on the boundary, curvature is nonpositive, fitted power is nonpositive or 3k²≥1, leave the estimate unavailable. Use the rate λ(k) when valid. Also propagate ∂u/∂q on q₀ by the [165 tangent recurrence](../165-fold/), recording its RMS norm on |y|≤6.

At the .005 departure time at δ=10⁻⁶, look 8 time units to either side on the .25 clock. In that interval compare the fitted p=−k with the global prediction. Test a mean absolute difference below .05. Compare U to the sampled field on |y|≤6 using the fitted center c, z=y−c and φ equal to the interpolated center phase minus π/2, once at the global k and once at the local k. Require mean relative RMS error below .20 separately, with every sample valid. Compute the absolute real-inner-product cosine of the tangent to the expected growing direction

    exp(i(φ+kz)) B [3√2 ka T/(Λ+3a²/2) + i].

Require mean cosine above .90 separately. As controls include the same mode at k=0 and the overall phase direction iU at the local k. Use linear interpolation of the field at the fitted center.

## Held-out forecasts and controls

Use δ=10⁻⁶ as the anchor for each clock separately. Predict time t from the observed anchor t₆ by

    t = t₆ + ln(10⁻⁶/δ)/λ(−p).

Use the global p above. For the three held-out offsets 10⁻⁷,10⁻⁸,10⁻⁹ predict all absolute errors ≤1.5 equation time units, the timing tolerance of 92. Score the final separation and the primary .005 departure separately. Report sensitivity at .002 and .01. Save 10⁻¹⁰ as a stress test outside the prediction. Also report signed errors. An unavailable time fails its test.

Keep all five [comparisons from 92](../92-saddle/PLAN.md#one-anchor-three-held-out-offsets) on the same targets.

* Set k=0.
* Extrapolate the measured time per decade from 10⁻⁵ and 10⁻⁶.
* Hold the local rate at its anchor value.
* Integrate the local rate from the anchor by trapezoids until reaching ln(10⁻⁶/δ).
* Take the first time after the anchor when the log of the tangent norm has increased by ln(10⁻⁶/δ).

Use linear interpolation of rates or log norms in time and linear interpolation in cumulative trapezoidal integrals. A missing local rate in an integration interval makes the forecast unavailable. Report mean and worst errors. Require the global rate to **beat** the zero-current and simple extrapolation controls on mean absolute error before attributing any extra predictive value to global phase quantization. Even then, similar accuracy from the other methods would weaken a unique interpretation. Durations in physical equation units are 1/40 of tick counts.

## Records and scope

Save `sweep.csv` for the coarse and offset runs, `search.csv` for bisection, `rates.csv` for reference measurements, `profiles.csv` for the shape and mode tests, `forecasts.csv` for observed times, model predictions and errors, and `controls.csv` for clock measurements and reversals including the first disagreement. A fast audit should check the arithmetic of the rates, selection and forecasts. Reconstruct the waves in the independent replay from identical gains. Check coarse and offset windings, final energies within .001, and clocks and all forecasts within .1 equation time unit for every offset through 10⁻⁹. Flag differences separately in bisection, at the reference itself and in the stress test. Keep the original midpoint even if a replay would have branched differently. Any failed comparison relevant to a claimed test limits its interpretation. If a required time or rate is unavailable, keep the associated claim unsupported.

These are numerical results. Observing final H<.75 in binary64 cannot by itself supply the hypothesis on exact energy in 181. Neither a long delay nor a fitted profile establishes the identity of a limiting stationary solution.
