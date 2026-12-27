# 70 · How closely can we time a cancellation?

In [67](../67-drive/), 32 equally spaced pushes nearly canceled. The remaining inner-charge variation changed sevenfold after refinement. This motivates a sharper test. Can we predict the leftover motion by measuring one push in the same box and using an absolute clock for the whole train?

## Freeze the clock before each train

Use w = 0.988 and 32 positive pushes as in 67. Reserve a new combination of w = 0.986 and 24 positive pushes. Use both grids of 67, (h, d) = (0.25, 0.1) and (0.125, 0.05), each with radius 320 and the same damping from 240. Repeat the first profile on the wider main grid with radius 512. Use the exact charge-preserving phase rotation from 67 at each kick.

Before the trains, record the change in charge inside radius 12, Q12, after one weak push ε₀ = 0.00001. Use samples every 10 time units through 48,000. Fit a sinusoid and constant on [10000, 46000), starting from the strongest tapered Fourier peak between angular frequencies 0.005 and 0.025. Refine by minimizing the unweighted least squares error. Use this measured period P and complex amplitude C for every train at the corresponding profile and mesh. Use the linear eigenfrequency from 37 only for comparison. Do not tune to a train.

## Three ways to schedule the kicks

Number the N kicks by j from zero. Aim at delay D = P(1 + 1/N) so that the contributions cover a whole turn in phase.

* **Fixed.** Use delay 811 for the first profile on every mesh. For the second profile freeze the main-grid measured target delay rounded to the nearest 0.1 on both meshes.
* **Rounded delay.** On each mesh round D to its nearest time step, then multiply by j.
* **Rounded time.** On each mesh round jD to its nearest time step separately. This keeps the error in every scheduled time at most d/2. Measure whether it actually reduces the remaining oscillation.

Use individual pushes of 0.00001 and 0.0001. Keep coincident schedules in the results, allowing reuse of their identical evolution. This gives 30 schedule and strength combinations plus five calibrations. Save all pulse times. Time in the response records starts with the last pulse.

## Predictions and decisions

Score both an earlier [4000, 10000) and a later [10000, 16000) window on samples 10 units apart. Subtract each series' own window mean. Report the absolute standard deviation of Q12 and divide it by the same coherent reference B = N (ε/ε₀) |C| / √2 for all schedules at the given grid, profile and strength. B is the root mean square of a sinusoid if all kicks added in phase.

1. For the weaker trains predict that rounding absolute times will reduce the **late absolute standard deviation by at least a factor of five compared to the fixed spacing**, on both grids and in the wide repeat. Separately test whether it improves over the rounded delay at all five settings. Keep ties and failures. A fixed spacing already close to the true cancellation may leave little room for improvement.
2. Use two waveform forecasts. First sum the fitted sinusoid translated by the age of each pulse. Second sum the actual single-pulse trace with the same translations, using local cubic interpolation on the recorded time grid. Scale both by ε/ε₀. Neither prediction can use the train response. Measure the root mean square of each residual divided by B. On the weaker trains test an error below 0.001 of B for the full-trace prediction in both windows. Also compare to the error from predicting zero variation. Call the full trace informative for a particular record only if its error is **less than half the observed standard deviation**. Report the number of successes over all schedules and separately for rounded times. This second test guards against explaining a small signal merely by predicting that it is small.
3. Compare the two strengths. If the normalized residual is dominated by a linear tail it should remain approximately fixed. If omitted higher-order terms dominate, reducing ε may improve the scaled forecast. Test whether all five late full-trace errors at rounded times decrease by at least a factor of two when weakening the pulses. Two strengths cannot identify an asymptotic power. Compare both time windows and the wider repeat before interpreting a possible floor.

Record charge balance including absorption, with tolerance 10⁻⁷ of launch charge. Check interpolation on a known sinusoid and verify the timing and fits independently. Time sampling, radiation and nonlinear effects may limit all three tests. The finite records cannot establish exact silence.
