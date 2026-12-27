# 131 · How fast does a protected shape settle?

**The integer can be decided long before the shape looks settled.** In the long-ring tests the winding was protected from time 150. The slowest exponential near the resulting shape can take 9,543 to 47,103 time units to fall by a factor of e at damping .06. This is a local time scale for small perturbations. The actual launches may excite that slow motion only weakly.

The length-216 case gives an instructive coincidence. At zero winding the fastest asymptotic damping is about .05818, close to the .06 used in [119](../119-launch/). Extending the ring changes the optimum dramatically.

| Length | Turns | Best damping γ* | Time scale at .06 | Time scale at γ* |
| ---: | ---: | ---: | ---: | ---: |
| 216 | 0 | .058178 | 44.13 | 34.38 |
| 216 | 1 | .058128 | 44.32 | 34.41 |
| 2,508 | 1 | .005010 | 9,543 | 399 |
| 2,544 | 3 | .004939 | 9,821 | 405 |
| 4,320 | 3 | .002909 | 28,348 | 688 |
| 5,568 | 3 | .002257 | 47,103 | 886 |

The table uses h = 1/16 and d = 1/40. The [full results](modes.csv) include other spacings. All twelve settings at lengths above 2,500 gave optimal damping within .1% of 4π/L. For a given grid and winding this prediction follows from the basic wave equation, independent of the positions of the marks that launched it.

## Where the time scale comes from

After [125](../125-limits/) excludes every other limiting shape, the limiting wave has constant radius and equal angle increments between neighbors. There is still a slow way to approach it. A long, gentle change of angle can span the whole ring. The restoring force on this perturbation is small because nearby angles almost agree.

For low winding and large length L at fixed mesh spacing, the [calculation](PLAN.md) gives three leading terms.

| Quantity | Long-ring estimate |
| --- | ---: |
| Damping giving the fastest slow-mode exponential rate | 4π/L |
| Time for that exponential to fall by a factor of e | L/(2π) |
| Corresponding time at fixed damping γ | γL²/(4π²) |

The factor 2π comes from one spatial oscillation around the ring. Critical damping doubles the corresponding frequency. A time measured by a factor of e means that a pure exponential has fallen to about 36.8% of its starting value. The actual field can include oscillations and prefactors. At critical damping, for instance, a term proportional to the step number times the decaying exponential can survive.

## What “fastest” means

Measure a small deviation from a given stationary twist after aligning the overall phase. Include both layers required by the discrete recurrence. Decompose that deviation into spatial frequencies. Each frequency has two restoring coefficients and each coefficient gives two time roots. The largest modulus R among the nonneutral roots determines the slowest exponential decrease per step.

The [proof](PLAN.md#is-the-slow-rate-real-for-the-nonlinear-update) shows this bound can be attained by arbitrarily small perturbations of the nonlinear field. Some initial conditions decay faster. It gives no time by which a large launch must have approached the twist closely enough to use this description.

Writing μ for a restoring coefficient and d for the time step, take the endpoint of the positive spectrum maximizing |1−d²μ/2|. The damping minimizing R is

    γ* = 2 √[μ(1−d²μ/4)].

Smaller damping leaves more motion in oscillatory modes. Once the controlling pair of roots becomes real, increasing damping slows its dominant root. The formula addresses the late exponential rate **at a fixed twist**. Changing damping during a launch can change the winding itself.

## Three ways to get a different answer

1. **Keep adding turns.** Use eight turns on length 216, sixteen on 432 and thirty-two on 864. The optimum stays about 5.9% below 4π/L in all three cases. Keeping the twist per unit length constant changes the restoring coefficient of the longest wave. The [nonzero-density formula](PLAN.md#long-rings-and-the-appearance-of-π) includes this change.
2. **Take a large time step.** With six sites, h = 1 and d = .81, the shortest spatial wave limits the rate. Tuning to the longest wave alone would suggest damping 1.829. The actual optimum is about .617.
3. **Look at a single instant.** On length 216 with zero winding, a small wave at damping near .03936 crosses zero at time 108 in the linear model. The critically damped reading still retains 17.9% of its original amplitude then. One step after the crossing, the smaller-damping signal has already changed sign. The same cancellation test passed with one turn. A favorable snapshot can come from oscillation even when the long-term decay is slower.

## Nonlinear check

For each of zero and one turn we added a spatial sine and cosine perturbation to a stationary twist, ran the nonlinear update, then repeated with the opposite perturbation. The [prescribed difference](PLAN.md#numerical-tests-and-attempted-failures) estimates the linear response. Both damping choices in the snapshot test, plus .054 and .06, were included. There were 128 paired measurements.

The largest whole-field error was below 2.46 × 10⁻⁷ at amplitude .001 and below 2.45 × 10⁻⁹ at .0001. All sampled windings agreed with their initial values and every sampled minimum site radius exceeded .9995. At the cancellation times the projected readings for amplitude .0001 had absolute values below 7 × 10⁻¹¹. This tests small perturbations near the limiting shapes. It does not time the early launch or show that the damping used there was selected for this reason.

## Reproduction

Run `python run.py 131` at the project root and `python -B experiments/131-rates/check.py --details` for the independent checks. The checker enumerates every spatial frequency numerically and integrates the perturbations in a frame rotating with the twist. The driver evolves the original complex field.

[modes.csv](modes.csv) records the endpoint formulas. `ratio_gamma`, `ratio_tau` and `ratio_tau_opt` divide the computed values by the corresponding long-ring estimates above. [controls.csv](controls.csv) records a one-snapshot cancellation test. [trajectories.csv](trajectories.csv) compares a signed difference of two perturbations to the predicted mode, dividing by twice the perturbation amplitude. Its `residual` measures the error of the whole field in units of the initial mode norm. These checks use floating-point arithmetic.
