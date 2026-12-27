# 161 · Arbitrarily long delays in the continuum

**A family of waves that all return to the constant field has no common upper bound on the time they take to do so.** Some stay above energy .85 for as long as we choose. The proof uses a single fixed ring, damping and initial profile. Only a velocity multiplier changes.

This result uses the [continuum launch](PLAN.md) with one spatial packet on a ring of length 216. The velocity is 160s(T−1.01), where T makes one turn within the packet and is 1 elsewhere. The multiplier s ranges from 0 to 1. The field starts at 1 everywhere. A reflection combined with complex conjugation fixes the data. It keeps the field real at x=48 and x=156 for all times.

## Where the delay comes from

A zero of the field costs more than .939 in total energy. The [radial estimate](PLAN.md#the-barrier-on-length-216) includes the potential cost over the whole ring, even if the maximum radius is well below one. Energy only decreases. Once it drops below .939, neither the winding around zero nor the signs at the two reflection points can change.

By time .075, small launches (s≤.01) have zero winding, with positive sign at x=48. Large launches (s≥.995) have winding +1, with negative sign there. Both sets already lie below .939. Thus at each time from .075 on, some intermediate launch has a zero at x=48. This argument allows the launch to vary with time.

There is also **one fixed multiplier** s⋆ in (.01,.995) whose energy remains at least .939 for all time. Take the first s outside the open set of parameters that ever reach energy below .939 with zero winding and positive sign at 48. If that first excluded launch ever reached low energy, finite-time continuity would give the same winding and sign to nearby launches at that time. The launches just to its left already have a prescribed eventual winding and sign, so s⋆ would have to belong to the set.

Every launch to its left returns to the state (+1,0), where the second component is velocity. The [compactness argument](PLAN.md#compactness-and-the-limiting-states) gives stationary limits along subsequences. With zero winding and no zero, the stationary field has constant phase and radius one. Its sign at x=48 fixes the phase. This gives convergence in H¹×L², including the spatial derivative in L².

## A lower bound on time

For each integer n≥1 define sₙ=s⋆−10⁻⁶·10⁻ⁿ. The [estimate for two launches](PLAN.md#why-one-more-decimal-place-forces-more-delay) bounds their energy difference at time 368n by

    .0768 × (exp(368/160)/10)ⁿ < .0768.

Therefore the energy of sₙ still exceeds .8622 at 368n, and at all earlier times. It eventually drops below .85. Each extra decimal digit of proximity gives 368 more units in this lower bound. The coefficient comes from exponential growth of an upper bound on differences. It need not describe the true rate. The argument defines s⋆ by its boundary property and does not give a numerical value.

The control with 369 instead of 368 is instructive. The multiplier exp(369/160)/10 exceeds one, so at some n the comparison must run out of room. The table shows a few tests. Each displayed gap is .089 minus the bound on the energy difference, rounded to six decimal places.

| n | Time 368n | Gap at 368n | Gap at 369n |
| ---: | ---: | ---: | ---: |
| 1 | 368 | .012398 | .011918 |
| 16 | 5,888 | .015312 | .007562 |
| 32 | 11,776 | .018396 | .002644 |
| 64 | 23,552 | .023911 | −.008102 |

The last negative gap withdraws that longer-time estimate. The true energy at time 23,616 remains open.

## A trajectory extending into the past

Move the time origin of each sₙ launch to the first instant its energy reaches .85. These instants tend to infinity. By [strong compactness](PLAN.md#an-entire-trajectory-from-the-delayed-launches), a subsequence converges on every bounded time interval to an entire solution, defined for all positive and negative times. No nonzero derivative of the energy at a crossing is required.

In its future this solution converges to (+1,0). Every accumulation profile in the remote past is stationary with energy at least .939. A lower past limit would protect the winding and sign at every time, leaving (+1,0) as the only possible past limit. Its zero energy contradicts the observed level .85. The past and future energies differ, so the limiting solution is nonstationary.

One **supplementary check** strengthens the upper bound in the plan. Outside the packet at time .075, the free reference lies in [.99,1], and the pointwise error is below .066. Thus .924≤|u|≤1.066 there. The potential density is below .006 on these 120 units of length and at most 1/4 inside the packet of length 96. Kinetic and gradient energy together are below .8. This gives E<26 from .075 onward, including along the entire limiting solution. It excludes the identically zero equilibrium, whose energy is 54. The lower bound .939 alone cannot do that.

The argument leaves open how many critical multipliers there are, whether s⋆ itself ever produces a zero and which high-energy stationary profiles occur. It does not identify the past accumulation profiles of the entire solution with those reached by the launch at s⋆.

## Checks

Run `python run.py 161` at the project root and `python -B experiments/161-delay/check.py --details` for the independent arithmetic check. The 43 [inequalities](bounds.csv) use exact rational numbers. The [delay comparisons](clocks.csv) express exponential factors, losses and gaps in units of 10⁻¹². The gap subtracts the estimated energy difference from .939−.85. The checker recomputes each bound, including a separate enclosure of the exponentials.

The calculations audit numerical constants. The existence, compactness and limiting arguments are analytic and are given in the [plan](PLAN.md). No trajectories were sampled for this study.
