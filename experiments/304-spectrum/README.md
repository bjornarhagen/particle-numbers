# 304 · Watch the whole ring to keep the square test reliable

**A small change in the speed of turning can fool the one-point test in [297](../297-square/). Collecting the power around the ring tolerates a fixed amount of angular error even as we add more reference waves.** The order of the measurements matters.

An arrow completes an unknown n turns in one cycle. Prepare M reference waves that turn 1, 4, 9, …, M² times, each with its own spatial pattern on a ring. Promise 1≤n≤M². At each measuring site interfere the arrow with the reference over one cycle, recording both components of their complex overlap. A uniform turn count matching a reference leaves that wave's pattern. Otherwise the overlaps average to zero.

Now let the arrow turn unevenly, keeping the same total count. Small pieces of several reference patterns can survive. At a single site they may all add or cancel. Around the ring they have different spatial frequencies. Averaging the **squared overlap** around the ring removes those cross terms. Squaring before the time overlap would erase the input direction.

## What went wrong at one point

Here M=64. Use 32,768 midpoints in time. X is the magnitude at one site times √M. Y is the average power at 64 sites times M. Say square above 2/π ≈ 0.637 for X, above 0.5 for Y. The [deliberate distortions](PLAN.md#try-to-reverse-the-decisions) use the reference frequencies and the actual input. We allow motion in either direction during the cycle.

| Turns | Largest angular error | X | Y | Which call is right? |
| ---: | ---: | ---: | ---: | --- |
| 1 | 0 | 1 | 1 | Both |
| 1 | 0.177 rad | 0.580 | 0.997 | Only the ring |
| 1 | 0.354 rad | 0.159 | 0.988 | Only the ring |
| 2 | 0 | 0 | 0 | Both |
| 2 | 0.354 rad | 0.836 | 0.011 | Only the ring |

## How much distortion can each tolerate?

Measure error in radians from a uniform turn after removing a constant phase. Call the root mean square error r. The following [bounds](PLAN.md) use a continuous cycle, with an exact quadratic reference and calibrated amplitudes.

* For one site the largest guaranteed RMS budget is asymptotic to √2(1−2/π)/√M, about 0.514/√M. Even smooth distortions with vanishing peak size can defeat this rule. They can vary very rapidly. If the RMS deviation of the turning rate is at most 1/6 turn per cycle, one site works at every M.
* For ring power r≤π/4 suffices at every M. Below that limit the scaled power has clearance at least cos²r−1/2. At the limit a continuous phase still gives the right answer, with no positive uniform clearance. An angle just above π/4 can defeat this rule. In the [six controls](thresholds.csv), the fastest switch at amplitude π/4+.01 gave Y=0.491 on one turn.

## Cost and checks

M equally spaced sites suffice because the squared overlap only contains spatial frequency differences up to M−1. Each site still needs a phase reference and a cycle of observation, for example four power readings using different reference phases. A single detector could scan sites across repeatable launches. The sample counts here grow with M². An arbitrary smooth distortion can have still faster oscillations. The raw separation for a perfect input is 1/√M at one site and 1/M in average power. The guarantee independent of M concerns **angle error**. It still requires increasing precision in raw power or extra gain.

For a supplied integer, comparing its integer square root squared with that integer takes no prepared reference. For a supplied pure arrow the one-site test from 297 already works. This experiment changes what we can promise when the input turns unevenly.

Run `python run.py 304` or `python -B experiments/304-spectrum/check.py --details`. The [driver](spectrum.py) reconstructs the ring. The [checker](check.py) sums mode powers directly and integrates the coherent signal at one site. All [100 contrasts](contrasts.csv) and six controls passed the [planned comparisons](PLAN.md#tests-before-scoring), including the predicted wrong calls. No decision was unresolved. The tables are sampled measurements. The limits and guarantees above come from the analytic argument.
