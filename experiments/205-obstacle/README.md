# 205 · A speed ramp and a weak link can preserve winding

**On an ideal one-dimensional atomic ring, a moving obstacle can leave winding zero even when the lowest-energy state in the rotating frame has winding one.** This follows for arbitrary ramp durations in a range of obstacle heights, widths and speeds. It is a sufficient test in the conservative Gross–Pitaevskii equation. No experimental lifetime follows.

Take radius four healing lengths, so circumference L=8π. Use an obstacle of full support width one healing length and peak height .1 times the interaction energy μ, with the profile below. Start with a uniform field at rest. Any of these protocols protects winding zero.

1. Start with the full obstacle, accelerate it monotonically from zero to Ω₀=ℏ/(MR²), then remove it monotonically.
2. Bring the obstacle up and down once while it moves at Ω₀.
3. Raise it while accelerating to Ω₀, then lower it at that speed.

Holding stages may last arbitrarily long. During any hold at Ω₀ the rotating-frame ground state has winding one, including with the obstacle present. The [proof](PLAN.md#a-work-estimate-that-follows-both-controls) uses the static ground state shifted by one full turn. Actual evolution keeps its original integer.

## How to test the protocol

Write Φ=Ω/Ω₀ for speed in circulation units. This measures angular velocity, independent of how many laps have elapsed. Let V be the full potential divided by μ and a its instantaneous fraction. Divide all lengths by ℓ=ℏ/√(2Mμ). Define

* D as the absolute starting Φ plus all subsequent variation of Φ.
* P as the starting a plus the total of all later increases of a.
* B as the square root of the integral of (V−mean V)² around the ring.

For a uniform launch from rest, the following suffices through every time at which the budgets fit,

    √(2π²/L) D + B P ≤ √.939.

The bound controls the square root of the energy needed for the [radial argument in 170](../170-settle/). A change of winding requires a zero, and that would cost too much energy. Subtracting the mean potential works because the Gross–Pitaevskii equation conserves total particle number. A spatially constant potential can only change the common phase.

For a launch with an initial disturbance add the square root of its bare initial energy to the left. In protocol 3 above the estimate still works at .0005 initial energy and fails at .001. It also fails for two full pulses in protocol 2, or an overshoot to 1.1 and return to 1 in protocol 3. A failed bound does not imply a slip.

## Where area helps

For a barrier already fully on at zero speed that can only decrease, a second bound replaces B P with √(∫V/2). It applies to the uniform launch or to an initial ground state of the same barrier. Take V=V₀ max(1−4y²/w²,0)³ at signed distance y from the obstacle center. These values are rounded up and must be compared with √.939≈.9690.

| L | Width w | Height V₀ | D | Centered bound | Area bound |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8π | 1 | .10 | 1 | **.94391** | 1.03742 |
| 8π | 1 | .15 | 1 | .97275 | 1.07140 |
| 8π | .01 | 2 | 1 | 1.00301 | **.95384** |
| 216 | 10 | .30 | 1 | **.84837** | 1.13038 |
| 216 | 10 | .03 | 3 | **.96151** | 1.16877 |

Across all 224 [comparisons](barriers.csv), both passed in 53, only the centered test in 17 and only the area test in one. That last case is a very narrow, tall obstacle. Its area is small despite a large peak. The remaining 153 were unresolved by these tests.

## A physical distinction from the driven wave

In [202](../202-flux/) the vector potential was an extra modeling assumption. In this equation the change to moving coordinates [gives the term directly](PLAN.md#assumptions-and-units), even during acceleration. The two models still have different dynamics. With no obstacle the Gross–Pitaevskii linear frequencies stay real at every speed. At L=8π, m=0 and Φ=12/5 the wave in 202 has an exponentially growing mode while the uniform Gross–Pitaevskii state has no negative energy direction.

At Φ=17/6 the Gross–Pitaevskii flow relative to the frame exceeds the long-wave sound speed, but the ring is too short to support a negative energy direction. At Φ=3 its first positive harmonic index has one and its second is neutral. These [uniform comparisons](speeds.csv) cannot determine what happens near a localized density depression.

The winding measures total phase change. The particle current also depends on the local density. A superposition of modes 0 and 1 in amplitude ratio 2 to 1 has winding zero and mean lab angular momentum ℏ/5 per particle at that instant.

[Wright et al.](https://arxiv.org/abs/1208.3608) observed slips with a rotating weak link. Applying the present inequalities to a gas requires validating the [one-dimensional approximation and normalization](PLAN.md#assumptions-and-units), especially the absence of transverse excitations. The very narrow example above is a mathematical test. The assumed model includes neither transverse vortices nor thermal or quantum fluctuations.

Run `python run.py 205` and `python -B experiments/205-obstacle/check.py --details` at the project root. Columns ending in `12` are lower endpoints in units of 10⁻¹². Add one for the upper endpoint. The [controls](controls.csv) test the forecasts, separate current conventions and the algebra of the work estimate. All passed. These are checks of inequalities, with no time stepping.
