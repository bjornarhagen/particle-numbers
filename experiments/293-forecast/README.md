# 293 · The ticks when the forecast always works

**A ring can carry arbitrarily large initial energy and still
let us predict a permanent turn.** The prediction applies to
a specific set of launches. It uses the two longest nonconstant
waves, the mean and one tight bound on the rest.

At every positive multiple of **4π** the predicted winding
is already there. Between ticks you can get a surprise. For
either one-turn answer, pick any time from 12 onward that misses
the ticks, even by a tiny amount. A launch in the family can hit
zero at exactly that time, so its winding then is undefined.
This can happen while leaving any fixed number of the lowest
frequencies unchanged.

Each launch eventually keeps its turn continuously. The launch
that gives a surprise can depend on the time you choose. The
ticks guarantee a value of the true winding at exact times.
A receiver sampling just those times could miss late zeros.

## Try the rule

Use the [damped wave of 156](../156-persist/). The ring has
length 8π. Start at u=1 with vertical velocity i v. Slide the
origin until the longest wave is a positive multiple of sin θ,
where θ=x/4. Keep the mean and the first two frequencies.
Compare this part of v with the four rows.

| Long waves | Turn |
| --- | ---: |
| 2 sin θ + sin(2θ) | −1 |
| 2 sin θ − sin(2θ) | +1 |
| 2 sin θ + cos(2θ) | 0 |
| 2 sin θ − cos(2θ) | 0 |

We need two checks on the starting velocity.

1. The retained part, including any constant, must be within
   **2⁻³²** in root mean square of a listed row.
2. Integrate the omitted part in x to get P. Choose the
   integration constant freely. The cube root of the average
   of |P|³ must be at most **2⁻⁴²** for the planned test.
   The two frequencies by themselves cannot tell us this.

The rule returns no answer outside those checks. It relies on
the base solutions in [156](../156-persist/) and
[167](../167-power/). It needs no trajectory of the new launch.

For example add **2³⁶ sin(2⁸⁰ θ)** to every row. Its integral
is −2⁻⁴² cos(2⁸⁰ θ), which passes. Every frequency has the
same power across the four launches. The two low frequencies
still pick three different answers by their relative phase.
We checked the same rule at frequencies 2⁴⁰ and 2¹²⁰ with
the velocity amplitude scaled in proportion. There is no upper
frequency limit in this argument. Such extremely short waves
illustrate a mathematical possibility. The tolerance on their
integral is tiny.

## Why the clock works

Short waves run in both directions. One part of the extra
displacement at x is exactly

    i exp(−t/4) [P(x+t)−P(x−t)]/2.

At t=4π the two signals have traveled half the ring in
opposite directions. They have come from the **same point**,
so their difference vanishes. The same holds at every multiple.

We still have to account for the way the wave pushes on itself.
The force contains a cube. A high narrow peak can have a large
effect there. The [proof](PLAN.md) removes a second wave driven
by the squares and cubes of that first displacement. Its size
is controlled by averaging over space. This leaves a wave A
whose energy stays below .937 from the checkpoint onward. A
stays farther than .001 from zero. The second correction
stays below .0005. At the ticks the first displacement vanishes.
For each launch it eventually stays small between ticks too.

Away from the ticks the two signals have different starting
points. A narrow spike in P can reach one of them and miss the
other. We can move the spike and change its signed height. The
[argument for a zero](PLAN.md#try-to-break-the-answer-between-ticks)
uses both adjustments to make the real and imaginary components
vanish together. This proves existence. It leaves open which
turns are possible immediately before and after that instant.

## How far the bounds went

Each [row](bounds.csv) tries a bound 2⁻ʲ on the integral in
the second check. The energy column is for **A** and includes
an allowance for all future work. It is rounded up in millionths.
The full wave can still have high energy.

| Reference | Time | Energy bound at j=42 | First passing j | Energy bound there |
| --- | ---: | ---: | ---: | ---: |
| 156 for either single turn | 12 | .934843 | 37 | .936458 |
| 167 for zero | 10 | .713252 | 33 | .718476 |

All 74 cases matched the independent check. For 156 we
used the tighter error estimate at time 12 described after
the original time-13 test. At j=35 and 36 we reached time 12
but missed the energy target. At j=24 both references failed
the error estimate, on steps 40 and 44 respectively. A failed
bound leaves the turn open. Divide Y128 by 2¹²⁸ for the last
error bound. The four centers at three origins passed the
launch controls, including abstentions outside the tolerance.

The plan was fixed before scoring. We ran the driver in memory
after fixing the plan and before generating the saved table and
checking it independently in the offline Linux run.

Run `python run.py 293` to regenerate. Use
`python -B experiments/293-forecast/check.py --details`
to repeat the arithmetic. Both use stored step estimates.
For the full underlying bounds also run the checks of
[156](../156-persist/) and [167](../167-power/) with
`--replay`. The scripts check the constants and calculations.
The time and winding arguments are in the proof.
