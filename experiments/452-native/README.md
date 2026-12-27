# 452 · One brightness picks out Fibonacci turns

**Give every arrow the same inward
push, wait just under three time
units and look anywhere on the
ring.** In this model one brightness
comparison identifies every positive
Fibonacci count. It can fail if we
round the time to three.

## The experiment

Use the damped nonlinear wave of
[156](../156-persist/) on a ring
of radius 2½. Start with unit arrows
turning evenly, n times around the
ring. Their common starting angle
is arbitrary. Give each arrow an
initial velocity of 1¼ units per
unit time straight back along
itself. Let go.

At time

    T = 5π(3−√5)/4 ≈ 2.99995404

look at the squared length of one
arrow. If it exceeds exp(−T/2),
the starting count belongs to
1, 2, 3, 5, 8, 13, 21, …
Otherwise it does not.

Here are [brightnesses minus the
threshold](tests.csv) beside two
[attempts to break the rule](controls.csv).
We kept the threshold fixed.
Values are rounded for display.

| Starting count | With push at T | From rest at T | With push at 3 |
| ---: | ---: | ---: | ---: |
| 8 | +.0213 | −.0039 | +.0213 |
| 9 | −.2139 | −.1618 | −.2139 |
| 377 | +.00000922 | −.00000180 | −.00001793 |
| 466 | −.00002479 | −.00007711 | +.00000004 |
| 610 | +.00000343 | −.00001131 | −.00001801 |

The first column passed on **all
107 counts**, including every count
through 100. The [proof for n≥100](PLAN.md#why-fibonacci)
covers all larger counts. From
rest only one lit up in these tests,
and from 400 onward the light
always stays below threshold.
At time 3 the wrong calls were
377, 466, 610 and 987.

## Where did the sequence enter?

One trip around the ring at unit
speed takes 5π. We wait a fraction
(3−√5)/4 of that time, half a
golden-angle turn. This puts the
golden angle into the clock.
The speed-8 comparison in
[451](../451-fibclock/) also
triggers at this fraction of a
cycle. To use it here would require
a separate clock synchronized to
one cycle every 5π time units.

The pure launch makes every arrow
shrink and stretch together. The
number of turns controls how
quickly. For large n each length
nearly returns to a maximum each
half swing. At the chosen time
the number of half swings is close
to n times (3−√5)/2. The Fibonacci
counts come especially close to a
whole number of half swings.

Two details turn that near-return
into a brightness test.

1. The changing length and damping
   shift the timing slightly. Near
   a return this shift is comparable
   to the distinction we need. The
   [inward push](PLAN.md#why-this-push-and-radius)
   cancels most of it.
2. After allowing for damping,
   a returning arrow can get a
   little longer than it was at
   launch. The [energy calculation](PLAN.md#a-single-oscillator)
   shows when this happens. Close
   enough to the top of a swing,
   the arrow has slowed enough
   to put the reading above threshold.

This concerns the **initial** count.
The whole ring can pass through
zero along the way. We have used
neither a separate pattern of
Fibonacci marks nor a second
measurement of the unknown ring.
Preparing a pure wave still costs
increasing spatial precision and
energy proportional to n².

## How did 466 get through?

It is twice 233. At the scheduled
time the leading oscillation at
233 is slightly short of a whole
number of half swings. At 466
the angle is short by twice as
much, about .012 radians. Waiting
until 3 adds about .0086 radians.
That brings it closer to the top
of a swing, just enough to overcome
the extra damping. The excess lies
between 41 and 42 units of 2⁻³⁰,
less than four hundred-millionths.

For every n≥100 the predicted label
survives absolute errors as large
as 1/(8n²) in both time and brightness
together. The [counterexamples](PLAN.md#the-cost-of-a-single-frame)
use the same doubling idea. Even
a perfect camera can give identical
pictures for a Fibonacci term and
its double under larger timing
errors of this same order.

## Verification

The [driver](native.py) follows
the length with a sign through
each zero. The [checker](check.py)
evolves length, speed and squared
length together. Both bound the
error throughout each polynomial
step. Both verified all 321
integrations, including the signs
and the reported rounding cells,
against the continuous equation.
All forecasts passed.

From the project root run

    python run.py 452
    python -B experiments/452-native/check.py --details
