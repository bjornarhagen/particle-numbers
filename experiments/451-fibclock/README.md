# 451 · A Fibonacci clock at one point

**Two readings at one point recognize all positive Fibonacci
numbers** in the ideal rotating wave. A second wave of two turns
can tell us when to take the first reading. Its speed naturally
supplies the golden ratio once we choose the radius, reference
count and comparison clocks.

We get a surprisingly sharp converse. For the brightness
comparison below, **only one positive time** works for the first
reading, even if we let it come after the other one. This holds
at radius one, with the second reading at half a cycle.

## Watch two meetings

Use [345's clockwise wave](../345-unitclock/) at radius one.
A standard clock arrow turns the other way. Start each pair
aligned at the point being watched.

* Compare a **known two-turn wave** to a clock arrow making four
  counterclockwise turns per scaled cycle. Count their first
  two meetings after launch.
* At that second meeting record X, the **unknown wave** relative
  to a clock arrow making two counterclockwise turns per cycle.
* At half a cycle from launch record V from that same pair.

Measure each relative direction's distance from right, going the
shorter way around. If X is less than twice as far from right
as V, report Fibonacci. In the [saved readings](tests.csv) for
233 turns, X is about .003246 turn from right and V about
.002146. Since .003246 is less than .004292, the answer is yes.

An equivalent yes or no for these waves comes from a lamp.
Represent X and V by unit arrows. Square V, doubling its angle.
Add a right arrow to X and subtract the doubled-angle arrow
from right. Sum the two resulting brightnesses. Say yes when

    |1+X|² + |1−V²|² > 4.

We need both readings and have to keep the first for the
comparison. The lamp also needs a complex square and two
separate brightness measurements. Initial directions may be
unknown if each comparison starts aligned. Copying an unknown
initial direction costs another reading. Offset errors matter.

## Where does the golden ratio enter?

The two-turn wave and its clock close on each other at
2(√5+1) turns per cycle. Two meetings take 1/(√5+1) cycles,
about **.309016994**. Twice this time is α=(√5−1)/2.

For a hidden count n put L=√(n²+1). Its relative speed is
2L. At half a cycle, removing n whole turns leaves
v=L−n, just under 1/(2n). At the earlier meeting the
relative arrow has gone through αL=αn+αv turns.
[348](../348-golden/) looked at αn by placing a mark on the
ring. The extra αv in this time measurement fits inside the
gap separating the Fibonacci counts from everyone else.

Why does the first time have to be so special? The second
distance shrinks to zero. To keep saying yes on the Fibonacci
list, the first arrow must return ever closer to right at each
term. Its nearest whole turns are integers. As the errors shrink
these integers must eventually follow the very same addition
rule as the counts. This forces twice the first time to be an
integer plus an integer multiple of α. The [proof](PLAN.md#why-every-other-setting-fails)
uses outsiders to rule out all but α and 1−α, even when we
allow a different fixed positive multiplier in the angle rule.

Both times work for the angle comparison. Only α works for
the lamp. At count one, doubling V goes beyond half a turn.
The lamp sees the shorter distance back to right. This still
accepts one at α, but rejects it at 1−α.

## A tiny change swaps two answers

Round the first time to **.309**. Fibonacci count 233 becomes
the first miss and 322 the first extra yes. The [control
rows](controls.csv) show why a plausible-looking total is
poor evidence for a rule.

| Change to the angle test | Yes through 46,368 | Missed | Extra |
|---|---:|---:|---:|
| Original time | 23 | 0 | 0 |
| Round to .309 | 105 | 12 | 94 |
| Wait another half cycle before X | 23 | 10 | 10 |
| Double the first time | 23 | 10 | 10 |
| Keep the time, omit the comparison clock at X | 22 | 21 | 20 |
| Offset both readings by a quarter turn | 46,368 | 0 | 46,345 |

For 233, the rounded first distance is .006−.618v, about
.004674, now too large. For 322 it is .004−.618v, about
.003040, just below twice v at about .003106. The timing
error gets multiplied by the wave's speed. As the range grows,
the safe direction error falls like the reciprocal of the
largest count, and the safe timing error like its **square**.

For the original clock, either reading can be off by less
than .000002835 turn through 46,368. Alternatively each time
can be off by less than .00000000004947 scaled cycle with
perfect angle readings. These independent budgets assume exact
rates and give the whole allowance to one error type. The
[tightest count](tests.csv) is 28,657 for both.

## Checks

The two programs agreed on all 30 ranges and 14 control rows.
All [predictions](PLAN.md#checks-before-scoring) passed. These
include the complementary clock's single lamp failure. The
range rows store x, v, angular margin A and time margin T in
units of 10⁻¹⁵ rounded down. The columns nA and nT give the
counts setting the margins. Use the project root to run

    python run.py 451
    python -B experiments/451-fibclock/check.py --details
