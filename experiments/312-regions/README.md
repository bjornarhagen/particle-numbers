# 312 · A clock for the possible windings

**Four boundaries separate the ranges of possible answers
for fixed time offsets in sufficiently late cycles.**
Two exact ticks always show −1.
At both midpoints every integer can occur. Around the first
tick only three integers are possible. Around the second
tick only negative integers are possible.

| Time after the start of a sufficiently late cycle | Possible windings |
| --- | --- |
| 0 | −1 |
| π | −1, 0, +1 |
| 2π | Any integer |
| 4π | −1 |
| 5π | −1, −2, −3, … |
| 6π | Any integer |
| 8π | −1 |

These are sets across **different launches**. Every launch
eventually keeps −1 continuously. For any other time than
a tick, some launches can also put an arrow tip at zero,
leaving winding undefined.

## Read the whole cycle

Use the damped 8π ring of [293](../293-forecast/), starting
with all arrows pointing right. Leave any fixed finite
number of low frequencies of the launch speed unchanged.
Allow very narrow, tall pulses in the remaining frequencies.
Measure the error by the cube root of the average cubed
absolute value of their primitive P, as in the [plan](PLAN.md).

Choose a time offset t in [0,8π). Choose a sufficiently large
integer k and read at time 8πk+t. Then use any sufficiently
small positive error ceiling for that time. The starting k
can depend on t. We have no numerical cutoff or common error
ceiling for this classification. [Study 320](../320-moving/)
shows how changing the offset from cycle to cycle can
give a different range of answers.

For a convenient way to locate the boundaries take two
numbers a and b determined by the original wave. The proof
places them strictly inside

    171/128 < a < 178/128,       316/128 < b < 325/128.

Start at t=0 and read clockwise through the list below.
The two ticks at 0 and 4π override the surrounding rule.

| Time of change | Range just after it |
| --- | --- |
| 4b − 2π | Every integer |
| 4a + 2π | Negative integers |
| 4b + 2π | Every integer |
| 4a + 6π | Only −1, 0, +1, continuing past 8π |

For fixed offsets the brackets locate a single change in
each narrow band.
This test leaves the answer at the **exact** boundary
open. At a point inside a bracket, the side can also be
unknown until the position is more tightly bounded.

## Why four?

[Study 299](../299-transient/) associates a signed integral J
with each path of arrival. A change of sign switches which
way a strong pulse pushes a passing arrow tip. The two
incoming paths use angles half a lap apart. The rules for
converting the two signs into possible counts come from
[306](../306-pair/). The exact midpoints need the extra
argument of [309](../309-clock/).

Here J has exactly two roots, a and b. It falls through zero
at a, rises through zero at b and stays positive throughout
the other half of the circle. The second path therefore adds
two more changes. An extra shallow dip could have added
others. The smallest signed value in the last arc was about
0.058741. Allowing 0.060 for error leaves that dip unresolved.

The [new check](arcs.csv) brings the total allowance for a
value down to 0.053054. It integrates the saved wave pieces
from [156](../156-persist/) and [168](../168-scale/) more
accurately and bounds the remaining tail. To exclude extra
roots inside a bracket it bounds the **slope** there too.
Using the wave equation lets us do this with field errors
and a check on how closely the earlier polynomials obeyed
the equation.

| Arc in units of 1/256 radian | Test | Clearance after all errors |
| --- | --- | ---: |
| 0–342 | Positive | 0.012471 |
| 342–356 | Decreasing | 1.043222 |
| 356–632 | Negative | 0.011178 |
| 632–650 | Increasing | 0.470923 |
| 650–1610 | Positive | 0.005686 |

The last endpoint goes just past one full turn. The slope
rows use change per radian. The bounds cover every angle
between samples by interpolation.

## Why did the earlier count stop at 137?

Of the 402 pairs examined in 306, the old error bounds
certified opposite signs in 137. Now the brackets force
indices 178 through 316 to have opposite signs. Only indices
172 through 324 can qualify. So the true count is between
**139 and 153**. The earlier number depended on the grid
and its error allowance.

Run `python run.py 312` and
`python -B experiments/312-regions/check.py --details`.
The two programs integrate the same polynomial pieces by
different formulas and agree on all five arcs. Both rely
on the earlier trajectory bounds. No new simulation of the
narrow pulses is involved.
