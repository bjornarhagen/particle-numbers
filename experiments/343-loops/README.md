# 343 · How much do several changes cost near a tick?

**Four extra turns can cost just over four times as
much as one, or almost sixteen times as much.** The
difference depends on how far apart the wave arrivals
are compared with the width of a pulse.

On the damped ring of [339](../339-neartick/), the
usual winding is −1. The clock always shows that
answer at late ticks 4π apart. Just before or after
a tick at an odd multiple of 4π, the arrow tips can
make any fixed number of extra clockwise loops. Four
such loops give a reading of −5.

| Extra loops | 1/16 width apart | 25/16 widths apart | 8 widths apart |
| ---: | ---: | ---: | ---: |
| 2 | 2.02 | 3.07 | 3.99 |
| 3 | 3.06 | 6.59 | 8.97 |
| 4 | 4.13 | 11.57 | 15.95 |
| 8 | 8.64 | 45.95 | 63.81 |

Each entry divides the least **extra launch energy**
by the least needed for one loop at that same spacing.
These are ratios of leading costs, rounded to two
decimals. The ratio rises with spacing even as the
energy for either target falls.

Near a late tick at an **even** multiple of 4π, only
−1, 0 and +1 can occur as defined windings. The
two-loop row applies here too, now to the change
from −1 to +1.

## What makes one loop cost more than another?

Keep the first d launch modes unchanged for any fixed
d≥2. Add Pₓ to the initial vertical velocity, limiting
the average of |P|³ to δ³. The [earlier energy
bound](../330-energy/) already rules out every change
from time 12 on with δ≤2⁻⁴² and at most 10²⁸ extra
energy units. The original launch costs about 31 in
these units. Here we allow the much larger energies
needed to see several changes.

At the upper crossing of the vertical axis the
original arrow has height b. To bring it down to
zero at time T, the two arrivals must supply launch
values differing by about 2A with A=exp(T/4)b. Take
ℓ=8πδ³/A³ as one pulse width. Put z equal to twice
the distance in time to the nearest tick divided by ℓ.

In units of A²/ℓ, [339](../339-neartick/) gives the
least energy for one change as F(z) to leading order.
For m changes it becomes

    m² F(mz).

One way to reach this is to split the allowance
equally. Each pulse gets 1/m of the original width.
Narrowing a pulse by m multiplies its energy by m.
There are m pulses, and now their arrival spacing is
mz of these narrower widths. The [lower bound](PLAN.md#lower-bound-for-many-candidates)
also covers attempts to share peaks.

* At very small z, F(z) is close to 2/z. The main
  cost is changing height fast enough across each
  short gap. The ratio approaches m.
* At very large z, F(z) approaches 32/25. Making
  each peak narrow enough is now the main cost.
  The ratio approaches m².

Fix m first. At odd multiples, take the tick late
enough for the desired relative accuracy. Then make
δ and the distance to the tick sufficiently small,
in either order or together. At even multiples the
two-loop limit holds at each sufficiently late fixed
tick. We have no numerical starting tick for these
approximations.

## When a copy lands in the way

To get several clockwise loops, the arrow tips must
cross the vertical axis going left several times.
Between crossings they must travel far enough right
to start again. A narrow pulse sends a copy the other
way around the ring. That copy can slow the return.
Using the same distance between all crossings can fail.

Take the [model example](spacings.csv) with four
crossings. Measure distance so the main encounter
needs one unit to recover. Each copy lands two units
from its center. The left copy adds 3/4 to the
required distance and the right one adds 1/4.

Put the centers at **0, 1, 4 and 5**. In the middle
gap two copies land at 2 and two at 3. At each position
one comes from each side, adding one more unit of
travel. Thus the middle gap needs three units and
the other two gaps need one each. None of the four
working arrangements in this example uses equal gaps.

The [proof for arbitrary weights](PLAN.md#finite-positive-λ)
finds spacings that keep reflected copies away from
the intended crossings. It handles copies meeting
each other between crossings. The model weights in
the table test the placement rule.

## Three missed predictions

At z=25/16 we expected the ratio to exceed three
quarters of m². It did at two loops and failed at
three, four and eight.

The explanation after scoring uses the [cost table](costs.csv).
Dividing the ratio by m² gives F(mz)/F(z). At this
spacing three quarters of F(z) is about 1.338.
F(2z) is 1.370 but F(3z) is only 1.305. Since F
decreases, **every m≥3** fails this test. The
one-loop estimate is still sensitive to the cost
of connecting the peaks. The narrower pulses are
already much closer to the limiting cost 1.28.

Run `python run.py 343` and
`python -B experiments/343-loops/check.py --details`.
The two calculations agreed on all 441 placement
cases and 28 costs. Every tested placement problem
allowed a clearance of at least half a unit between
a reflected copy and a crossing. The other predictions
passed. The tables verify the formulas and finite
examples. The continuous wave result relies on the
proof and its order of limits.
