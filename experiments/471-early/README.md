# 471 · Three early readings recover the count

**One picture at three equally spaced
points is enough** if we know roughly
how large the count is and can choose
the time accordingly. We recover the
whole starting count. Checking whether
it belongs to the Fibonacci list would
be a separate step.

This changes the clock. At the time
used in [467](../467-third/), even
whole pictures can look extremely
close. Here we look early enough
that every allowed count is still
on its first drop in brightness.

## Try 1,346,270 turns

Suppose the count lies between
1,346,269 and 2,692,538. Put a small
two-cycle ripple in the starting
angle. Each camera estimates the
number of turns from how fast the
angle changes near its position.
In this [test case](tests.csv) the
three estimates are

| Camera angle | Estimated turns |
| ---: | ---: |
| 0° | 1,346,270.52 |
| 120° | 1,346,269.74 |
| 240° | 1,346,269.74 |

Rounding the first estimate gives
one turn too many. The average is
exactly 1,346,270. These are model
readings that fit the actual wave
within the measurement allowance.

The average need not come out
exactly. A three-cycle ripple can
shift all three estimates the same
way. The [proof](PLAN.md#why-averaging-three-works)
bounds that effect, including other
allowed ripples, by less than .463
of a turn. Measurement and model
errors add less than .019. The
total stays below half a turn.

## What the reader needs

Keep the [same ring, unit launch,
push and smoothness bounds](../457-nodes/).
Know an upper bound N ≥ 2,000,000
and a lower bound N/2. At time
5π/(8N), read the squared lengths
after undoing the damping. Use
the [decreasing brightness curve](PLAN.md#what-to-measure)
to estimate the local count at
each site. Average before rounding.
This assumes exact processing.

With exact positions and time,
each normalized reading can be
off by .01/N. A separate sufficient
budget allows all three errors
below at once.

| Source | Maximum absolute error |
| --- | ---: |
| Raw squared length | .004/N |
| Position in distance along the ring | .005 |
| Clock time | .004/N² |

The clock gets demanding quickly.
Two consecutive counts with pure
launches can give **exactly the
same raw picture** if one clock
can be early by up to 5/N².
Even with a perfect clock, errors
of .4/N in normalized brightness
can hide the difference everywhere.

## Why stop at three?

At opposite ends of a diameter,
a two-cycle ripple affects both
readings equally. Adjust its size
on two rings with neighboring
counts. The brightness difference
changes sign between ripple heights
.24 and .26 radians. By continuity
there is an intermediate setting
where both readings agree exactly,
even for a Fibonacci count and
its successor. The [argument](PLAN.md#two-sites-at-opposite-ends)
uses the evolving wave itself.

Thus three is minimal **for equally
spaced cameras at this early time**
over the stated ranges. We leave
other placements of two cameras open.

## Verification

The three-camera rule recovered all
90 counts in the synthetic stress
tests. The first camera alone missed
36 times. Both programs also agreed
on six sets of [failure controls](controls.csv).
All forecasts passed. One calculation
inverts brightness by narrowing an
interval. The other uses an angle
and a quadratic equation.

    python run.py 471
    python -B experiments/471-early/check.py --details
