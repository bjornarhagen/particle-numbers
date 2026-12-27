# 419 · How many turns survive just past the switch?

**Exactly one.** At a switch away
from two surviving turns, [414](../414-delays/)
found two possible outcomes on the
side where the dip deepens. We can
now rule out losing both turns. The
arrow at the dip passes through zero
and reverses. The other turn survives
forever.

This also rules out infinitely many
changes on any one of the [four launch
curves of 410](../410-boundaries/README.md#how-to-vary-the-launch).
We have yet to count the changes or
locate the switches.

## Follow the dip

At the switch the limiting shape
has a single dip on a ring of length
16π. Take damping 1/2. Normalize the
winding to +2 and put the minimum at
zero with the arrow pointing along
the positive real axis. All inward
departures have the same limiting
motion up to these conventions and
a time shift.

[417](../417-inbound/) followed this
motion from the distant past until
the leading decrease in length at
the dip reached 1/16. Call that cut
time zero. We continued the same
motion from the [verified data](../417-inbound/handoff.csv).
It has **exactly one zero** over all
space and time, at x=0 and time t₀
with

    3.146113998252 < t₀ < 3.146113998262.

We checked the equation through time
20, carrying the errors from the cut.

* The [cover of half the ring](boxes.csv)
  used 1,862 rectangles. Reflection
  supplied the rest. Only 39 rectangles
  could still contain a zero.
* Throughout [one box enclosing those
  possibilities](errors.csv), the real
  part decreases in time at a rate
  above .1366. The imaginary part
  increases in position at a rate above
  .6919. The determinant is below
  −.09452 even after averaging the
  derivative along any segment in the
  box. Two different points in it
  cannot both have value zero. The
  enclosed time interval has width
  below 8.90 · 10⁻¹² before rounding
  for display.
* At [time 20](endpoint.csv), multiplying
  by −exp(−ix/8) leaves the real part
  above .6757 everywhere. This implies
  winding +1. The same count follows
  from the [orientation of the crossing](PLAN.md#count-zeros-and-read-the-winding-jump-independently).
  Energy is below .51014 and keeps
  decreasing. Any later zero would
  cost more than .939.

## How many times can the outcome change?

On each launch curve vary the mixture
of shared and alternating pushes of
two original dips. A change means a
discontinuity of the **final profile**.
Each is isolated. In particular every
setting sufficiently close on one
side of a change leads to the same
uniform outcome for that side. The
absolute winding between the two
sides can change by at most one.

| Final profile at the change | Possible numbers of turns on the nearby intervals |
| --- | --- |
| One dip, one turn | 0 or 1 |
| One dip, two turns | 1 or 2 |
| Standing wave with two zeros | 0 on both sides or 1 on both sides |

At a dip, whether the two sides differ
depends on the first nonzero order d
in [414's analytic test](../414-delays/PLAN.md#step-3-read-the-first-failure-of-the-local-test).
They differ exactly for odd d. Overall
there are only finitely many changes
since their set is also closed on a
compact interval. On each curve that
starts with the shared push inward,
an odd number of settings switch
between zero and one turn. Starting
outward gives an odd number switching
between one and two.

This [argument](PLAN.md#consequences-for-the-number-of-changes)
applies to the limiting family and
also to each fixed sufficiently large
preparation time T. It leaves open
whether the number stays bounded as
T tends to infinity.

## When to look for a late zero

Take a two-turn dip setting a₀. On
a side where the dip deepens put
h=a−a₀, with a the launch setting.
For sufficiently small |h| there is
a fixed late checkpoint after which
the wave has exactly one zero. It
occurs at the dip location, with time

    t_z(h) = (d/Λ) log(1/|h|) + constant + o(1),

where Λ is [about .4326117973](../417-inbound/).
Thus halving |h| adds an extra wait
tending to d times about 1.60224.
[414](../414-delays/) obtained this
delay for an energy reading. It now
applies to the zero itself. We leave
any earlier zeros of these launches
open.

One can also [fix the observation
time](PLAN.md#finding-the-setting-for-a-given-late-time).
At every sufficiently late time t
exactly one setting close to a₀ on
this side puts the arrow through zero
at that moment. The distance of this
setting from a₀ is asymptotic to a
positive constant times exp(−Λt/d).
It moves strictly toward a₀ at late
times.

These results use the reflected
launch families. They give no absolute
setting or time at which this behavior
starts. The time t₀ above belongs to
the limiting motion with the clock
fixed by 417.

## Reproduce

1. Run `python -B experiments/417-inbound/check.py --details`
   to check the starting data.
2. Run `python run.py 419` to generate
   [all four tables](PLAN.md#forecasts-on-the-new-wave).
3. Run `python -B experiments/419-oneturn/check.py --details`
   for the complete audit, including
   the [160 steps](steps.csv), their
   joins, the full polynomial residual
   and every rectangle center.

The [driver](oneturn.py) and [checker](check.py)
reuse [405's arithmetic](../405-slip/)
on the new wave. Both passed every
forecast. Without `--details` the
checker assumes the [saved estimates](PLAN.md#what-the-checker-needs-to-replay).
Allow several minutes for the full
calculation on one CPU.
