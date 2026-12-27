# 414 · How long does the wave wait near a change?

**At the first switch away from two
surviving turns, the wave still makes
two positive turns and settles to a
single dip.** The shortest arrow ends
up at either 0 or 8π. This rules out
all four standing waves among the
[six possibilities in 410](../410-boundaries/).

Move the launch half as far from that
switch, on the same side each time.
The extra wait approaches an **odd
multiple of about 1.60224 time units**.
We have yet to locate the switch or
determine which odd multiple occurs.

## Which launch changes the outcome?

On the ring of length 16π with damping
1/2, start at the repeated dip of
[392](../392-crossover/). Mix a shared
push of both dips with an alternating
push that fills one and deepens the
other. Use the [four arcs](../410-boundaries/README.md#how-to-vary-the-launch)
of settings a from 0 to 1, one for
each choice of signs. For any sufficiently
large fixed T the magnitudes are

    shared         (1−a) exp(−λT),
    alternating       a  exp(−ΛT).

Our results also apply to the limiting
family from [410](../410-boundaries/PLAN.md#two-versions-of-the-prediction).
The two versions can have different
switch locations.

Each arc with the shared push outward
starts with two positive turns and
ends with one. Only **finitely many**
settings on the arc give a final dip
with two turns. There is an odd number
of switches between keeping two turns
and ending with fewer, counting turns
in either direction. We have no
monotonicity result.

At a two-turn dip setting a₀, [the local
test](PLAN.md#step-3-read-the-first-failure-of-the-local-test)
for staying near that dip has a first
nonzero power d in the change a−a₀.
Any sufficiently late fixed checkpoint
gives the same d.

* At odd d the nearby motions leave
  on opposite sides of the dip. One
  side fills the dip and settles to the
  matching uniform twist. The other
  deepens it and ends with zero or one
  turn. This is a switch.
* At even d the motions on both sides
  make the same decision about keeping
  two turns.

An odd-order switch of the limiting
family has a switch of the finite
launches within O(exp(−(2λ−Λ)T/d))
as T grows. For d=1 there is just
one in a sufficiently small fixed
neighborhood. This [comparison](PLAN.md#step-9-how-close-are-the-finite-launch-switches)
provides neither an absolute location
nor a numerical lower bound on how
large T must be.

## Why a standing wave cannot be the boundary

Each standing wave has two zeros and
two ways to start growing in the
reflection symmetry of these launches.
One pair of growth rates differs by
only about one ten-millionth. We need
to know whether two different powers
of a small adjustment could grow to
visible size at exactly the same time
on the logarithmic time scale.

The answer comes from the length of
one excursion between zeros. It is
8π and fixes an elliptic integral.
Using [Huber and Wüstholz, Proposition
19.3](https://arxiv.org/pdf/1805.10104#page=192),
we [deduce](PLAN.md#step-2-no-exact-tie-between-standing-wave-rates)
that the ratio of the rates is
irrational. No two integer powers
can tie.

The [motion leaving the standing wave](PLAN.md#step-7-can-a-standing-wave-border-two-surviving-turns)
then preserves a symmetry of the leading
direction. For example, if the field
changes sign after half a lap, the
uniform outcome must have odd winding.
If the field becomes its complex
conjugate, the winding must be zero.
The full argument leaves either one
turn on both sides or zero on both.
In each case the departing motion
reaches a neighborhood where the
uniform outcome is stable. All nearby
settings on that side then settle to
that outcome, however long the initial
wait. Every standing-wave change is
therefore isolated.

## Which clock are we reading?

Take any setting a₀ at which the
final profile changes. Let V be the
profile reached at a₀. At a nearby
setting a₀+h, time the first drop of
energy to a fixed level slightly
below the energy of V. The time
[obeys](PLAN.md#step-6-fix-the-energy-clock)

    t(h) = (j/μ) log(1/|h|) + C_± + o(1).

The constant can depend on the side.
The positive integer j and growth
rate μ are the same on both sides.
The extra wait per halving tends to
j log(2)/μ. A field zero can occur
at a different time.

| Profile and direction | Growth rate μ, about | Extra wait divided by j, rounded out |
| --- | ---: | ---: |
| One-turn dip | .49267 | 1.4069180258 to 1.4069193616 |
| Two-turn dip | .43261 | 1.6022365414 to 1.6022406864 |
| Standing, angular B | .499999949 | 1.3862945026 to 1.3862945027 |
| Standing, angular C | .500000051 | 1.3862942196 to 1.3862942197 |
| Standing, radial | 7.0331·10⁻¹⁴ | 9.8555·10¹² to 9.8556·10¹² |

At a dip j=d. At a standing wave
j can be larger if a later power of
the adjustment grows fast enough to
overtake the first. The [bound](PLAN.md#step-4-find-the-rate-per-power-of-the-adjustment)
is d≤j≤d times the ratio of the faster
rate to the slower. For the imaginary
standing wave, with angular directions
B and C, the ratio forces j=d for
d≤10⁶. The real standing wave has
angular B and the very slow radial
direction. Its ratio exceeds 6·10¹².

### Looking once per unit of time

For instance, if d=1 at a two-turn
switch, the measured extra waits
eventually take just two values,
**one and two** ticks. About
60.22% of them are two ticks in the
long run. Rounding the two end times
of a run of halvings changes the
average by at most one tick divided
by the number of halvings.

Over 256 sufficiently late increments,
the average differs from the limiting
extra wait by less than .005. This
separates all [45 alternatives](readings.csv)
through j=9 except the two angular
ones at the same j. With 2²⁷ late
increments the tolerance falls below
10⁻⁸ and all 45 separate. For the
four short waits through j=8 the
tests also exclude all larger j.
For the slow radial wait, a very high
multiple of a faster clock is outside
the comparison.

These limits require **exact halving
about the actual setting**. A fixed
error in a₀ eventually exceeds the
adjustment and can even put the launch
on the other side. We have no bound
on how many halvings it takes to reach
the stated accuracy. The table does
not say which changes the launches
actually reach.

## Reproduce

1. Run `python run.py 414` to make
   [rates.csv](rates.csv) and
   [readings.csv](readings.csv).
2. Run `python -B experiments/414-delays/check.py --details`
   to verify both tables and print
   the rate bounds and timing margins.

The [driver](delays.py) and independent
[checker](check.py) passed all forecasts.
Both use the dip enclosures from
[410](../410-boundaries/dips.csv).
Before scoring, review caught that the
eighth multiple for the two-turn dip
already exceeds 12.8. We [extended the
comparison](PLAN.md#can-the-readings-distinguish-them)
through j=9 and bounded the rest
from j=10. The numerical tests cover
the rates and timing resolution. The
[proof](PLAN.md) handles the actual
motions without a search over settings.
