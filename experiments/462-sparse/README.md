# 462 · Thirty-five sites for over a million possible counts

**Take five readings. Move the group
a short way around the picture. Take
five more.** Repeat with shifts six
times smaller each time. This reads
the whole starting count with forty
sites in our example. A [tighter
bound after the tests](#nine-choices-after-the-tests)
brings it down to **35**.

Take the same single picture as in
[459](../459-spectrum/). The starting
angles can have a one-cycle sine ripple
of up to 1/4 radian pointing any way
around the ring. We read length and
direction together. The [guarantee](PLAN.md#assumptions)
starts at 32,768 turns and requires
a known upper limit.

## Try 1,346,269 through 2,692,538 turns

There are 1,346,270 possibilities.
The lower endpoint is Fibonacci.
The upper endpoint is twice that
number. A full grid with one site per
possibility works. With one site fewer
on an evenly spaced grid, the two
endpoints can [look the same](../459-spectrum/PLAN.md#how-can-it-fail).

Instead take **eight groups of five**
at the same time. Within each group
the sites are 72° apart.

1. At the first five sites compare
   the averages after undoing zero,
   one, two, three and four turns.
   The [peak rule](../459-spectrum/)
   gives the remainder of the count
   on division by five. Keep track
   of whether the winner is the center
   or one of its neighbors.
2. Shift those sites by 12°. Measure
   the same winning average again.
   Each extra five turns in the
   starting count rotates that average
   by an extra 60° relative to the
   first group. This distinguishes
   the six possible remainders on
   division by 30 that fit step one.
3. At a shift of 2° from the first
   group, each extra 30 turns now
   contributes 60°. This gives the
   remainder on division by 180.
   Keep dividing the shift by six.

Seven shifts take us to division by
5 × 6⁷ = 1,399,680, enough to single
out one count. The example follows
from the general bound. The separate
[cost table](controls.csv) starts at
the 24th Fibonacci term and then
advances twelve terms per row.

## The price of fewer sites

With upper limit N, position errors
can be at most .0008/N radians for
this guarantee. Multiply every arrow
by exp(T/4) to undo damping. Error
in each scaled arrow tip can be at
most .005 times the larger of the
ripple height and 1/N. For the example,
the following bounds suffice even
when there is no ripple.

| Quantity | Allowed up to | A power of two that fits |
| --- | ---: | ---: |
| Position in radians | .0008 / 2,692,538 | 2⁻³² |
| Arrow tip distance | .005 / 2,692,538 | 2⁻³⁰ |

These are absolute error budgets.
We assume exact timing and arithmetic.
The positions matter. With independent
errors as large as 2π/N radians, every
site can land on the misleading grid
above, however many we try.

For a fixed ripple of 1/8 radian, the
allowed reading errors let an adversary
round both components. That leaves a
fixed number of possible answers per
site, regardless of the count. This
[lower bound](PLAN.md#what-could-fail)
shows why the number of readings must
grow at least logarithmically with
the number of possible counts. We
have no claim that 35 is minimal.

## Why six choices?

At five equally spaced sites the center
and the two pairs of neighbors all
fall in different bins. After bounding
the remaining terms in the wave, the
winning average in each group is
within 24% of the length of its ideal
arrow in tip distance. Even if the
two errors turn the arrows opposite
ways, the resulting angle difference
is off by less than 30°. That is
half the spacing for six choices.

We [tested](tests.csv) 1,080 sequences
of comparisons, turning the two arrows
13° each in opposite directions. The
26° difference made all **seven-choice**
versions miss their first digit. For
seven, half the spacing is only about
25.71°. The errors were synthetic.
This tests what the error allowance
permits. It leaves open whether real
waves generate those particular errors.
Tighter bounds could change the limit.
We see no link here to the earlier
seven-step memory result.

All six-choice sequences recovered
the count. Ignoring which neighbor
won caused 360 first-digit errors.
One extra turn adds 12° to the first
shift. In those cases the error grew
from 26° to 38°.

## Nine choices after the tests

**The wave gives us a better bound
than the synthetic errors allowed.**
This deduction came after the tests.
The tests still use six and seven.

The first average we keep is the
strongest one in its group. That
fact protects its direction. For a
proof, imagine rotating the shifted
average back by its true angle
(n+p)γₗ. As in the [plan](PLAN.md#the-five-positions),
both arrows are within E of the
**same** ideal coefficient. Their
distance is at most 2E, and the
first has length at least P₀−E,
where P₀ is the largest ideal
length among the five. We can bound
the angle between them in one step.

Write H=max(δ,1/n), θ=π(3−√5)/2
and r=nθ. Use the unrounded error
estimate from [459](../459-spectrum/PLAN.md#why-the-peak-rule-works),
with the position and reading errors
here, so we can take

    E = (1625/n + δ²/6)δ + .005H + .0041P₀.

The center has ideal length at least
.984|cos r|−.042/n. The stronger
neighbor has ideal length at least
δ |sin r| sin θ /2. Here sin θ>.93
by 1.199<θ<π/2 and the lower bound
x−x³/6+x⁵/120−x⁷/5040 at x=1.199.

* When δ>1/n, we have P₀>.46H.
  If |cos r|≥.52δ use the center.
  Otherwise |sin r|>.99 and the
  stronger neighbor suffices. Since
  1625/32768+1/96<.0601, we get

      E/P₀ < .0651/.46 + .0041 < .1457.

* When δ≤1/n, the center exceeds
  .297H as in the plan. We also
  have P₀≥.45δ. This follows at
  once if H≥2δ. For H<2δ and
  |cos r|≥.57δ the center exceeds
  (.984·.57−.084)δ. Otherwise
  |sin r|>.98 and the stronger
  neighbor suffices. Now

      E/P₀ < .0497/.45 + .005/.297 + .0041 < .132.

Thus 2E/(P₀−E)<.3412<sin(π/9),
using x−x³/6 at x=3.14/9. The disk
of radius 2E around the first arrow
tip spans less than 20° to either
side as viewed from the origin.
That is enough for **nine** directions
40° apart, and hence also for seven
or eight. The earlier 26° stress
exceeds what these bounds permit.
We have no proof nine is optimal.

Replace six by nine in the shifts
and the number of candidates per
step. The first shift is now 8°.
Six shifts give 5 × 9⁶ = 2,657,205
as the final divisor. That covers
the same example with seven groups
of five, at the same precision.

We also checked the nine-choice
arithmetic separately after the tests.
Use 5,314,410 ticks per turn. Try all
1,346,270 starting counts in the
example, all three winning offsets
p=−1,0,1 and each of the six shifts.
Start each step with the correct
previous remainder. Compare the nine
candidate angles to the true angle
plus or minus **295,244 ticks**.
This is one tick inside the 20°
boundary. All 48,465,720 comparisons
gave the right digit. At **295,246
ticks**, one tick outside, every
comparison failed. This checks the
angle decision in isolation. The wave
error bound comes from the proof above.

## Checks

Both programs agreed on every sequence
and all twelve costs. All forecasts
passed. The [driver](sparse.py)
searches angles in fractions of a
turn. The [checker](check.py) uses
integer sectors and verifies the
individual digits.

    python run.py 462
    python -B experiments/462-sparse/check.py --details
