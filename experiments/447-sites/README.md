# 447 · Three readings when the sites can move

On a ring of 400 unit arrows,
**3% of a cell is safe** with
three averages. **5.5% can already
hide the difference between 97
and 98 turns.** This leaves the
exact boundary open.

Here each of the 400 sites can
move either way by the stated
fraction of the usual spacing.
We use the same misplaced sites
in all three readings. They stay
in order. The count is between
1 and 100. The turning speed is
positive and can differ from the
count by up to 100 turns per lap
of position. Each complex average
can have any error of magnitude
at most 1/1,600.

## A rule that works at 3%

The nominal spacing is .9° around
the ring. A 3% position error is
.027°. The gap between two sites
can grow by 6%. At the maximum
allowed speed the arrow can then
turn through 190.8° in one step.
Take half this angle, H=95.4°.

1. For each step from one site to
   the next, form a unit arrow
   pointing along the signed angle
   change. Average all 400 arrows
   to get R₁. Repeat with twice
   and three times each angle
   change to get R₂ and R₃.
2. Rotate R₁ back by H, R₂ by 2H
   and R₃ by 3H. Call their
   vertical components x,y,z.
3. Use radians for H in the
   following expression and round
   the result to the nearest integer.

       (200/π)(H + 1.672862 x − .470331 y + .098555 z)

The [weights at tick 600](spacing.csv)
are stored in units of 2⁻⁹⁶.
They leave more than .0003357
radians before the rounding
boundary, including the allowed
errors in the averages. Even the
six decimals shown here work.
Rounding three weights changes
the angle by at most
3·.0000005·(1+1/1600) radians,
leaving over .000334 radians.
This last comparison uses the
recorded margin after scoring.

## What the position errors cancel

Move just one site. The step
arriving there gains exactly the
angle the departing step loses.
The total angle stays fixed.
The three averages use sines and
cosines, which can still change.

Keep the [short weights of
444](../444-sines/) and charge
the largest possible change on
every step. The resulting bound
is very cautious. Just using the
fixed total improves it without
changing any measurement or
weight.

| Test | Exact averages | Error up to 1/1,600 |
| --- | ---: | ---: |
| Charge each step separately | .01% | .005% |
| Use the fixed total | .7% | .4% |
| Move the center, same weights | .8% | .4% |
| Move the center and change the weights | 4.5% | 3% |
| First pair giving a wrong decision on one wave | 7% | 5.5% |

The first four rows give the
largest **tested** site shifts
that passed the corresponding
bound. Read each column separately.
The last row gives an actual
ambiguity. An unsuccessful bound
alone cannot show that three
averages fail.

## What goes wrong at 5.5%?

Use the layout in [limits.csv](limits.csv)
at tick 1100 with e4=1. Alternate
a gap 11% wider than usual with
one 11% narrower. Do this 114
times. Keep the other 172 gaps
at their ordinary width.

For 97 turns we need 114 of
the large gaps. For 98 turns
we need only 67. In each wave
there are plenty of small angle
changes to put into the narrow
gaps. The two waves can therefore
use **the same sites**.

The [calculation](PLAN.md#a-collision-with-the-same-sites)
builds four groups of 67, 114,
85 and 70 steps. It reflects
their angles about a common
center, keeping 64 other angles
the same. Each ideal average for
97 turns is exactly 2/1,600 from
the corresponding one for 98.
Reporting the midpoint in each
case hides the count and even
the prime label.

## How many readings on larger rings?

With J sites, counts through J/4
and speed error J/4, the exact
cost changes sharply when each
site can move by half a cell.

* For any fixed allowance below
  half a cell, the required number
  of consecutive averages grows
  logarithmically with J. The
  [precise formula](PLAN.md#less-than-half-a-cell)
  also covers some positive
  measurement errors.
* At half a cell the count needs
  J/2 exact averages. On 400 sites
  that is 200. The prime label
  needs 199 because 97 is the last
  prime before 100. With **any**
  positive error allowance no
  finite number guarantees either
  decision at half a cell.
* Above half a cell some gaps can
  be wider than two cells. Put
  one extra full turn in each
  of 98 such gaps on 400 sites.
  Shorten the two gaps after
  each long gap to make room.
  A wave with two turns can
  then match one with 100 at
  every site, keeping even the
  original 400 arrows identical.
  [All gaps stay positive](PLAN.md#more-than-half-a-cell).

These conclusions concern the
first d averages. Forming them
costs J samples, J conjugations,
dJ complex products, d(J−1)
additions and d scalings. The
three readings above cost 1,200
products, plus three rotations
and the weighted sum. We assume
exact processing beyond the
stated report errors. If site
movement stays below half a cell
and we keep **all** 400 exact step
directions, 400 products suffice.
Each true
step lies strictly between zero
and one full turn, so we can
add the angles directly.

## Replay and correction

The first [driver](sites.py) run
wrote eight integer margins with
a trailing `.0`. A zero divided
by one in the shifted-center
calculation had brought in
floating-point arithmetic. The
[independent checker](check.py)
rejected the first such entry.

The corrected driver uses exact
fractions there and checks the
types of the interval bounds and
every output field. A fresh run
and full independent replay passed.
Comparing with the archived run
gave eight changes of spelling
and **no numerical differences**
when read as fractions. The plan,
checker and forecasts stayed fixed.

All 26 forecasts passed. The
checker recorded 118 passes
including 58 rows of margins
and 34 attempted pairs, with no
misses or unresolved comparisons.
From the project root use standard
Python and the two [helpers from
444](../444-sines/).

```sh
python run.py 447
python -B experiments/447-sites/check.py --details
```
