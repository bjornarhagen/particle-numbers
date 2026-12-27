# 441 · What changes when a step can make a full turn?

**Asking just for the prime label
saves one reading out of 200**
on the ring with 400 sites and
1 to 100 turns. The starting
direction is unknown. The ring
always turns forward. Its local
speed can differ from its turn
count by as much as 300 turns
per lap.

Here the readings must be exact.
Any positive common error, however
small, can defeat every finite
number of them.

## The price of one yes or no

Between each arrow and the next,
take a unit arrow at their relative
angle. Average all 400 such arrows.
For the next reading, double each
angle before averaging. Then triple
it, and so on. Give the decoder
only these consecutive complex
averages.

| Question | Least readings | Complex products |
| --- | ---: | ---: |
| How many turns? | 200 | 80,000 |
| Is the count prime? | 199 | 79,600 |
| Is it odd? | 200 | 80,000 |
| Is it a square? | 200 | 80,000 |

One is a nonprime. The saving
comes from a feature of the list.
The last prime before 100 is 97.
The gap is three. Half that gap,
rounded down, is the saving in
readings. For parity and squares
the label changes between 99 and
100, giving a gap of just one.

More generally use N=M² for M≥4,
J=4N sites, counts 1 through N and
speed variation at most 3J/4.
Write G for N minus the last prime
below N. [The exact minimum](PLAN.md#instrument-and-claim)
for recovering the count is J/2.
The prime question saves ⌊G/2⌋
reports and J times as many
products. This saving is a
vanishing fraction as N grows.
Among the 77 [tested ranges](costs.csv)
the largest saving was 13 reports
at N=5,776, where the last prime
is 5,749.

## How a turn can hide

At 100 turns a step can just reach
one whole lap. Its arrow then points
in the same direction as for zero
motion. Zero motion itself is
forbidden. This distinction is
why exact measurements matter.

* Take three tiny steps at 97
  turns and three nearly full steps
  at 100. Adjust the other 397
  steps. At 198 readings there are
  396 real coordinates and one sum
  to match. [The construction](PLAN.md#an-exact-collision-across-the-end-of-the-lap)
  matches all of them **exactly**.
  It suffices to take the tiny
  steps as small as 2⁻²⁷⁴² laps.
  This is one conservative choice.
* With 199 readings, 99 and 100
  can still agree, by changing
  one tiny step to a nearly full
  one. Both counts are nonprime.
  Now [all pairs with opposite
  labels separate](PLAN.md#why-enough-reports-force-the-label).
  Roughly, the two lists of steps
  sorted by angle would have to
  alternate too often, or both
  leave too long a stretch near
  a whole lap empty.

When the last prime is just two
short of N the last comparison
needs more care. At N=25, for
example, the pair is 23 and 24.
[Tracing the roots](PLAN.md#the-last-case-a-gap-of-two)
between the two possible lists
shows that no step could cross
the missing stretch. This part
of the proof was needed on 22 of
the 77 ranges.

## What the table leaves out

Getting the reports still uses
all J sites. At the minimum for
the label, [one decoder](PLAN.md#costs-even-with-exact-readings)
tests each candidate count for
compatibility with the means,
the allowed directions and the
total number of turns. All
surviving counts have the same
label. This requires arithmetic
or a prepared label list. Its
coarse cost bound J^O(J) assumes
exact real arithmetic and exact
comparisons. We proved the
measurement minimum without
running that expensive decoder.

If we could keep all the individual
step directions, J products would
suffice. Read each angle in (0,1]
laps and sum. This too needs exact
directions here. [432](../432-harmonics/PLAN.md#when-even-the-original-sampled-arrows-can-coincide)
exhibits arbitrarily close readings
at counts 2 and N. Limiting the
speed variation to J/4 instead
permits [much cheaper estimates
with measurement error](../438-bandwidth/).

## Checks

The [driver](seam.py) and
[checker](check.py) agreed on
77 budgets and 16 [sufficient
shifts](shifts.csv). All 120 checks
and forecasts passed. They verify
the finite counts and displacement
bounds. The proof supplies the
exact angles by a convergent
iteration.

```sh
python run.py 441
python -B experiments/441-seam/check.py --details
```
