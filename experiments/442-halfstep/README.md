# 442 · When three and four can use the same speed

**A speed allowance of exactly half a
turn changes which waves can hide
the count.** On 400 sites it cuts
the critical budget for changes
in brightness by a factor of 101.
Just below half, the price of the
higher cutoff is very precise readings.

## A difference of .018 degrees

Take one frozen picture of a wave.
Place 400 equally spaced arrows
around a ring. Each full turn gives
.9° per step at steady speed. The
count can be any integer from 1
through 100. Let the speed vary by
at most δ turns per lap of position
from the true count.

| Allowance δ | Fastest step at three turns | Slowest step at four |
| --- | ---: | ---: |
| 0 | 2.700° | 3.600° |
| .49 | 3.141° | 3.159° |
| .50 | 3.150° | 3.150° |

At .49, even one step can tell
these two counts apart if we know
its angle to better than .009°.
At .50, both waves can show the
same steps on a long bright arc.
The extra turn can be almost
entirely on the dim side.

## How dark can the wave get?

Keep the mean squared length one
around the continuous ring. K
limits the root mean square rate
of change of arrow length per lap.
All true lengths are positive.
Measure each arrow with an absolute
error up to ν in any direction.
The errors can act together.

Here are the [exact cutoffs](PLAN.md#model-and-predictions)
for the **first K where every
positive error allowance can fail**.

| Speed allowance | At 400 sites | At J sites |
| --- | ---: | ---: |
| Below half | 200π | πJ/2 |
| Exactly half | 200π/101 | π/(1/2+2/J) |

For each positive ν at or above
the critical K we can make a
three-turn and a four-turn wave
give identical noisy readings.
Even the prime label is then lost.
The example can depend on ν.
With exact samples both counts
are always recoverable by adding
the signed angle changes.

* At half, make a bright arch
  **202 steps wide**. Its two
  ends are almost dark. All 201
  interior arrows lie within the
  central 200 steps. Both waves
  can turn at 3.5 there, apart
  from an arbitrarily small change
  to smooth out the corners.
* Below half, use a bright arch
  **two steps wide**. Just one
  sample lies inside it. Make the
  waves point the same way at that
  site. All other samples can be
  arbitrarily short.

The [proof](PLAN.md#hide-the-difference-near-the-dim-side)
uses the same shape stretched to
these two widths. The required K
varies inversely with the width.

## How to recover the count

Below the relevant cutoff some
positive ν works for **every**
allowed wave. At K=200π/101,
here are conservative examples
from the [400-site checks](approach.csv).

| δ | Safe absolute error per arrow |
| --- | ---: |
| 0 | .00287 |
| .49875 | .00000719 |
| .499996875 | .0000000179 |
| .5 | 0 |

The positive allowances shrink
continuously as δ approaches half.
They follow from two rules.

1. Below half, [test candidate counts
   on pairs of arrows](PLAN.md#many-pairs-of-readings-below-half).
   Compare their measured angle
   change with the candidate's
   change over that distance. Allow
   for speed variation and for the
   direction errors at both ends.
   Shorter arrows need more leeway.
   A wrong count passing every
   test would force the bright
   sites into groups too narrow
   for the allowed K.
2. Even at half, [follow a long bright
   stretch](PLAN.md#a-long-stretch-works-even-at-half)
   when K is small enough. Add the
   angle changes and divide by the
   fraction of the ring covered.
   Then round. Interior errors
   cancel and less than half the
   ring is missing.

The [bounds](PLAN.md#model-and-predictions)
give the scale of the largest safe
error up to constant factors. Use
the better guarantee for the given
wave class. The particular constants
might improve.

## Checks

The [driver](halfstep.py) and
[independent checker](check.py)
agreed on [33 cutoff cases](cutoffs.csv)
and [189 trials](approach.csv)
at 400, 1,600 and 6,400 sites.
All forecasts passed. Below half,
the test on the broad arches rejected
four turns from exact three-turn
samples after comparing the peak
with sites one, three and ten or
eleven steps away, respectively.
This checks one rival on specific
waves with a declared error budget.
The direct rule on every pair and
candidate at 400 sites would take
7,980,000 comparisons.

From the project root use standard Python.

```sh
python run.py 442
python -B experiments/442-halfstep/check.py --details
```
