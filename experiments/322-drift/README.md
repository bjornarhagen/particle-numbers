# 322 · Why the turns change early

**The average arrow gets ahead of the forecast.** At 641
turns it reached a reference length about 0.021 time units
early. The new calculation predicted an advance of 0.021.
We measured the length directly, before applying a rule for
counting turns.

Near the [critical push](../315-tipping/), the average
arrow grows while the ripple around it shrinks. The ripple
also gets a little wider and narrower many times. For a
short interval it can surround zero when wide and miss it
when narrow. That makes all the turns come and go together.
In [319](../319-switches/) both ends of this interval
looked early in every launch.

## When does the average catch up with the ripple?

Use the length of the widest leading ripple as a ruler.
It shrinks by the factor exp(−t/4). Here are the times when
the average arrow reached one such unit at the central push.
Both predictions use the same starting data and the same
estimate of the growing part of the mean.

| Turns | Original prediction | With correction | Simulated crossing |
| ---: | ---: | ---: | ---: |
| 641 | 9.29869 | 9.27762 | 9.27738 |
| 1,282 | 9.97114 | 9.95608 | 9.95596 |
| 2,564 | 10.64359 | 10.63284 | 10.63277 |

The original formula uses the growth rate reached when
the ripples are gone. The remaining ripples still slow
that growth. Tracing the growing solution back from its
later rate therefore puts the mean **farther along** at
the time of the switch. The mean's own cubic force makes
a smaller correction in the other direction.

In the [calculation](PLAN.md#a-correction-for-the-length-of-the-average-arrow),
the fractional gain near one unit is about 2.27 times
exp(−t/2). Dropping the cubic term gives about 2.45.
At 2,564 turns the [measurements](profiles.csv) gave 2.281
at the central push and 2.284 on averaging the two nearby
pushes. Including the cubic term was closer in all twelve
planned comparisons, including the second reference length
of about 0.954 units.

For each doubling we expected the advance to retain about
71.45% of its previous value. We got 71.17% to 71.29%
in eight comparisons. The [proof](PLAN.md#the-effect-on-the-two-times)
also gives this leading advance for the first and last
actual zero times as the number of turns grows. We give
no starting count. The length readings above measure
where the mean crosses a level. A zero of the whole wave
also requires the ripple to meet it.

## The clock and the safety margin still matter

At 2,564 turns and the central push we saw the following
[changes](windows.csv). A larger margin demands stronger
evidence that one component dominates the rest. The second
clock samples only near the widest and narrowest ripples
and shifts the readings by two ticks in either direction
in a repeating pattern.

| Clock | Margin .0001 | Margin .001 |
| --- | ---: | ---: |
| All 64 ticks per cycle | 19 | 15 |
| Shifted readings | 17 | 15 |

All 36 combinations of launch, clock and margin gave
at least three changes. In each, the correction improved
the predicted midpoint between the first zero-turn and
last full-turn readings. Both predictions allowed for
the same clock and margin.

**Looking back at the miss in 319**, start from its
predicted end time 8.84616 at 509 turns and k=−1/4.
The margin of .001 brings that to 8.84422. The new
correction brings it to about 8.81776. The last accepted
reading at 8.79368 was still 0.02407 earlier, just under
the 0.02469 between widest ripples. The next widest ripple
failed the safety test in 319. This comparison uses the
old forecast and is separate from the fresh tests.

## What remains unexplained?

The correction is the same for opposite adjustments of
the push. The measurements still differ. Looking at the
new results after scoring, the stronger push reached one
unit later than the weaker push by 0.005785, 0.002894
and 0.001447 time units in order of increasing count.
That gap almost halves at each doubling. Its cause is open.

## Checks

Run `python run.py 322` and
`python -B experiments/322-drift/check.py --details`.
The [driver](drift.py) separates free waves and force kicks
at 16 sites per repeat. The [checker](check.py) solves
the damped equation at 24 sites with extrapolated midpoint
steps. The two calculations agreed on all detected counts
and endpoint ticks. The interpolated crossing times differed
by less than 0.00000042. The [planned tests](PLAN.md#fresh-tests-before-scoring)
gave 214 hits, no misses and no unresolved comparisons.
They reuse nine launches, so these comparisons are related.
The simulations end by time 12. Agreement between grids
cannot exclude extra switches or certify a numerical error
bound for the continuous wave.
