# 340 · What if we can aim the detector?

**Choosing both positions cuts the growth in shots from
quadratic to linear.** The budget E limits the mean
squared rate at which one arrow turns relative to the
other. For fixed reliability, [fresh hidden random
starts](../336-current/) cost order E². A camera
aimed at a grid can recover the whole difference in
turns with order E shots.

The constants matter. Take error probability at most
1/16 on every input and count each binary output as
one shot. These are bounds on a fixed cap.

| E | Enough with aim | Necessary with hidden starts |
| ---: | ---: | ---: |
| 16 | 117,864 | 356 |
| 1,024 | 7,664,904 | 1,463,636 |
| 8,192 | 61,338,456 | 93,672,788 |
| 32,768 | 245,363,256 | 1,498,764,628 |

At 8,192 we can already prove a saving. At the first
two budgets these bounds leave the comparison open.
The proof also gives lower bounds for a camera that
can aim. At 8,192 one such bound is just 3,584 shots.
The minimum could be much smaller than our working cap.

## Count whole turns as the grid gets finer

Use unit arrows and exact positions. Measure the change
in their relative angle between the ends of each half
lap. Repeat on quarters, eighths and so on down to M
equal intervals. Take M to be the smallest power of
two at least 8E. All positions can be set in advance.
A common unknown shift of the grid makes no difference.

1. Estimate each angle change in turns between −1/2
   included and 1/2 excluded. Set the full lap to zero.
2. At each split, add the two child readings, subtract
   the parent reading and round to the nearest integer.
3. Add these integer corrections over the whole grid.

For one steady turn each half reads −1/2. At the first
split the correction is −1. At the next two splits
each pair of quarters gives 1/4 + 1/4 − (−1/2) = 1.
The remaining corrections vanish. The sum is one.

The sum works whenever each estimate is within 1/8
turn around the circle. At one split the three errors
total at most 3/8, so rounding remains safe. The
rate limit keeps the smallest intervals from hiding
any whole turns. Simply adding the readings on those
small intervals could accumulate M/8 turns of error.

## Keep the shot count down

One shot gives +1 or −1 with average equal to the
cosine or sine of the true change, as chosen. Each
shot uses fresh randomness. The camera may repeat a
pair of positions.

First try a batch of cosine shots. If all give +1,
use zero for the estimate. Otherwise estimate both
cosine and sine from fresh batches and use the direction
of the resulting vector. Very small turns rarely
trigger the second step. This helps bound the chance
of **any** error above 1/8 across the whole grid.

The [proof](PLAN.md) assigns larger batches to the
coarser levels. The table charges every batch, even
those skipped. For error probability δ≤1/4, the cap
has order E log(1/δ). The same order is necessary
even for expected cost and even if the observer can
change positions and detector phase after each shot.
To prove this we hide a full turn in a short arc and
let it accelerate. Then two positions inside the arc
give different offsets as the arc moves. This matters
when a detector can be tuned to make one output
impossible at a particular offset.

## How coarse can the grid be?

Consider a separate test. Guarantee errors of at most
1/8 turn on each angle and let them be chosen against
us. With **16 marks** the simple rule works for
E < 2.4. At 2.4 one interval can hide a change of
3/8 turn and report −1/2. The true count can be
zero while the sum gives −1.

Checking which counts fit all the reports and the
rate bound works a little longer, up to but excluding
E = 4,624/1,815, about 2.548. At this value a tie and
a difference of −1 can give the same allowed answers
on **every pair of marks**. A binary detector can
still spend more shots to get finer estimates.

Run `python run.py 340` and
`python -B experiments/340-aim/check.py --details`.
The two calculations agreed on [90 shot budgets](budgets.csv)
and [seven grid thresholds](forks.csv). All predictions
passed. The checks cover the bounds, constructed waves
and rounding cases. They do not simulate random shots.
