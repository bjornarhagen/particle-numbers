# 368 · What did the perfect eleven-bin grid learn?

**Every grid that scored 100% on the first list
fell below 50% on the next one.** This uses the
same decision rule throughout, including calling
an unused training bin prime. The best of the
perfect settings reached just 47.21% at N=256.

## How seven counts fit into three bins

Use the primes in [N,2N) and the composites
remaining after crossing out multiples of primes
through ⌊√(10 log₂ N)⌋. Give each list half
the weight and each count on a list the same
share. At N=128 this gives 23 primes and seven
composites.

At launch look at position x laps. Number eleven
equal bins from 0 to 10. Multiply the angle in
turns by eleven, add a shift τ measured in bin
widths and round down. Use the remainder on
division by eleven.

Among the settings that separated the two lists,
we chose one with the greatest tolerance for a
position error. We used only the 30 training
counts for this choice. It has

    x = 1173/5713 laps,       τ = 5/58 of a bin.

| Bin | Training composites | Training primes in this bin |
| ---: | --- | ---: |
| 4 | 143, 187, 221 | 0 |
| 7 | 169, 247 | 0 |
| 10 | 209, 253 | 0 |

Call these three bins composite and all others
prime. For example 169 turns give a direction
of 3995/5713 of a turn after dropping whole
turns. Multiplying by eleven and adding 5/58
gives a number between seven and eight.

Now try 271, a prime in the next range. Its
direction is 3668/5713 of a turn. The same
calculation puts it in **bin 7** too. This is
the first error in increasing order on that list.

## How easy is a perfect fit?

We tested every way of assigning the composite
label to seven of the same 30 counts. Of the
2,035,800 choices, **206,518** could be separated
perfectly by eleven bins. That is **10.14%**.
Each labeling could use its own position and
rotation. This comparison assumes equally likely
relabelings. It gives no model for how primes
are distributed.

Now keep the true labels and choose the position
and rotation uniformly. The fraction of settings
that separate the lists is just **0.002032%**,
exactly 107/5266404. Of 1,690,678 regions with
fixed assignments to bins, 62 worked. Their
areas differ, so we sum the areas to get the
probability. The [plan](PLAN.md#how-much-freedom-did-the-grid-have)
explains why this covers even settings with
points on a bin edge.

At the chosen setting, a position error strictly
below **1/125686 lap** in either direction keeps
every training count in its bin with τ fixed.
This is the largest such tolerance. A larger
error might still leave a prediction unchanged
if two neighboring bins have the same answer.

## Freeze every decision and move to a new range

Train each perfect setting on N=128. Freeze
its position, shift and decision for each bin.
Also train the aligned position x=1/11 with
zero shift, which scored 91.30% on the first
list. In each bin use the label with more
training weight, choosing prime in a tie or
an unused bin.

| New N | Aligned | Chosen setting | Worst perfect setting | Mean | Best | Share beating aligned |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 256 | 52.56% | 42.71% | 41.55% | 44.02% | 47.21% | 0% |
| 512 | 56.62% | 46.57% | 45.38% | 52.24% | 58.24% | 4.90% |
| 1024 | 60.87% | 55.85% | 42.49% | 50.93% | 56.58% | 0% |

The last four columns cover all settings perfect
on the training list. The mean and the share
beating aligned use uniform area conditioned
on that perfect fit. No later range had a tie
with aligned. The best and worst are summaries
after scoring. We could not choose either one
from the training scores alone.

[362](../362-arcs/) reached 89.53% at N=256
by tuning the camera and decisions on that
range itself. We knew this earlier result.
Here the later lists were held out of fitting.
We have not tested changing the default on
unused bins.

## Checks

The [driver](transfer.py) sweeps bin crossings,
then subdivides the perfect regions to count
the later scores. The [checker](check.py) also
tests all labelings by anchoring an edge at each
training angle. It reconstructs the tolerance
from three contacts with edges and computes
transfer areas from intersecting line segments.
See [fit.csv](fit.csv) and [transfer.csv](transfer.csv)
for exact results.

The two calculations agreed. Of 34 checks,
27 passed and seven forecasts missed. The
position tolerance fell below the predicted
1/100000 lap. On all three later ranges we
predicted the mean would beat aligned and more
than half the perfect area would beat aligned.
Both comparisons failed each time.

Run `python run.py 368` and
`python -B experiments/368-transfer/check.py --details`
from the project root.
