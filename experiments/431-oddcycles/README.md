# 431 · Is a 30° error per arrow safe?

**Three sites can fail. Six sites
work.** In both cases the test
breaks at every larger error limit.
The difference at exactly 30° comes
from requiring continuous turning
speed.

We want the remainder of the turn
count on division by three. Allow
the speed to vary by up to half a
turn per lap from that count. The
count can be any positive integer.
We know neither the count nor the
starting direction.

## What does the instrument measure?

Place arrows at equal intervals on
a ring. From each site measure the
signed angle to the arrow a third
of a lap ahead. On three sites we
step ahead by one. On six we step
ahead by two. The instrument reports
only these differences, reduced to
the range from 0° to just below 360°.

Each arrow has **one fixed error**.
If it points 30° too far ahead, this
adds 30° to the comparison ending
there and subtracts 30° from the one
starting there. A single comparison
can be off by 60° if its two arrows
err in opposite directions.

In [426's direct test](../426-residues/)
we instead bounded the error on each
comparison itself. Here is the
difference for six sites.

| Allowed speed error in turns per lap | Direct error per comparison | Shared error per arrow |
| ---: | ---: | ---: |
| 0 | Below 60° | Below 60° |
| 1/4 | Below 60° | Up to and including 45° |
| 1/2 | Below 60° | Up to and including 30° |
| 1 | Below 30° | Below 15° |

All errors within the indicated
limits are allowed. The guarantee
uses no probability law.

## Three readings that have two answers

Suppose we see **240°, 60°, 60°**.
These could come from four turns.
Each step would normally be 480°.
Allow the following deviations.

| At the three sites | First | Second | Third |
| --- | ---: | ---: | ---: |
| Change from steady position | 0° | 60° | 30° |
| Error in the arrow | −30° | 30° | 0° |
| Combined shift | −30° | 90° | 30° |

Add the successive differences of
the combined shifts to 480°. We get
600°, 420°, 420°. Reducing the angles
gives exactly our readings.

Now make **three** turns and reverse
all signs in the table. Each step
starts at 360°. The results are
240°, 420°, 420°. We again see
240°, 60°, 60°. Both waves meet
the speed bound. Both can turn
smoothly because the speed only
needs to reach the limit on one
of the three intervals.

## What changes with six?

The two triangles now interleave.
Both measure the same wave. If two
counts with different remainders
could still agree, the differences
between their speed corrections
would have to reach opposite limits
on neighboring intervals. This
would force an abrupt reversal in
the correction at their shared end.
The [proof](PLAN.md#several-triples)
shows why every possible confusion
at 30° needs this jump.

There are 18 ways to assign the
extra whole turns that could be
hidden by the six reports at this
error limit. Twelve would work if
we allowed corners. **None** work
with continuous speed. Allow just
a little more error and one can
round the corners.

For an exact decision, try the three
possible remainders. For each, list
the possible whole turns behind
each reading and test whether the
angle and speed bounds are consistent.
The [finite rule](PLAN.md#a-finite-rule-for-every-q-and-k)
also checks whether the bounds force
a jump. Only one remainder can pass
on valid data here.

## Checks and scope

The [formulas](PLAN.md#model-and-predictions)
give sharp limits for any number of
interleaved triangles and for a single
cycle of any odd length. In the other
odd cases the finite rule may require
many trials. Asking only whether the
count is divisible gives the same
limits. Every ambiguity used in the
proof can involve a divisible count.

The [driver](oddcycles.py) and
[independent checker](check.py)
agreed on 348 [single cycles](cycles.csv),
115 [multiple-cycle settings](collisions.csv)
and 13,122 small cases of the finite
rule. The tables report angles in
turns. A 1 under `closed` means the
listed limit itself still works.
All forecasts passed.

From the project root use standard Python.

```sh
python run.py 431
python -B experiments/431-oddcycles/check.py --details
```
