# 365 · Can the first angle tell us where to look next?

**Yes, on some short lists.** With 25 marks at
N=128, two fixed questions reached 89.13%
accuracy. Letting the first answer choose the
second question raised this to 93.48%. That
matched the best possible score even with the
whole mark visible.

## Two questions about the same count

Choose one list by a fair coin. Draw n uniformly
from that list. In [N,2N) use the primes and the
composites left after crossing out the multiples
of all primes through ⌊√(10 log₂ N)⌋. At N=128
that leaves 23 primes and seven composites.

At launch the arrow at position x in laps points
along nx turns, ignoring whole turns. Allow any
position a/q for integer a. The arrow lands on
one of q marks. Ask which half of the circle
contains the arrow. We can turn the dividing line
and change the position between questions.

With a **binary** answer, a mark on a dividing
point belongs to the half starting there. With
**ties**, a hit on either dividing point gives
a third answer. Both times we choose the settings
and decisions with both lists in hand. We score
on those same lists.

| N=128, q=25 | Binary | Ties |
| --- | ---: | ---: |
| One look | 19/23 | 19/23 |
| Two chosen in advance | 41/46 | 21/23 |
| Second chosen after the first answer | 43/46 | 43/46 |
| Whole remainder on division by 25 | 43/46 | 43/46 |

There are 300 questions on the [finite menu](PLAN.md#a-finite-menu-for-every-rotation)
for each column. This covers all positions and
rotations allowed here. In the binary column,
30 of the 90,000 ordered pairs reached the best
fixed score. Six choices of the first question
can lead to the best score with feedback.

## When the extra choices make no difference

At N=128 with 29 marks, both binary strategies
using two looks scored 20/23. With ties the
best fixed pair still scored 20/23, but feedback
raised this to 41/46. Here the extra answer
helps only in the test that allows feedback.

With 33 marks at N=8192, **18 binary pairs and
44 pairs with ties** reached the whole-mark
score of 47321/90470. All those pairs can be
set in advance. Any question at a/q depends
only on the remainder on division by q. Even
unlimited feedback within this menu could do
no better.

Of 148 checks, 135 passed and 13 missed. Both
calculations agreed on every field. All misses
were equalities in strict predictions.

| Predicted strict gain | q | N where the scores tied |
| --- | ---: | --- |
| Feedback, binary | 29 | 128 |
| Feedback, binary | 33 | 128, 1024, 8192 |
| Feedback, ties | 33 | 128, 1024, 8192 |
| Ties with feedback over binary with feedback | 29 | 1024, 8192 |
| Ties with feedback over binary with feedback | 33 | 128, 256, 1024, 8192 |

At 25 marks one look with ties always fell
short of the whole mark as predicted. See
[binary.csv](binary.csv) and [ties.csv](ties.csv)
for the scores and winning counts.

## What can many looks buy on long lists?

Now allow **any real position** at every step.
With fixed α between zero and one, put
T=(log N)^α using natural logs. At each look
allow exp(T) cuts with separate answers on the
cuts. Alternatively, report the whole angle
with fresh uniform error of half-width at
least exp(−T) turns. In either model every
later setting can use all earlier replies.

The [proof](PLAN.md#compare-one-path-at-a-time)
gives the same limit as [one look in 362](../362-arcs/)
under the real-zero gap used there. The best
score tends to 50% for α≤1/2 and to 1−1/(4α)
for α>1/2. This allows a fixed number of looks
or a growing cap d with d log(2d)=o(log log N).
It also allows a fixed bound of at least one
on the expected number of looks under each list.

To see why, fix one whole sequence of answers.
All positions along that path are now fixed.
The [comparison on each path](PLAN.md#give-away-a-residue-and-a-short-interval)
bounds how much more likely that path can be
under the primes. One error term is proportional
to the probability of the path. The other is
small enough to sum even over every possible
answer sequence. For noisy readings we can
simulate each reply from a finer set of bins,
with little chance of **any** discrepancy even
when the next choice depends on the exact reply.

For a fixed number of looks or bounded expectations,
when the log of the cut count or reciprocal error
is o(log N), the sharp general ceiling is 75%.
The [plan](PLAN.md#find-a-common-denominator-for-the-slow-angles)
gives a sufficient restriction for growing d.
These sharp upper bounds use the October 2026
preprints of [Banks](https://arxiv.org/pdf/2610.15483v1#page=2)
and [Kerr](https://arxiv.org/pdf/2610.21099v1#page=1).
We have not independently checked their proofs.
The [older progression estimate](https://arxiv.org/pdf/2108.10878v2#page=1)
with the other classical inputs gives a weaker
general ceiling of 87.5%. The finite results
need no assumption about zeros.

Run `python run.py 365` and
`python -B experiments/365-looks/check.py --details`
from the project root. The [driver](looks.py)
compares signed label counts on intersections.
The [checker](check.py) counts unavoidable
mistakes using consecutive marks and checks
the reduction to the finite menus.
