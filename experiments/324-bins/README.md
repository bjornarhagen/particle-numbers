# 324 · How fine must the camera be to count the turns?

**To read one of N counts with a fixed high chance of success,
one noisy angle needs roughly N² bins.** Without error N bins
suffice. Here the error comes from the [coin tosses of 321](../321-noise/).
It has gaps at every scale. The camera can choose its position
for the advertised range and gets one look at a steady winding.

For counts 1 through 64 we tried a position 127/4,096 of a lap
from the start. Divide the reported angle into 4,096 equal
bins. If several counts fit, pick the smallest. The average
accuracy was **99.05%** for equally likely counts. On the hardest
input it fell to **82.81%**. Another position, 129/4,096,
separates the first 53 counts perfectly. No position on this
grid separates the first 54.

## Why does the cost grow so fast?

For heads on the first toss, add a quarter turn. For heads on
the second, add a sixteenth, then a sixty-fourth and so on.
Tails add nothing. Keep tossing forever, then report only the
bin. With 16 bins, at a position on the same grid, the possible
errors move the report forward by 0, 1, 4 or 5 bins.

Look at 7/16 of a lap. Here are the possible reports, numbering
the bins from 0 through 15.

| Count | Possible bins |
| ---: | --- |
| 1 | 7, 8, 11, **12** |
| 2 | 2, 3, 14, 15 |
| 3 | 5, 6, 9, 10 |
| 4 | 0, 1, **12**, 13 |

The first three counts fit. The fourth can look like the first.
Every choice of position has at least one conflict among these
four counts, even between the grid marks.

With 4,096 bins each count occupies at least 64 bins, exactly
the square root of 4,096. Each new base-four digit multiplies
the number of bins by four and doubles the number of possible
error patterns. Even off the grid each bin still has probability
at most one divided by the square root of the bin count. That
limits how many counts a camera can reliably distinguish.

The [proof](PLAN.md#one-position-that-works-at-every-count-in-the-range)
also gives a way to choose a position. Count how often a smaller
candidate could give the same report. Average this over the odd
grid marks. Some single mark limits the probability of a mistake
at **every** count to at most (N−1) divided by the square root
of the bin count. Together the bounds give the quadratic cost
for any fixed target between 0% and 100%, when using powers of
four for the bin count. The constants depend on the target.

## What if every reading must work?

At four, eight, sixteen or any larger power of two counts,
exactly N² bins would leave no space for overlap. We could fill
the bins if we could place every error pattern independently.
One fixed viewing point ties them all together. The
[tiling argument](PLAN.md#can-perfect-accuracy-fill-every-bin)
proves this prevents perfect filling for consecutive counts.
The best cost for perfect accuracy on growing lists remains
open in this study.

The table gives the largest number of counts we could separate
at a position on the grid of bin marks. Start each list at one.
The final column counts just the odd entries when the camera
must also recognize two.

| Bins | Consecutive counts | Odd counts | Odd counts if 2 also fits |
| ---: | ---: | ---: | ---: |
| 4 | 2 | 2 | 1 |
| 16 | 3 | 2 | 2 |
| 64 | 6 | 6 | 3 |
| 256 | 13 | 10 | 7 |
| 1,024 | 26 | 26 | 13 |
| 4,096 | 53 | 42 | 27 |

For the first four rows we also [checked every position](packing.csv)
between marks. With 256 bins, 103/1,600 of a lap separates the
first **13 odd counts**. The best grid position managed ten.
Only finitely many places need checking because each count's
set of possible bins changes only at known boundaries.

We checked whether ignoring outcomes of probability zero
lets more counts fit. The maxima stayed the same in all twelve
comparisons, though the earliest working position could change.
With four bins, look at 1/6 of a lap for counts one and three.
If all the coins come up heads, one turn can give bin 2, which
three turns can also give. That infinite run of heads has
probability zero. Moving to 1/4 of a lap removes even that tie.

## What else does the camera need?

The tests assume exact placement. With a known shift of one
third of a bin in the starting direction, each reading on a
grid camera stays at least one third of a bin from its edges.
With B bins and at most N turns, position error below 1/(3BN)
of a lap then leaves every bin unchanged. This sufficient
tolerance shrinks like 1/N³ when B grows like N².

Our [score comparison](tradeoffs.csv) chooses the odd grid
mark minimizing a sum of overlap probabilities. It makes no
claim to find the best accuracy among all choices. With a
precomputed table the search takes at most a constant times
B times N lookups. One reading still leaves the work of
choosing a position and identifying the counts that fit.

Run `python run.py 324` or
`python -B experiments/324-bins/check.py --details`.
The [driver](bins.py) uses the base-four digits to count
overlaps. The [checker](check.py) shifts sets of bins and
looks for collisions. All [5,460 grid positions](positions.csv),
45 score comparisons and 12 checks of unrestricted positions
agreed. All [planned predictions](PLAN.md#exact-tests-before-scoring)
passed.
