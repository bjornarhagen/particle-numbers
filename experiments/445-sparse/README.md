# 445 · Choose directions from lengths

**Read 400 lengths, then at most
14 directions.** That is enough
to recover a count from 1 through
100 under the same error guarantee
as [442](../442-halfstep/). We
can choose every direction before
seeing the first one.

The lengths matter. In one class
of waves, fixing the direction
positions before seeing any lengths
takes at least **51 directions**,
even with every length supplied
later.

## Seven pairs on a 400-site ring

Each arrow is a reading of the
same frozen wave. Its length says
how bright that part of the wave
is. A given error can change the
direction of a dim arrow more
than that of a bright one.

Here is one [measured selection](pairs.csv).
Number the sites from 0 to 399
around the ring. A broad bright
part peaks near site 31.

| Largest separation allowed in steps | First site | Second site |
| ---: | ---: | ---: |
| 2 | 30 | 32 |
| 4 | 29 | 33 |
| 8 | 27 | 35 |
| 16 | 23 | 39 |
| 33 | 14 | 47 |
| 66 | 399 | 64 |
| 200 | 367 | 96 |

The last two pairs cross site zero.
Longer steps give more separation
between similar counts. If we
start with a long step, though,
we might miss whole turns between
the two sites.

1. Start with the short pair.
   Compare its angle change to
   what the candidate counts
   predict. Allow for speed changes
   and measurement errors. Keep
   the interval of possible counts.
2. Each pair cuts the width of
   the remaining interval at least
   in half. This lets the next
   comparison use a longer step.
   After seven comparisons the
   width is zero.

The first pair alone settled each
of the 100 example counts on this
profile. The seven pairs cover the
worst case. On a flat wave with
1,600 sites and 400 possible counts,
the first comparison left **799**
possibilities summed over 400
trials. The second comparison
settled every one.

## How we pick the pairs

Score a pair by its separation
times the smaller measured length.
Compare the brightest sites from
neighboring blocks, first taking
blocks of one site, then two,
then four. At each size use the
next 33 blocks around the ring.
For each separation limit take
the highest score from this list.

On 400 sites this uses 23,100
pair visits, counting repeats,
and only lengths and indices at
this stage. The last pair above
scored about 90% of the best
among all 79,800 pairs. The
[proof](PLAN.md#why-a-useful-pair-must-be-on-the-list)
shows why the available scores
suffice. For larger grids the work
grows in proportion to the grid
size.

On the [narrower test waves](bands.csv)
we reused sites. In one case 393
of the measured arrows were zero.
The pairs were 398 to 0 and 397
to 1, with the second pair used
six times. Only four directions
were needed for that list.

## Which waves are covered?

Speed can vary from the true count
by up to half a turn per lap of
position. The true lengths are
positive, their mean square around
the ring is one, and K bounds how
fast they change in root mean square.
Each arrow has one absolute error
allowance. The measured length and
direction come from that same
perturbed arrow. We assume exact
positions and later arithmetic.

The [safe allowance](PLAN.md#measurements-and-predictions)
depends on K, the speed variation
and the number of sites. At
exactly half a turn we use a
[long bright stretch](PLAN.md#use-a-long-bright-run-when-possible).
Read the changes to sites one,
two, four steps away and so on
up to a quarter lap. Each change
predicts how many whole turns
to add back into the next one.
We can then read the whole stretch
in at most four parts. In the
400-site test with a bright run
of 350 steps we used 12 directions.

With steady turning and K=50π,
even an allowance of .00046 can
defeat **any** 50 positions chosen
before looking at lengths. They
leave a gap at least eight steps
wide. Hide the bright part of a
wave there. Three turns and four
can give the same lengths everywhere
and the same measured directions
outside the gap. Even the prime
question then has no certain answer.
Reading the lengths first tells us
where to look.

## Checks

The [driver](sparse.py) and
[independent checker](check.py)
agreed on all 6,139 inputs, 124
pair choices and 28 summaries.
All forecasts passed. Use standard
Python from the project root.

```sh
python run.py 445
python -B experiments/445-sparse/check.py --details
```
