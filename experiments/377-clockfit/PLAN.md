# 377 · How special was the perfect movie frame?

[371](../371-frames/) found one frame that
separated 23 primes from seven composites
with eleven bins. We tried 9,801 settings
in that search. How often could a search
that large fit a shuffled set of labels?
How much error can that one frame tolerate?
Does its rule travel to larger counts?

## Recover the frame

Use the [lists and finite clock of 371](../371-frames/PLAN.md#instruments-and-predictions).
For each N cross out the multiples of primes
through z=⌊√(10 log₂ N)⌋ in [N,2N). Keep
the P primes and C surviving composites.
Give each class weight 1/2, spread evenly
over its members. Use the balanced score

    (C·correct primes + P·correct composites)/(2PC).

Train on N=128 only. Use all nine menus with
R=1,128,128⁴ in order, each with whole waits
w=0,128,128² in order. Try all 1,089 choices
of integers a,b from 0 through 32 for each
menu. At position x in laps and time t in
scaled cycles, use bins numbered 0 through 10,
including the lower edge and excluding the upper.

    x=a/33,        t=w+b/33,
    ν=2R(√(R²+n²)−R),        θ=nx−tν,
    k=floor(11θ) modulo 11.

Call a bin prime if its prime count times C
is at least its composite count times P. This
includes ties and empty bins. Store decisions
in a mask with bit k set for composite. Recover
the unique perfect setting and freeze its a,b
and decisions before testing other counts.
We know from [the earlier scores](../371-frames/radius.csv)
that its radius and whole wait both equal 128.

## Count every relabeling

Keep the 30 training counts and choose seven
of them to call composite. Give each of the
2,035,800 choices equal weight. For each
labeling count how many settings can fit it
perfectly when allowed to learn the decisions.
Count a setting just once for a given labeling
even when it leaves bins vacant. Different
settings that group the counts identically
each count once. Use these counts both within
each menu and for the full search.

A perfect assignment must give the same label
to all members of each occupied bin. Conversely
any union of occupied bins with seven members
gives such an assignment. The driver builds
unions of size at most seven one bin at a time,
using a bit for each training example. The
checker splits the occupied groups in two,
enumerates all subsets of each half, and joins
halves with sizes summing to seven. Use the
sorted counts to assign bit positions.

Count how many labelings can be fitted at all,
and how many by exactly one setting. Dividing
the first count by 2,035,800 gives the exact
probability that a search finds some perfect
fit under this uniform relabeling rule. No
independence among settings is assumed. This
is a reference for the search size. Real prime
labels are fixed, and this calculation does
not account for choosing which study to run.

## How close was the nearest edge?

At the unique perfect frame let j=floor(11θ)
before taking the remainder. In turns define

    Δ(n)=min(θ−j/11,(j+1)/11−θ).

Hold the radius fixed. Change one quantity at
a time and compute the following three radii
over the training examples.

| Error | Radius | Unit |
| --- | --- | --- |
| Added angle | min Δ(n) | turns |
| Position | min Δ(n)/n | laps |
| Time | min Δ(n)/ν | scaled cycles |

An absolute error strictly smaller than the
corresponding radius preserves every bin.
An error just larger in the adverse direction
can move at least one count out of its bin.
A positive timing error reduces θ. On reaching
an upper edge the bin changes immediately. On
reaching a lower edge the change needs a further
step. A new bin may still give the same answer.
The radii concern the bin assignments alone.

Report a limiting example, preferring the
least count n and then the lower edge in ties.
For exact comparisons write D=R²+n². All three
quantities per count have form A+B√D with
rational A,B since

    1/ν=(√D+R)/(2Rn²).

The driver compares expressions by moving one
radical to the other side and checking signs
before squaring. This leaves a comparison with
one radical, handled the same way. The checker
brackets the square roots and uses the positive
rates to divide the distance intervals. Tighten
until the limiting count, edge and rounding
are certain. If needed test equality directly
by squaring with signs. Store the largest
integer multiple of 10⁻¹⁵ no greater than the
radius and the least multiple no smaller.
Compare the position radius with the optimized
launch tolerance [1/125686 lap in 368](../368-transfer/fit.csv).
We keep the actual frame, with no adjustment
to improve its tolerance.

## Freeze or scale the clock

Take N=256,512,1024,2048,4096,8192,16384
in that order. At each N evaluate the same
a,b and decisions with the following choices
of radius and whole wait, in order.

| Rule | R | w |
| --- | ---: | ---: |
| Fixed | 128 | 128 |
| Change wait | 128 | N |
| Change radius | N | 128 |
| Change both | N | N |

Only the first leaves the whole physical
instrument fixed. The others use N to adjust
one or both settings, with the same scaled
time convention as in 371. None sees later
examples to adjust its rule.

As a fifth comparison use the [compromise
grid of 374](../374-frontier/tradeoffs.csv).
Take floor(11 n·927/4378 + 76/199) modulo
eleven with mask 604. It used **both** N=128
and N=256 to choose its settings. Its N=256
score is a training control. All later ranges
are outside its training. Some lists have
appeared in earlier experiments. Holding them
out of these fits does not make the scores
independent random samples.

## Evidence and checks before scoring

Use standard Python integers and fractions.
No pilots or input tables. The driver crosses
out multiples and uses integer square roots
as in [371](../371-frames/PLAN.md#independent-calculations-and-costs).
The checker tests each classroom label, scores
by subtracting the weighted errors from one,
and bisects to bracket √D with at least 128
fractional bits. Tighten to resolve floors,
using exact squares for integer roots. For
b=0,w=0 use the exact launch angle. The checker
can also confirm each floor by squaring its
two defining inequalities with sign checks.

There are fewer than 300,000 training bin
calculations and fewer than 131,000 further
movie bins even before screening the new
ranges. Each setting has at most 2¹¹ subsets.
Counts of settings need at most 2,035,800
entries per menu. Accumulate one menu and the
running total at a time. Aim for seconds to
tens of seconds per calculation on one CPU.

* In `selection.csv` store ten rows, one per
  menu in order and last the full search
  using R=w=−1 as a marker. Save R,w, number
  of settings, best true score and number of
  winning settings, total labelings, number
  fittable, fraction fittable, number fitted
  exactly once, maximum multiplicity, and sum
  of multiplicities over all labelings.
* In `margins.csv` store three rows in the
  order of the error table above, numbered
  0,1,2. Save error index, a,b, mask, number
  of occupied bins, limiting count, bin,
  edge (0 lower, 1 upper), and the two integer
  bounds in units of 10⁻¹⁵.
* In `transfer.csv` store 35 rows by N then
  rule numbered 0 through 4 as above. Save
  N,z,P,C, rule, whether the range was used
  to fit that rule (1 yes, 0 no), correct
  counts of primes and composites, score,
  first wrong n in increasing order, its bin
  and true label (1 prime, 0 composite). For
  a perfect score write −1 in the last three
  fields.

Compare every field, order and row count.
Use reduced fractions and require all counts
and scores in range. Require the known training
sizes, scores and winner counts of all nine
menus in 371, including a single perfect
setting overall. Check the full multiplicity
sum equals the sum from the menus and fittable
counts agree for the three identical large
radius partitions. Check the chosen decisions
on all training examples. Require the launch
compromise to score 19/23 and 1069/1290 on
its two training lists. At N=256,1024,8192
require the scaled R=w=N score within the
corresponding optimum in 371.

### Predictions

* For the R=w=128 menu predict the fraction
  fittable below 1/20. For the full search
  predict a fraction above that menu's but
  below [206518/2035800 in 368](../368-transfer/fit.csv).
  In both searches predict more than half
  the fittable labelings fit exactly once.
* Predict all eleven bins occupied in the
  perfect frame. Predict the angle radius
  below 1/100 turn, the position radius below
  1/125686 lap and the time radius below
  1/10000000 scaled cycle.
* For each of the four movie rules on each
  new range predict a score strictly between
  1/3 and 2/3. At each N predict changing both
  settings beats keeping both fixed. Starting
  at N=512 predict the compromise grid scores
  below 2/3 and beats the fixed movie at each N.

Keep every miss including equality in a strict
forecast. A disagreement or uncertain comparison
leaves the affected result open. In the guide
give the actual settings, bins of the seven
training composites and a concrete error on
a later list if one occurs.
