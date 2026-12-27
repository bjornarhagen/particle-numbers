# 140 · Why one memory loses the difference forever

**The cancellation in [137](../137-optimum/) comes from rearranging three
of the six gaps.** The same rearrangement works on infinitely many rings.
Each pair in this family has exactly one retention between zero and one at
which every cubic reading agrees. Reading backwards breaks the tie. So does
repeating the measurement with the retention squared.

We tested whether other explanations were necessary on rings up to 30 slots.
Across **584,031,922 comparisons**, only 22 pairs could still be tied after
the allotted time at any retention strictly between zero and one. Twenty
came from the rearrangement. The other two agree on every triple and
are invisible to both remedies.

## Try it on fifteen slots

Start with a mark at 0. Each gap counts the steps to the next mark, including
the last gap back to 0. We move the first gap past the next two.

| Ring | Gaps | Marks |
|---|---|---|
| X | 3, 1, 4, 1, 2, 4 | 0, 3, 4, 8, 9, 11 |
| Y | 1, 4, 3, 1, 2, 4 | 0, 1, 5, 8, 9, 11 |

At each slot read the current bit plus r times the previous bit and continue
backwards with weights r², r³ and so on. After t taps, cube the answer and
sum over the slots. The two rings give the same sums through six taps at
every r. With seven taps the difference X minus Y is

    6 r⁷ (1−r−r²+r⁴) = 6 r⁷ (1−r)(1−r²−r³).

The distinction disappears at the exact root r²+r³=1, about 0.754878.
The next reading also agrees. Even after many laps the distinction never
appears. Rounding r can destroy this exact equality.

## Where the cancellation comes from

Choose any positive integers a < b < c, put d=b+c−a, and use 3(b+c) slots.

    X    c a d a b d
    Y    a d c a b d

The fifteen-slot case has a,b,c = 1,2,3. Using 3,4,5 gives the example that
spoiled the earlier [tuning prediction](../135-margins/). In both cases
the gap rearrangement preserves the number of marked pairs at every
distance. A cubic observation can still see triples.

Combine three successive readings to cancel every term that misses either
end of the window. For a pair with equal distance counts this leaves only
triples using both ends. The middle mark contributes a power of r determined
by its distance from the last tap. In the first window that can distinguish
these rings, the difference in these middle contributions is

    r^a + r^(b+c) − r^b − r^(a+b) = r^a (1−r^(b−a)−r^b+r^d).

This occurs at t=a+b+c+1. Multiplying by the weight of the other end and
counting all six orders gives the raw difference. The crucial part is that
**the same last factor divides every other window's endpoint comparison**.
The [factor identity](PLAN.md#factor-all-the-triples-at-once) verifies this
for all the gap choices at once. It encodes the three distances of each
triple as exponents, then factors the result around the ring.
Beyond one lap, the same two arcs repeat between the endpoints. Grouping
the repeated taps reduces the comparison to earlier ones.

The equation 1−r^(b−a)−r^b+r^d=0 has just one root β in (0,1). Squaring
β gives a different retention there. Reversing direction instead replaces
the factor by 1−r^c−r^(c−a)+r^d, which is positive throughout (0,1).
Either remedy works by the same t. Relaxing b<c can remove the original
tie. With a=1 and b=c=2 the two rings are distinct yet the factor is
(1−r)(1−r²), positive on the whole interval.

## A limit involving the golden ratio

For these gaps **every exceptional retention is strictly above the reciprocal
of the golden ratio**. The equation forces

    1 = β^(b−a) + β^b − β^d < β + β².

To get close, choose a=1 and b=2. The equation becomes 1=β+β²−β^(c+1).
As c grows, β decreases and the last term tends to zero. The limiting
equation 1=β+β² gives (√5−1)/2. This explains why the constant appears.
The limit itself never causes an exact tie in this family.

| c | Slots | β to nine decimal places |
|---:|---:|---:|
| 3 | 15 | 0.754877666 |
| 7 | 27 | 0.628928692 |
| 13 | 45 | 0.618570851 |
| 21 | 69 | 0.618045286 |
| 137 | 417 | 0.618033989 |

The [brackets](limits.csv) also include the example of 137 before and
after doubling every gap. Doubling replaces β by √β, taking it from about
0.856675 to about 0.925567.

## Could we have missed a different kind of tie?

For every size n from 6 through 30 we used all six-mark patterns up to
rotation, keeping reflected patterns separate when distinct. We compared
the first K=floor(2n/3) readings, the width suggested by [word recovery](../129-recovery/).
The 99,055 patterns include rings with different pair counts. The test
covered **all real retentions** in (0,1) by working with integer polynomials.

| Slots | Ties at one retention | Ties at every retention | Ties remaining after either remedy |
|---:|---:|---:|---:|
| 12 | 0 | 1 | 1 |
| 15 | 1 | 0 | 0 |
| 18 | 1 | 0 | 0 |
| 21 | 3 | 0 | 0 |
| 24 | 3 | 1 | 1 |
| 27 | 6 | 0 | 0 |
| 30 | 6 | 0 | 0 |
| All other tested sizes | 0 | 0 | 0 |

Every surviving pair had equal pair counts and stayed tied permanently
at the retention in question. The two ties at all retentions are the
[structural ambiguity of 134](../134-six/) on 12 and 24 slots. Their
triple counts agree, so changing a linear filter before cubing cannot
help. A four-mark measurement can separate them.

The restriction to multiples of three follows for the gap construction.
The census leaves open whether another mechanism works outside this range
of sizes. The tests concern exact readings. They do not give a precision
guarantee or a rule for predicting winding.

## Reproduce the result

Run `python run.py 140` to regenerate the tables. Run
`python -B experiments/140-blind/check.py --details` for the independent
check. Both use only the Python standard library.

The [driver](blind.py) expands the identity with symbolic exponent vectors.
It groups rings that give the same sequence of polynomial coefficients so
far. When two groups differ it can exclude the whole comparison at once
if the differences have no common interior root. It computes the common
factor by integer division with scaling and counts distinct roots with
[Sturm's rule](https://www.tugraz.at/fileadmin/user_upload/Institute/ICG/Documents/courses/mf/MF_Rootfinding.pdf#page=7).
The [checker](check.py) verifies the symbolic identity by a substitution
that keeps the exponents distinct. It generates rings by gap lengths,
counts intersections of shifted masks, divides over the rationals and
counts roots by [Descartes' rule](https://www-i2.moves.rwth-aachen.de/i2/pdfs/1009.pdf#page=28)
with subdivision when needed.

* [sizes.csv](sizes.csv) counts unordered pairs of different rotation
  classes. Each pair counts once if **any** allowed retention produces
  a tie. The last two columns count pairs still tied in both runs.
* [pairs.csv](pairs.csv) lists the survivors by smallest rotated bit masks.
  Column `abc` gives the predicted gaps, `lags` records equality of all
  pair counts, and `g_k` and `g_all` give common polynomial factors in
  ascending powers of r, dropping powers of r and 1−r. The last four
  columns count distinct interior roots. A value of −1 means all r.
* [limits.csv](limits.csv) brackets each β strictly between p/q and
  (p+1)/q, with p in `lower` and q in `denominator`.
