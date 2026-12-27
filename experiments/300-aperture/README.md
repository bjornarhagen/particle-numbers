# 300 · Can a whole camera do better than a few points?

**A fixed camera can see odd or even. A camera with detail on
ever smaller scales can even recognize powers of three. Neither
can guarantee prime or composite for every number in this model.**

The input is a circle of equal arrows turning at a steady rate.
The number n is how many turns they make per lap. Keep the camera,
gain and error allowance fixed as n changes.

## Compare first or blur first?

Overlay the wave and a copy rotated halfway round. If the number
is even the arrows agree everywhere. If it is odd they point in
opposite directions. An average of those comparisons preserves
the full signal.

Now blur the arrows before comparing. One pixel may cover several
full turns. The arrows cancel and the signal can disappear. In
[five checks](pixels.csv) we gave the final comparison an error
allowance of 1/16 on a scale from −1 to 1. The blur used the
[smooth weight in the plan](PLAN.md#exact-tests-before-scoring).
Larger q means a narrower central spot.

| q | Counts tested from 1 | Guaranteed after comparing first | Guaranteed after blurring first |
| ---: | ---: | ---: | ---: |
| 4 | 8 | 8 | 2 |
| 16 | 32 | 32 | 11 |
| 64 | 128 | 128 | 47 |

At q=16, counts 12 and 13 can both give zero. The signal for
12 is exactly at the error limit.

## A fixed rule with ever finer detail

Start with a smooth pattern of sensitivity, one plus a cosine.
Multiply by a copy with three times as many ripples, then one
with nine times as many, and continue. This is a
[Riesz product](https://aif.centre-mersenne.org/articles/10.5802/aif.557/).
Average the arrows using this weight and measure the length.

The factors select frequencies. Each can add its ripple count,
subtract it, or contribute zero. Using a frequency costs a factor
of one half. Each sum is unique. For example, 9 needs one term,
4 needs 3+1 and 7 needs 9−3+1. Their readings are 1/2, 1/4 and
1/8 respectively.

With infinitely many scales the reading is **1/2 for powers of
three**, including one, and at most 1/4 for every other positive
count. A threshold of 3/8 works with any error strictly below 1/8.
The limiting weight concentrates on a set of zero arc length,
without putting a positive amount at any one point.

Every [finite version](sparse.csv) missed the next power. At nine
scales the highest frequency in the weight was 9,841, and the
last power detected was 6,561. The next, 19,683, gave zero.
The planned blur lowered the top response to exactly 3/8, turning
off one more light. A common shift by 1/13,122 of a lap reversed
the top arrow. Reading its length handles this shift. It cannot
restore detail lost to blur.

We supplied the factor three at every step. If n is already
available, repeated division by three checks the same property
without preparing fine patterns or averaging a whole wave.

## What rules out a universal prime light?

Take finitely many readings. Each can mix arrows from different
positions and average the result over the ring with a fixed
weight. Give each reading a fixed positive error allowance.
The [precise model and proof](PLAN.md) also cover continuous
processing and a fixed maximum number of choices based on
earlier noisy reports.

* For point readings plus ordinary integrable weights on the
  combined positions, any guaranteed answer eventually repeats
  in a cycle. With only such ordinary weights, it eventually
  becomes constant. Combining opposite points uses a fixed
  offset even when we average around the ring.
* With arbitrary finite weights the answer still follows a
  cycle except for a sparse set. **The only possible exceptions
  have zero density both among all numbers and among primes.**
  In each group the fraction of exceptions up to a cutoff
  tends to zero as the cutoff grows. The powers of three show
  that infinitely many exceptions are possible.

A prime detector would have to mark at least one prime p
correctly in the repeating part. If the cycle length were h,
the same part would mark p(1+h), p(1+2h), p(1+3h) and so on.
All are composite. They occupy a fixed positive fraction of
all numbers, too many for the exceptions to repair.

The proof uses [the distribution of prime multiples of an
irrational angle](https://arxiv.org/abs/1702.07365).
[The prepared prime picture](../292-chords/) changes the
pattern and scales with n. [The square detector](../297-square/)
specifies a maximum count when preparing the reference.
Neither supplies one fixed camera for unbounded inputs.

All planned checks passed. Run `python run.py 300` and
`python -B experiments/300-aperture/check.py --details`.
The [driver](aperture.py) expands the products and the
[checker](check.py) independently reads signed digits.
