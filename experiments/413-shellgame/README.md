# 413 · Is the three-dimensional shell empty?

**Three yes-or-no readings on average**
are enough in the limit. Even choosing
any point on the circle after each
answer cannot lower that limiting
average if we require certainty.

Choose one hidden count n uniformly
from 1 through a power of two. Picture
a sphere of squared radius n centered
at the origin. Does it contain a point
with integer coordinates **on its surface**?

* At 6 there is (1,1,2), since
  1²+1²+2²=6.
* At 7 there is no such point. Even
  the remainders of three squares
  after division by eight cannot add
  up to 7 modulo eight.
* At 28 the shell is empty too. To
  give a sum divisible by four all
  three coordinates would have to be
  even. Halving them would give a
  point on the shell at 7.

In fact [Legendre's theorem](PLAN.md#read-the-low-bits)
says the shell is empty exactly when
repeatedly dividing out factors of
four leaves a number ending in **111**
in binary.

## Ask from the right

The detector sees a steadily turning
wave with n turns and known start.
Choose a position in laps and a reference
direction. It gives a sign with mean
equal to the cosine of the angle from
the reference, at full visibility. When
they line up, plus is certain. Opposite
directions guarantee minus. Other
settings give random answers with
fresh randomness each time.

Start halfway around, using the initial
arrow for reference. Plus means even,
minus odd. Next look a quarter of the
way around. An even count points along
the initial line there, an odd one
across it. The first sign tells us how
to aim this second comparison. Continue
to the eighth, sixteenth and so on,
[reading one binary digit](../396-capacity/)
per sign from the right.

After two signs, here are the four
equally likely endings on a large range.

| Ending | What we know |
| --- | --- |
| 01 | Filled |
| 10 | Filled |
| 11 | One more sign settles it. Empty only at 111. |
| 00 | Divide by four and start again. |

So we pay two signs, another sign one
quarter of the time, and the cost of
starting again one quarter of the time.
In the limit the mean A solves
A=2+1/4+A/4, giving **three**. Near
the end we can sometimes stop even
sooner. For example, through 16 no
even count has an empty shell.

| Counts from 1 through | Empty | Fixed cap | Adaptive cap | Bit rule average |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 1 | 3 | 3 | 1.75 |
| 32 | 5 | 7 | 5 | 2.6875 |
| 512 | 85 | 19 | 11 | 2.9951 |
| 262,144 | 43,690 | 31 | 17 | 2.9999 |

Both caps are the least possible
worst cases for certainty. With fixed
settings we have to prepare for every
branch. With feedback we need only
one path. The [cost table](costs.csv)
gives the exact averages for the rule.

## Could partly random answers save time?

The [lower bound](PLAN.md#what-prevents-a-shortcut-on-average)
has two parts. First, a shell such
as 7 multiplied by a high power of
four has many filled neighbors. To
say empty with certainty, a path of
answers must be impossible on every
one of those neighbors. The proof
arranges nearby counts in a square,
with that empty count down the diagonal.
Each reading can at most double the
number of independent columns needed
to describe the path. Too few readings
cannot leave only the diagonal. A second
square of neighbors bounds how often
the test must still be running.

That alone gives a limiting cost of
at least two. The extra reading comes
from looking closely at early stops.
Skip a perfect parity test up front
and, on a large range, at most one
quarter of all cases can finish within
two readings. Start with perfect parity
and we can price the two branches
separately, including a smaller copy of
the same problem. Either way the limiting
cost is at least three. We leave the
exact best average at finite sizes open
for arbitrary positions.

## Try two readings and allow errors

Through 32 the empty shells are **7, 15,
23, 28 and 31**. If we read two low bits
and then must decide, always guessing
filled is as good as we can do with
those bits. That misses 5/32.

Now look at 1/4 and 3/8 of a lap.
At both places aim where a wave of
seven turns would point. Say empty
only on two pluses.

* Every odd empty count gives two
  pluses. At 28 the chance is about
  42.7%.
* Overall the chance of two pluses
  is exactly 1/4. So this outcome
  favors empty, and guessing empty
  here cuts the error from 15.625%
  to **about 12.96%**.

We optimized over [fifteen settings](PLAN.md#could-a-surprise-be-hiding-in-the-random-answers)
on this range. Fixed settings and
feedback gave the same best errors
for every tested budget.

| Readings | Full visibility | Half visibility |
| ---: | ---: | ---: |
| 0 or 1 | 5/32 | 5/32 |
| 2 | (18−√2)/128 | 5/32 |
| 3 | 1/32 | 5/32 |
| 4 | 1/32 | 593/4096 |

On this menu the best mean for
certainty with at most five signs
was 43/16 at full visibility. At
half visibility, every setting halves
the mean sign. Both signs are always
possible. No finite sequence of answers
then guarantees the label.

At any fixed positive visibility we
can still get the error below any
positive target with a reading budget
independent of the size of the range.
For large enough ranges, [the cost](PLAN.md#how-small-can-the-error-be-at-a-fixed-cap)
grows in proportion to the number of
digits of accuracy requested, up to
constant factors. The optimal constant
remains open.

## Reproduce

Run `python run.py 413` for a new
calculation, or verify the saved files
with `python -B experiments/413-shellgame/check.py --details`.
The [driver](shellgame.py) follows the
bit rule and multiplies probabilities
at each count. The [checker](check.py)
enumerates sums of three squares through
262,144 and expands the products before
summing over counts. Both use standard
Python with exact comparisons. They
agreed on 16 range tests and ten
[menu tests](errors.csv). All forecasts
passed. The limiting statements need
separate proof review.
