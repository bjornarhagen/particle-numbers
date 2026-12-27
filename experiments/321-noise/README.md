# 321 · Can one noisy angle still reveal the entire count?

**Yes. In one example the error can be as large as a third of
a turn, yet a single reading gives the count.** Each individual
error value has probability zero. The trick uses gaps in the
possible errors at every scale and a camera that reports the
noisy angle exactly.

Round each report to a fixed number of angle bins and the advantage
in the [screened prime test](../318-screen/) tends to zero as
the counts grow. Adding even a tiny independent uniform error
of fixed positive width has the same effect.

## An error made of coin tosses

Look at a steady winding from a known starting direction. At a
fraction x of a lap the arrow has turned nx times. Add a quarter
turn for heads on the first toss and nothing for tails. Add a
sixteenth for heads on the second toss, a sixty-fourth on the
third, and continue. Wrap the result around the circle.

After the first toss the eventual error lies in one of two
intervals, from 0 to 1/12 turn or from 1/4 to 1/3. Each interval
splits again. With each further toss the total length still
possible halves. The set left after infinitely many tosses has
length zero.

Each candidate count shifts that set around the circle.
We give [one explicit position](PLAN.md#an-explicit-position-and-an-error-with-no-atoms)
where these shifted sets are disjoint. In base four its first
nine digits after the point are **200100002**. Continue with
alternating 1 and 2 at places 16, 25, 36 and so on, with zeros
in between.

Why does this work? Multiply any possible error by four and
discard the whole turns. That just drops the first toss. Repeat
as often as you like. Two possible errors still differ by at
most a third of a turn. For any two counts, the chosen position
lets us shift the digits of their predicted angle difference
until it is close to half a turn. The long stretches of zeros
isolate the digit that makes the difference. The errors cannot
bridge that gap.

The ideal detector asks which predicted angle leaves a possible
error. This can require inspecting infinitely many digits.
Computing the prime label from a known count is a separate step.

## A finite camera we could check

Keep just the first nine base-four digits **of the position**.
The camera now repeats after 131,072 counts. Separately, vary
how many digits of the **reported angle** we keep. Use all
primes and all composites that pass the checks for 2, 3, 5 and 7.
Pick a group with a fair coin, then pick a count uniformly in it.

| Angle bins | Best accuracy from 64 to 127 | Best accuracy from 256 to 511 |
| ---: | ---: | ---: |
| 1 | 50% | 50% |
| 16,384 | 99.76% | 96.06% |
| 65,536 | 100% | 100% |
| 262,144 | 100% | 100% |

The first range contains 13 primes and one surviving composite,
121. The second contains 43 primes and 15 surviving composites.
With 16,384 bins, 101 and 121 can give the same report. So can
269 and 289. The [full comparison](resolution.csv) shows that
65,536 bins separate every tested pair from opposite groups.

## When does extra jitter cause the first mistake?

Add a fresh random shift uniform from zero to a chosen width.
In **both ranges** an exact angle gives 100% accuracy through
a width of **1/98,304 turn**. Every greater width forces some
mistakes.

For 109 and 121, two allowed nine-digit error patterns bring
the readings within three fine bins of each other, using
262,144 bins per turn. The remaining tosses can close another
third of a bin. That leaves 2⅔ bins. The [proof](PLAN.md#how-much-extra-jitter-causes-the-first-mistake)
checks that no pair gets closer. At equality the ranges just
touch at endpoints of probability zero. Above it the reports
overlap on an interval. The same happens for 277 and 289.

At a quarter turn of added jitter the best accuracy stayed
above 60% in the shorter range and fell below 54% in the wider
one. The [jitter table](jitter.csv) bounds the accuracy of the
exact angle from both sides. Its lower bound uses the actual
binned reports. The upper bound gives the observer access to an
intermediate index before the last random shift. The columns
show total variation TV. Convert either bound to balanced
accuracy by taking (1+TV)/2.

## What if only some readings give away the count?

Suppose a fraction s of errors come from a set of zero length.
The remaining errors have an ordinary probability density.
The camera gives no hint about which kind occurred.

With exact reports, almost every fixed position lets a detector
recognize the first kind and read the count with probability one.
The ordinary errors almost surely miss the whole collection of
shifted sets. A [separate argument](PLAN.md#can-failed-attempts-themselves-carry-information)
limits what the observer can learn while waiting, even when the
decision to continue depends on earlier reports.

For a maximum of m looks and a mean budget K on every input,
the largest chance of getting at least one such reading is

    h = min(1−(1−s)^m, s K).

**The best accuracy guaranteed across all counts is (1+h)/2.**
That is also the sharp limiting bound for the screened prime
test with a fixed instrument. The observer can choose where
to look next. Errors must be independent across readings and
independent of the count and the observer's private seed.

For example, if half the readings reveal the count, the chance
of four misses is 1/16. Stop on the first hit and guess fairly
after four misses. That gives **31/32 accuracy** with a mean
of 15/8 readings. Remove the maximum and waiting until the first
hit gives certainty with just two readings on average. Some
trials can take arbitrarily long.

## Checks

All 40 [budget cases](budgets.csv), 20 angle resolutions, 18
jitter comparisons and four witness pairs passed the
[planned checks](PLAN.md#tests-before-scoring), including both
quarter-turn guesses. The [driver](noise.py) uses circular
running sums. The [checker](check.py) adds signed intervals and
verifies the minimum gap directly. Both use exact arithmetic.
Run `python run.py 321` or
`python -B experiments/321-noise/check.py --details`.
