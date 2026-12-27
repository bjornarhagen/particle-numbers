# 396 · How many binary answers reveal the count?

**For N=2¹⁰⁰ at full visibility,
100 adaptive signs give certainty.** Fixed
settings need 2¹⁰⁰−1 signs for certainty.
Allow a vanishing chance of error and the
fixed cost becomes about 2.26 signs per
unknown bit in the large-count limit.

## Which experiment?

Keep one pure count n in [N,2N). At
position x laps and reference t turns,
the probability of a plus sign is

    [1+v cos(2π(nx−t))]/2.

Each reading uses fresh randomness, with
visibility 0<v≤1. Choose all settings in
advance or use previous signs to set the
next one. Count signs with a hard cap,
allowing independent randomness, exact
settings and unrestricted computation.

Here the usual goal is **recovering n**.
[390](../390-projections/) asks for just
one label with some chance of error.
The certainty argument here also works
for labels, as described below.

## Certainty

Take v=1. Suppose n is one of 4, 5, 6,
7. Start at x=1/2, t=0. Plus means even
and minus means odd. Then use x=1/4.

* For an even count use t=0. Plus means
  4 and minus means 6.
* For an odd count use t=1/4. Plus means
  5 and minus means 7.

Two adaptive signs suffice. Without
feedback, read both second settings as
well as the parity. Three signs are
necessary, even allowing other positions.

In general split the possible counts by
binary digits starting at the low end.
Every branching group needs a separate
setting for fixed recovery. A reading can
force opposite signs only for pairs across
one such split. There are M−1 splits for
M distinct possibilities. Feedback lets
us follow just one path.

For arbitrary labels, stop as soon as a
group has a single label. Count only the
remaining splits with two nonempty children.
The [exact fixed cost](PLAN.md#certainty-for-any-labels)
is their total, and the adaptive cost is the
most on any one path. Thus certainty depends
on how the labels are distributed in this
tree. At v<1 every finite sign sequence
remains possible for every count. Distinct
labels then preclude certainty.

## What if a small error is acceptable?

For a uniform count, or any prior with
largest mass O((log N)^A/N) for fixed A,
the [threshold proof](PLAN.md#vanishing-error)
gives the following scales. They apply to
uniform primes, uniform screened composites
and their balanced mixture as well. Here
all costs are in signs and log means the
natural logarithm.

| Visibility | Fixed threshold at 100 unknown bits | Adaptive lower threshold |
| ---: | ---: | ---: |
| 1 | 226 | 100 |
| 3/4 | 453 | 220 |
| 1/2 | 1,073 | 530 |
| 1/4 | 4,402 | 2,195 |

These [numbers](rates.csv) evaluate the
leading scales at N=2¹⁰⁰, rounded up.
For fixed settings, as N grows, any fixed
percentage above the scale gives success
tending to one and any fixed percentage
below gives success tending to zero. The
numbers alone give no finite guarantee.
At reduced visibility the exact adaptive
threshold remains open.

One fixed construction draws each position
and reference independently on a grid with
at least N marks. It guesses the count with
the highest likelihood for the signs. Its
guarantee holds for each true count, averaging
over settings and signs. Direct comparison
uses N products, one factor per sign.

The upper bound on success must also handle
repeated positions. For example, at full
visibility, asking for parity many times
keeps giving a definite answer, but one
bit predicts them all. The [proof](PLAN.md#separate-the-fixed-positions-into-blocks)
finds a short hint predicting a whole group
of related readings. The rest contribute
at most the average information per sign
over one full phase circle, up to a
vanishing allowance on most counts.

## Why the fourth answer can be worthless

For eight equally likely counts 8 through
15, use the eight-mark menu for both
settings. The [exact scores](counts.csv)
give these percentages.

| Visibility | Signs | Fixed | Adaptive |
| ---: | ---: | ---: | ---: |
| 1 | 3 | 68.44% | 100% |
| 1 | 4 | 86.43% | 100% |
| 1/2 | 3 | 33.10% | 42.19% |
| 1/2 | 4 | 38.27% | 42.19% |

The last two adaptive scores both equal
27/64. With four counts at half visibility,
two and three adaptive signs both give
9/16. This prompted a **further deduction
after scoring**. Even with arbitrary real
settings the extra sign cannot help on
any uniform full interval of size N=2^m
when going from m signs to m+1.

Write p=(1+v)/2. Adaptive digit reading
already gives p^m at m signs by following
the correct path. Fix any strategy and
seed. At each node, given n, either sign's
probability lies between 1−p and p. We can
mix the two endpoint probabilities for plus,
choosing independently at every node before
starting. In each resulting tree of depth d,
one path always takes the likelier answer
and has probability p^d. Every other path
has probability at most p^(d−1)(1−p).

If b leaves guess n, their total mass is
therefore at most

    p^d + (b−1)p^(d−1)(1−p).

This also holds at b=0 and survives mixing.
At d=m+1 the average of b over n equals
two, so average success is at most p^m.
Ignoring the extra answer attains the bound.

## Reproduce the checks

Run `python run.py 396` and
`python -B experiments/396-capacity/check.py --details`.
The [driver](capacity.py) uses the rate
formulas and optimizes over likelihood
vectors. The [checker](check.py) uses an
independent series for each rate and builds
a table over signed settings with repetition.
The probabilities use exact coefficients of
1 and √2. All 160 checks passed. The
general thresholds and the extra-sign
argument require separate proof review.
