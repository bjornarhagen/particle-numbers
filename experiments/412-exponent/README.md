# 412 · Two running totals beat every fixed schedule

**Responding to the answers saves at least
6% of the readings** in the leading cost
of reaching very small error. The comparison
is against the best possible schedule set
in advance. It says nothing about which
test wins at a particular finite budget.

The task from [407](../407-blind/) is
telling +1 turn from −1 turn. One unknown
angle error, uniform over a full circle,
stays the same throughout. There are no
fresh angle errors. We count binary
readings and allow exact settings and
unlimited processing. We have no claim
that two counters are the best possible
use of feedback.

## Try the rule

Picture a hidden arrow. Choose two headings,
one for each possible sign of the turn.
The true sign selects one. A reading gives
a fresh +1 or −1 answer with mean equal
to the cosine of the angle between that
heading and the arrow. See [404](../404-four/)
for the rotation and reference settings.

Take headings equally spaced around a
circle. Use each ordered pair for one
group of readings. For instance, with
1,000 readings use ten headings and ten
readings for each of the 100 pairs. At
the start of each group set S=T=0.

* If S is at least as close to zero as
  T, use both headings as given and add
  the answer to S.
* Otherwise, reverse only the heading
  for −1 and add the answer to T.

For example, let the pair be east and
north. Here is one possible start.

| Headings used | Answer | S after | T after |
| --- | ---: | ---: | ---: |
| East, north | +1 | 1 | 0 |
| East, south | +1 | 1 | 1 |
| East, north | −1 | 0 | 1 |
| East, north | −1 | −1 | 1 |

Keep all the answers. At the end choose
the sign under which this full sequence
was more likely, averaging over the
unknown direction. With n readings,
n+1 equally spaced directions suffice
for this average [exactly](PLAN.md#replace-two-mixtures-by-their-hardest-pair).
The counters choose settings only.

Why keep returning to the smaller total?
For +1 both columns of answers come from
the same heading. For −1 they come from
opposite headings. A large total in just
one column can fit either story. Under
the rule, the first time one total reaches
a magnitude of ten, the other must already
have reached at least nine. The [proof](PLAN.md#what-the-two-counters-do)
uses this fact at every possible peak.

## How large is the saving?

Measure the rate by the natural log of
the reciprocal error divided by n. For
instance, a limiting rate of 0.30 means
the leading term in the log of the
reciprocal error is 0.30 n. For the
two named schedules take the number of
headings to be the cube root of n rounded
down, with as many equal repetitions per
pair as fit. Ignore any remainder.

| Schedule | Limiting rate |
| --- | ---: |
| Repeat each pair unchanged | 0.266780699 to 0.267037625 |
| Best fixed schedule | At most 0.281175602 |
| Two counters | 0.299665735 to 0.300175040 |

For small target error ε, the leading
number of readings is log(1/ε) divided
by the rate. Even giving fixed schedules
their upper bound and the counters their
lower bound, the ratio of the costs is
at most 0.281175602/0.299665735, below
0.94. This uses equal chances for the
two signs. A fair random exchange of
the roles of the signs gives the same
guarantee for either true sign.

The comparison with **all** fixed
schedules comes from imagining two
hidden angles, one under each sign.
Give the test the most confusing pair.
The error with uniform hidden angle is
within a factor n+1 of this pair's error
in either direction. That factor drops
out of the limiting rate. Bounding the
rate for the hardest pair by an average
gives the [fixed ceiling](PLAN.md#a-ceiling-for-every-fixed-schedule).
The argument includes settings where one
answer is certain.

## Checks

Even the coarsest [calculation](bounds.csv)
at eight steps per unit separated the
rates. It put every fixed rate below
0.290 and the counter rate above 0.294.
The table above uses 64 steps per unit.
The stored bounds are in billionths.

The [single-group check](cycles.csv)
compares the counters with a fixed
half-and-half assignment. It measures
overlap between the two answer laws at
one pair of angles. A smaller overlap
helps the error bound. At four readings
the ratio of overlaps was 325/289 when
both headings gave a mean of 15/17 before
reversal, and 25/34 when the second gave
−15/17. By sixteen readings both ratios
were below one. These ratios alone do
not give the actual errors.

Run `python run.py 412` to regenerate
the tables in a fresh folder. To check
the saved results, run
`python -B experiments/412-exponent/check.py --details`.
The [driver](exponent.py) tracks counts
of paths. The [checker](check.py) lists
every answer sequence and uses a separate
series and search method for the rate
bounds. Both agreed on four rate rows and
48 single-group rows. All forecasts passed.
The [limiting proof](PLAN.md) requires
separate mathematical review.
