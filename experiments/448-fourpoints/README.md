# 448 · Three directions after reading the lengths

**Read the 400 lengths, then at
most three directions.** Under
steady turning with the length
budget of [445's example](../445-sparse/),
this recovers any count from
1 through 100. The earlier rule
allowed 14 directions. Here two
comparisons share a site.

The same three-direction guarantee
holds on larger rings with the
[stated error allowance](PLAN.md#read-lengths-first).
From 4,624 sites on, there is an
example where even two directions
chosen adaptively cannot guarantee
the prime label.

## Why two comparisons work

Take the length budget K=50π and
allow an error of **.0046875** in
the tip of each arrow. Its length
and direction both come from that
same perturbed arrow. We know the
positions exactly and assume exact
processing.

Suppose all 400 measured lengths
are one. The rule picks sites
0, 1 and 2. In this example the
uncertainty in each measured
angle change is at most .844°.

1. Compare 0 with 1. One extra
   turn in the count adds .9°
   to the predicted step. The
   possible counts span less than
   90° in this comparison, so
   we cannot miss a whole turn.
   At most two adjacent counts
   survive.
2. Compare 0 with 2. These two
   counts now predict changes
   **1.8° apart**. Their error
   intervals cannot overlap.

For a hand example, take three
turns starting at +.225° or four
starting at −.225°. Both allow
reports of 0° and 3.15° at the
first two sites. Moving a unit tip
by .225° takes less than .004
in distance. The next true angles
are 5.625° and 6.975°. The rule
separates the counts even if this
third direction also has an error.

The [saved steady example](arcs.csv)
at 400 sites has measured lengths
1/(1+400⁻⁵), very close to one.
With its smaller actual angle
errors, the first comparison alone
settled all 100 trials. At 4,624
sites it left up to seven candidates.
Comparing 0 with 7 settled them.

## A brighter peak can be a worse choice

For every site, look at its brightest
neighbor one or two steps away.
Call the **smaller** of the two
lengths the usable length. This
lets us bound the error in a short
comparison. Find a second comparison
from the same site. Its spacing
must be long enough to separate
adjacent counts and short enough
to keep the remaining counts within
half a turn. The [proof](PLAN.md#find-the-second-site-in-linear-work)
finds the sites in work proportional
to the number of lengths, before
reading any direction.

On the 6,400-site ring with a tall
peak and a broad arch, site 0 has
the greatest usable length, just
under 3.6. Yet **no other site**
passes both spacing tests with it.
Here the speed can vary by almost
half a turn per lap.

* The other bright sites at the
  peak are at most two steps away.
  Even twice 3.6 falls short of
  the required 7.5 for spacing
  times usable length.
* The broad arch begins over
  1,600 steps away. The upper
  spacing limit at site 0 is
  below 1,536 steps.

The first passing choice uses
the broad arch alone. Compare
**1,915 with 1,917** and **1,882
with 1,915**. All 1,600 test
counts were recovered. The failed
pair test at site 0 concerns this
particular rule.

## Could two directions always suffice?

Even on steady unit waves there
is a [sharp cutoff](PLAN.md#where-two-directions-fail).
For counts through N=M² on 4N
sites, the error in each arrow
must be strictly below sin(π/(2N))
for two grid directions to suffice.
The same cutoff applies if we ask
only for the prime label.

* At 400 sites, 20 spacings give
  the best margin for the count.
  Two more, **101 and 198** steps,
  also work at the best margin
  for the label. Only 1 and 100
  get too close and both are
  nonprime.
* At 4,624 sites, allow an error
  of 3/(64·34), about .001379.
  This exceeds even the threshold
  for the prime label at arbitrary
  positions. The adversary can give
  the same length everywhere and
  zero direction at the first
  position. Whatever position the
  rule requests next, two counts
  with opposite labels can agree
  there too. At K=πJ/8 on J sites
  with this error scaled as 3/(32√J),
  three directions suffice for the
  full class of steady waves with
  uneven lengths.

More generally the wave is one
frozen picture. True lengths are
positive with mean square one.
K bounds the root mean square rate
of length change around the ring.
The turning speed may differ from
the count by less than half a turn
per lap under the [adjusted error
bound](PLAN.md#read-lengths-first).
[Study 415](../415-lifts/) instead
puts the error directly on each
reported angle.

## Checks

The [driver](fourpoints.py) and
[independent check](check.py)
agreed on all seven [threshold
rows](costs.csv), 36 [site
selections](arcs.csv) and 27,455
count trials. All forecasts passed.
Use standard Python from the project
root.

```sh
python run.py 448
python -B experiments/448-fourpoints/check.py --details
```
