# 504 · Six field samples can read a positive count

**Two samples at each of three equally spaced
sites suffice**, given a known upper bound on
the count and the precision below. If zero is
allowed, four sites suffice. This holds for
all [457's allowed smooth ripples](../457-nodes/).
There is no need to know the ripple period.

The measurement uses both the length and
direction of the local wave. A brightness
snapshot by itself loses direction.

## How the probe moves

Choose a ceiling N at least 10,000 and take
h=1/N. In the last h units of time before
time .1, move forward by distance h. The speed
is exactly the wave speed. Sample at both ends.
At each sample time t correct the measured
complex field by multiplying by exp(t/4).
Measure the distance between the two corrected
arrows' tips and divide by h. This gives one
scalar per site. Phase must be consistent within
each pair. No comparison of phase across sites
is needed.

[499](../499-array/) used the instantaneous
speed of this moving observation. Here the tips
follow a curved path. The distance between the
endpoints can be shorter than the arc. To recover
the local slope q use 499's calibration multiplied
by **sin(qh)/(qh)**, with value one for this factor
at q=0. Then average the slopes and use 499's
rounding rule. The [proof](PLAN.md) bounds the
remaining error on the full nonlinear wave.

At N=10,000 a pure 10,000-turn launch can give
a length per unit time of 3894.183506495 at
every site. The original derivative calibration
would return **9,735**. Including the correction
returns **10,000**. As N grows with n=N, the
limiting uncorrected ratio is sin(.4)/.4,
about .97355.

## What precision costs

A common shift of both sample positions in a
pair by up to .01 distance units is allowed.
Placing the two endpoints relative to each other
and the launch clock is more demanding.

| Error per sample | Sufficient bound | At N=10,000 |
| --- | ---: | ---: |
| Raw complex field | .0002/N | 2×10⁻⁸ |
| Time | .00002/N² | 2×10⁻¹³ |
| Position beyond the common shift | .00002/N² | 2×10⁻¹³ |

These are model units. They do not describe a
tested physical device.

Doubling the ceiling halves the field error
budget and quarters the budget for timing and
placement. These rates have a reason. In
[the ambiguity examples](PLAN.md#how-closely-must-the-samples-match)
the neighboring pure counts N−1 and N can give
identical scalar lengths at every probe if
either of two larger error allowances applies.

* Field errors of .103/N suffice, with exact
  times and positions.
* A correlated shift of the earlier sample
  in time and space by at most 1/N² suffices,
  with exact fields.

The numerical constants leave room for improvement.
The powers of N are necessary in these worst-case
error models for the scalar lengths. Keeping all
the individual complex reports might change the
limitations.

## Can two sites ever suffice?

**Deduction after testing.** Under the sufficient
error budget above, no two positions can guarantee
the positive count from the scalar reports.
Translate both nominal sites by .1 to find their
launch positions. At these two points the
[profiles of 502](../502-pairs/#three-profiles-cover-every-separation)
can add .2 to the slopes for n=5 and subtract
.2 for n=6. Both slopes then equal 2.2.
By (1) in [the plan](PLAN.md#averaging-the-traveling-derivative)
the two exact scalar lengths are each within
.0004 of G(2.2) on either wave. The permitted
raw errors can move each reading by more than
.0004 along its chord. Therefore the common
report G(2.2) is possible at both probes on both
launches with no jitter.

This target is independent of the separation.
The argument also covers a deterministic second
position chosen from the first scalar report,
assuming access to the same two frames.

## Checks

The [165 positive tests](tests.csv) all returned
the starting count. Using just the first site
missed 66. All four tests omitting the correction
at the ceiling undershot by at least 2%. The
[controls](controls.csv) include 24 correct
four-site readings and nine pairs with the
same possible reports. These are constructed
measurements justified by the error bounds.
No simulated waves are needed for the tables.

The driver computes the correction by a series.
The checker divides an independently bounded sine
by its argument and verifies the adjacent slope
brackets. Both use the respective integrals
from 499. All planned predictions passed.

Run here with standard Python.

    python3 -B frames.py
    python3 -B check.py --details

The first command regenerates the tables. The
second checks every row and the analytic margins.
Omit `--details` for the short report.
