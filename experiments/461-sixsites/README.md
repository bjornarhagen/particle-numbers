# 461 · Six fixed brightness readings recognize Fibonacci counts

**Six cameras suffice when the launch has one sine ripple
that goes once around the ring.** We can leave the cameras
in place without knowing where the ripple peaks or how
large it is. This works even when every pair of opposite
cameras averages below the usual brightness threshold.

We use the [same wave and clock as 457](../457-nodes/).
The guarantee applies to **every** starting count from
one million through a known ceiling N. The ripple can
be anywhere from zero through 1/4 radian in height.
The clock still supplies the golden angle.

## What the three pairs tell us

At a single camera the ripple can brighten the picture
by bringing the two arriving waves into step. Across the
ring the ripple has the opposite effect on their phase
difference. Average those two brightness readings. Do
this for each of three equally spaced diameters.

In a picture close to a bright return, the main loss
in these averages has a simple shape. It looks like
**a sine squared applied to a sideways projection**.
Undo the sine squared, leaving a squared projection.
That quantity is zero in one direction regardless of
the ripple's height. Its graph is a constant plus one
oscillation every half turn. Three samples determine it.

The small remaining shift in this curve carries the
Fibonacci signal. Fit the curve and ask whether its
lowest point falls below zero. The [proof](PLAN.md)
bounds the departures from this ideal shape, including
the wave's nonlinear response and measurement errors.

## How much did the correction matter?

We tested four Fibonacci terms and their doubles, four
ripple heights and three orientations. The table counts
the [96 certified decisions](tests.csv). Each row below
uses the same six cameras.

| Rule | Fibonacci detected out of 48 | False positives out of 48 |
| --- | ---: | ---: |
| Any pair average above threshold | 24 | 0 |
| Fit the curve to the uncorrected losses | 28 | 0 |
| Undo the sine squared, then fit | 48 | 0 |

For instance, rotate a ripple of height 1/1024 radian
by 15°. The uncorrected fit still detects 9,227,465.
At the **very next Fibonacci term**, 14,930,352, it
fails. The tiny distortion has overtaken the shrinking
signal. The corrected fit detects both.

Four [other counts](controls.csv) two turns above the
tested Fibonacci numbers were far too dim to need a fit.
All predictions passed in two independent calculations.
The programs verify bounds from the wave equation.

## Costs and limits

* We assume exact angles and observation time. After
  scaling brightness by exp(T/2), each reading can err
  by at most 1/(8N²). At N=204,668,310 this is about
  3×10⁻¹⁸. This precision is a substantial cost. Even
  the whole image needs errors of order 1/N² or smaller
  for a uniform guarantee on this family.
* The [decision procedure](PLAN.md#take-one-picture) uses
  a polynomial of degree growing like log N, here 11 to
  15. It uses exact arithmetic after measurement. A sign
  and a comparison of squares suffice for the last step.
* This yields the Fibonacci label. It does not recover
  the original count. The restriction on ripple shape
  matters. [463](../463-masking/) tests what happens when
  we allow more oscillations around the ring.

To replay from the project root use

    python run.py 461
    python -B experiments/461-sixsites/check.py --details
