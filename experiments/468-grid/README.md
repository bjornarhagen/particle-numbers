# 468 · Five equally spaced cameras suffice. Four can fail exactly.

**Five is the minimum size of a uniform grid** that
always recognizes Fibonacci counts in this setting.
This holds for the [damped ring](../457-nodes/) with
a starting ripple of unknown height and orientation
that completes one sine cycle around the ring. Its
height can be anywhere from zero through 1/4 radian.
Use one brightness picture at the prescribed time.

| Sites | Spacing | What can happen |
| ---: | ---: | --- |
| 5 | 72° | The rule works even with small reading errors. |
| 4 | 90° | Different labels can give exactly the same four readings. |
| 3 | 120° | Different labels can give exactly the same three readings. |
| 1 or 2 | One point or an opposite pair | Take a subset of the four-site example. |

The guarantee covers every count from one million
through a known upper limit N. The lower bounds use
ranges containing a Fibonacci count and twice that
count. A narrower range or a different placement of
cameras could change the minimum.

## Why five?

We previously used [six cameras in pairs](../461-sixsites/).
With five sites there are no opposite pairs to average.
Instead we use how often the brightness pattern repeats
around the ring.

Near a bright return, the two arriving waves are a
little out of step. The error is approximately a
constant plus a ripple. Brightness reveals a distorted
square of that error. Undo the distortion and the main
pattern contains only three parts.

* A constant includes the timing signal and a shift
  from the ripple.
* One cycle around the ring mixes timing and ripple.
* Two cycles reveal how much of the constant came
  from the ripple.

Five measurements separate the constant and both cycles,
with two numbers for each cycle to account for its
unknown orientation. The [rule](PLAN.md#five-sites)
subtracts the two-cycle amplitude from the constant and
checks the sign. The full proof bounds the errors from
using this description of the nonlinear wave.

## What goes wrong with fewer sites?

Take **1,346,269** and **2,692,538** turns. The first
is Fibonacci. Orient the ripple so the four sites at
90° intervals fall into two reflected pairs. Each
pair gives exactly one brightness value by symmetry.
There are now only two values to match and we can
vary one ripple height on each of the two launches.

Having two variables is a clue. The [proof of a match](PLAN.md#why-both-differences-vanish-somewhere)
checks that each of two differences must cross zero
as we move between opposite sides of a rectangle of
allowed heights. Following both differences around
the boundary forces a simultaneous zero inside.
Three cameras admit a similar construction with one
reflected pair and a single site.

Both failures hold for every Fibonacci term above
one million paired with its double. The exact match
can depend on the grid. It does not require any camera
noise. It also does not imply that the pictures agree
between the cameras.

## Precision and checks

The five-site rule allows error up to **1/(8N²)** per
normalized brightness reading. It assumes exact angles,
observation time and arithmetic after measurement.
The clock still supplies the golden angle. Allowing
other ripple frequencies changes the question, as
[463](../463-masking/) demonstrates.

Two independent calculations agreed on all predictions.
In [54 cases](tests.csv) the five-site rule found all
27 Fibonacci launches with no false positives. Omitting
the correction for the distorted square found only 15.
The [20 smaller-grid checks](controls.csv) verify margins
on the edges of the rectangles. The saved coordinates
solve the approximate equations. Continuity and the
edge signs establish an exact match for the true wave,
without specifying its exact coordinates.

To replay from the project root use

    python run.py 468
    python -B experiments/468-grid/check.py --details
