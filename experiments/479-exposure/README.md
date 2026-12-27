# 479 · One exposure sets the time between frames

**A camera can estimate the range of the count
without knowing an upper limit.** For the first .01
time units let it collect light continuously. Give
the very beginning the most weight, then fade the
weight smoothly to zero. This tells us how closely
to space [three later frames](../469-movie/) that
give the whole starting count.

Keep [457's ring, inward push and smoothness
bounds](../457-nodes/) and at least one million
starting turns. The initial angle errors can have
many frequencies. We assume an exact shutter,
precise timing and a way to read the accumulated
light with increasing precision.

## Why the start matters

At one fixed point, undo damping by multiplying
the squared length at time t by exp(t/2). Call
this the brightness. Let s run from zero to one
as t runs from zero to .01. Average the brightness
with weight 3(1−s)². Call this exposure I.

At high counts the brightness oscillates rapidly
around one half. The final weight and its slope
are both zero. That suppresses the effect of
catching the last swing partway through. A small
excess above one half remains, set mostly by
what happened **at launch**.

For a count n the [proof](PLAN.md#the-shutter)
puts the exposure between

    1/2 + .7345 × (250/n)²    and    1/2 + .7355 × (250/n)².

The central coefficient .735 comes from .750 for
the initial slope of the shutter weight minus .015
from the initial inward motion. Ignoring that push
when estimating the count from I would overestimate
it by about one percent.

## Try 823,549,468 turns

1. Ask for I to within 2⁻ᵇ, starting with b=1
   and increasing b one at a time. Subtract one
   half from the report to get m. Stop when m
   reaches at least ten times the error allowance.
2. Take 250 times the square root of .7355/(.9m).
   Round up and use at least two million. This
   gives an upper bound N with n between N/2 and N.
3. At four equally spaced sites take the [three
   frames of 469](../469-movie/README.md#how-to-read-the-count)
   with spacing πR/(8N) for radius R=2½. Keep
   each normalized brightness error within .004/N.

In the [example](tests.csv) with no imposed error
(e=0), step one stops at b=48. The ceiling is
868,392,516. The resulting frame spacing is about
1.13 × 10⁻⁹ in the equation's time units.

### What the precision costs

One exposure can supply the successive reports
only if stored with sufficient precision. Reading
an already rounded value again cannot supply more
digits. A single forward run also requires time
to perform the calculation before the later frames.
Otherwise we need identical replays. No fixed
error allowance works at all counts. Even n and
3n can share the same reported exposure if the
error reaches .368 × (250/n)².

## One part per million can change the sign

Repeat the example with a millionth of the total
weight spread evenly over the exposure. That tiny
leak at the end makes the final swing matter again.
At **823,549,468** turns we now get **less** than
one half. The stopping test would eventually see
a definite negative excess and never accept.

In 20 [controls](controls.csv) the flat shutter
gave ten negative excesses, the mixture four
and the intended shape none. [A different
shutter error](../480-shutter/PLAN.md#an-imperfect-shutter)
can even make adjacent counts agree exactly.

## Checks

Both programs agreed on 60 refinements and 20
controls. All forecasts passed. Refinement took
29 to 128 steps. We used synthetic reports for
evenly wound launches and verified that their
errors fit the true nonlinear motion. The
[driver](exposure.py) integrates powers of time
one by one. The [checker](check.py) uses derivatives
at the two ends. The three later frames are
covered separately by 469.

    python run.py 479
    python -B experiments/479-exposure/check.py --details
