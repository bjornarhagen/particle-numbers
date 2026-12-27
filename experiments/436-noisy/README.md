# 436 · Two bad arrows are safe. Three can hide a turn.

**Even two completely wrong arrows
can leave the count certain.**
Change three neighbors in a dim
part of the ring and three turns
can look exactly like four. We
can make the changes as small as
we like by choosing a sufficiently
dim wave.

## What the measuring rule sees

Take one frozen picture of a wave.
Sample 400 equally spaced arrows
around the ring. The count can be
any integer from 1 through 100.
Speed means turns per lap of
position. It stays positive and
within one of the true count.

1. Give each measured arrow length
   one, keeping its direction. At a
   missing arrow use any direction.
2. At each site rotate the next
   arrow back by the direction of
   this one. Include the last step
   back to the first.
3. Average those 400 step arrows.
   Keep only this one complex mean.

Each sample can have its own error
in any direction. An error changes
the steps on **both** sides of that
site. We reuse the same sample in
both steps. We assume the averaging
and all later work are exact.

## Why the third site matters

Each turn adds .9° to a steady
step. At three turns this gives
2.70° per step. At four it gives
3.60°. The halfway direction is
3.15°.

One wrong direction adds an angle
to one step and subtracts it from
the next. For two separated errors
this happens twice. Even at two
adjacent sites, the three affected
steps cannot bend the mean far
enough. The [proof](PLAN.md#why-two-completely-wrong-arrows-can-be-safe)
covers all such errors, even two
erasures with arbitrary replacement
directions, when other sites are
exact.

Now take the steady three-turn wave.
Rotate three consecutive arrows by
90°, 180° and 270°. All four affected
steps gain a quarter turn, including
the last change of −270°.
Give the four-turn wave the opposite
rotations. The means are mirror
images across the halfway direction.

Here is the [measured sum](sites.csv)
perpendicular to that direction.
Use the sum of steps to keep the
numbers easy to read. Divide by
400 for the mean.

| Fraction of the three rotations | Three turns | Four turns |
| ---: | ---: | ---: |
| 0 | −3.142 | +3.142 |
| 1/2 | −1.707 | +1.707 |
| 2/3 | −.516 | +.516 |
| 3/4 | +.042 | −.042 |
| 1 | +.890 | −.890 |

Somewhere between two thirds and
three quarters, both perpendicular
parts are zero. The parts along
the halfway direction agree by
symmetry throughout. **The entire
means coincide.** Even the prime
label is then impossible to recover
with certainty.

The three arrows in this test have
positive lengths just under 2⁻¹²⁰.
Turning them costs less than 2⁻¹¹⁹
per sample in absolute error. No
sample vanishes. Simply erasing the
three and pointing every replacement
to the right did leave the two
answers distinct in this example.

## How dim can the arrows get?

As in [433](../433-amplitudes/) the
mean squared length around the lap
is one. Let K bound the root mean
square rate of change of length.
Three neighbors can all be arbitrarily
dim once K reaches

    K_c = π/(1−2/J)

for J sites. At 400 sites this is
200π/199. Shrinking the three arrows
in the example works down to any
positive error allowance at this
budget. Below this budget there
is a positive safe allowance for
**all** waves in the class.

For large grids J=4M² and counts
through M², the worst-case safe
error per sample changes with K.

| Fixed length budget | Scale of the largest safe error |
| --- | --- |
| K below π | 1 divided by the cube root of J |
| K equal to π | 1/J |
| K above π | Zero for all sufficiently large J |

The first two scales allow constant
factors. For explicit bounds even
near the cutoff see the [proof](PLAN.md#predictions)
and [table](rates.csv). The constants
in those bounds are far apart.
In the table a zero witness cost
means that arbitrarily small positive
errors suffice. Exact samples still
work.

## What if we keep the lengths?

At K=200π/199 with 400 sites, reduce
the allowed speed variation to one
quarter of a turn per lap. The
original neighbor average using
the measured lengths now tolerates
errors up to **.02 per sample** for
every allowed wave. The three dim
arrows still defeat normalization.
At speed variation one, [433's
example](../433-amplitudes/) fits
this K and defeats the original
average even with exact samples.

For many sites, write the input
error as C/√J for fixed C. With
the original average, a speed
allowance δ and the [power difference
D](../433-amplitudes/PLAN.md#the-power-difference)
give a sharp test. The count is
certain if 2πδD+C² is below π.
Above π different labels can agree.
This leaves equality open. Errors
that grow linearly in the sample
changes largely cancel. Products
of errors in adjacent samples can
all point the same way, giving C².

## Checks

The [driver](noisy.py) and
[checker](check.py) agreed on 45
site tests and 50 error bounds
on five grids from 400 through
65,536 sites. All forecasts passed.
One calculation multiplied neighboring
arrows. The other summed the sines
and cosines of their angle differences.

From the project root use standard Python.

```sh
python run.py 436
python -B experiments/436-noisy/check.py --details
```
