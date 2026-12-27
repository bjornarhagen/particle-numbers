# 467 · Two counts can hide in one whole picture

**Even a camera at every point can
miss the difference.** On the
[damped nonlinear ring](../457-nodes/)
we found a way to make two different
counts look extremely close in
brightness at the Fibonacci clock
time. The larger count is Fibonacci.
The smaller one is outside the list.

The construction lets us choose a
different starting ripple for each
count. All starting lengths stay
one. The waves get the same inward
push, and the added angles shrink
as the counts grow.

## A finite example

Take the [first pair in the table](controls.csv).

| Starting count | Where it came from |
| ---: | --- |
| 9,615,053,952 | Twice the 48th Fibonacci term |
| 12,586,269,025 | The 50th Fibonacci term |

With the first version of our
ripples, the two normalized
brightnesses differ by **less
than 2.1 × 10⁻²⁴ at every point**.
This is an upper bound from the
equations. Both pictures could
give the same readings within
that error. The bound does not
give equality at infinite precision.

Both added angles stay below .022
radians in magnitude. We allow
arbitrarily high frequencies in
the ripple, subject to the same
four derivative bounds as in 457.
The [fixed frequency limit](../466-bands/)
and [fixed profile](../464-heights/)
results do not apply here.

## How the disguise works

The wave has two incoming parts.
They can arrive a little early or
late relative to their best alignment.
The brightness loss depends first
on the **square** of that timing
error. Sign becomes hard to see.

The smaller count has a higher
brightness ceiling. Its wave can
stay on one side of perfect alignment
and give up just the right amount
of light everywhere. The larger
wave can cross from early to late
and back again.

There is a constraint. The launch
count fixes the **average** timing
error around the ring. A ripple
can redistribute it, but the mean
stays fixed. We use two adjustments.

1. Vary a single sine amplitude on
   the larger ring. This lets the
   smaller wave keep exactly the
   required mean while matching
   the brightness to leading order.
2. Shape the smaller ripple to
   correct the remaining variation
   from point to point. The required
   change now has mean zero, so we
   can build it from the allowed
   frequencies.

The [mean calculation](tests.csv)
puts the amplitude parameter near
3.248669 for odd Fibonacci indices
and 3.213834 for even ones. The
actual sine amplitude in radians
is that parameter divided by the
smaller wave number and by sin γ,
with γ=π(3−√5)/2. A small change
in the parameter still changes
the mean at either solution.
That is why the adjustment can
be repeated.

## How far the argument goes

Our [derivation](PLAN.md#control-the-evolving-wave-to-any-finite-order)
keeps the extra frequencies generated
by the cubic force and tracks both
the initial shape and its velocity.
It gives a fourth-order gap for
the first version. Each further
adjustment buys two powers of the
smaller wave number. By choosing
when to add more corrections we
obtain a sequence of launch pairs
whose gaps eventually beat **every
fixed inverse power**.

This is an asymptotic mathematical
argument by the project team.
It has been reviewed within the
project and has no formal proof
verification. The constants can
be very large. We have no common
finite starting count for all
orders, no proof that adding
infinitely many corrections
converges at a given count, and
no proof of identical exact
pictures. The construction targets
one time and measures brightness
alone.

## What the two programs checked

Both agreed on all twelve calibration
rows and eight finite pairs. All
forecasts passed. They bounded the
mean integrals using different grids
and verified the explicit finite
estimate from 464. That estimate
already gives the example above.
It is weaker in order than the
expansion. These checks cover the
leading profiles and the scalar
needed to make further adjustments.
The all-orders result rests on
the derivation.

    python run.py 467
    python -B experiments/467-third/check.py --details
