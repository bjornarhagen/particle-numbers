# 472 · One frame from one turn up to a million

**Three equally spaced cameras can
recover any positive count from
one up to a known ceiling N.** Use
N ≥ 1,000,000. If zero is possible,
four equally spaced cameras and
one extra check suffice.

Keep the clock of [471](../471-early/)
and the [same damped wave, push and
smooth launch bounds](../457-nodes/).
We can drop the old lower bound
of half the ceiling. The cost is
much finer brightness precision.

## At a ceiling of one million

Read at time 5π/(8N), about
0.0000019635 in this example.
Use the squared lengths after
undoing damping. Allow an absolute
error of .001/N² on each reading.
Here that is **10⁻¹⁵**. Assume
exact time, positions and processing.

1. Use the [brightness curve](PLAN.md#what-to-measure)
   to get the size of the local
   phase slope at each camera.
2. Average the slope estimates.
   If using the four-camera rule,
   return zero for an average
   below .26.
3. Otherwise multiply the average
   by the radius 2½ and round to
   the nearest integer.

At one turn with a small three-cycle
ripple, every camera on the three-site
grid can give an estimate of .70
turns. Rounding gives **one**. At zero
turns with a two-cycle ripple the
four local estimates can all be
.52 turns. The slopes actually
alternate signs. Brightness sees
their magnitudes, so simple rounding
would give one again. Here the mean
slope magnitude is .208, and the
extra check gives **zero**.

These examples use synthetic readings
within the allowed error on the true
wave. The [proof](PLAN.md#invert-in-squared-slope)
covers every allowed reading.

## Why small counts are the hard ones

The first brightness loss from the
count depends on the **square** of
the local slope times the square
of the short wait. The brightness
curve flattens at zero. Even with
no ripple, one and two turns give
whole pictures separated by less
than 2/N². Errors of 1/N² can
hide the difference everywhere.
A timing error of up to 1/N² can
also give identical raw pictures.

We need to keep the contribution
of the nonlinear force during that
short wait. It changes brightness
on the same scale as the difference
of the smallest counts. In the
one-turn example above, removing
that contribution makes [the
simplified rule](PLAN.md#drop-the-force)
round to zero even with perfect
readings.

Two opposite cameras can [agree
exactly](PLAN.md#two-opposite-sites)
on one and two turns after a small
adjustment of the starting ripples.
This makes three minimal for positive
counts on uniform grids at this
clock. Other placements require a
separate argument.

## Verification

Both calculations agreed on all
81 [stress tests](tests.csv) and
three sets of [failure controls](controls.csv).
All forecasts passed. Dropping
the zero check missed nine cases.
The tests use the short-time
formula and explicit bounds on
its error in the wave equation.
One program inverts in slope,
the other in squared slope.

    python run.py 472
    python -B experiments/472-ceiling/check.py --details
