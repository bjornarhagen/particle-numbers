# 486 · One drop sets the clock, two later readings count

**The initial push can still set an absolute scale
when the damping, camera gain and clock rate are
unknown.** This works for an evenly wound launch of
at least one million turns. We varied the damping
coefficient from .4 through .6. The usual value is
.5. The starting length, inward push and all other
equation coefficients stay fixed.

## Use one camera

1. Divide every raw brightness reading by the reading
   at launch. This removes a constant multiplicative
   gain. Keep the effects of damping in the signal.
2. Watch continuously until the first report of .5.
   Call the elapsed time T on the available clock.
3. Read at 3T and 4T. The clock can run fast or slow
   but must have a constant rate.
4. Use the [two brightness deficits](PLAN.md#two-readings-after-half-brightness)
   to estimate the count and correct it once before
   rounding.

At 4T the wave is close to returning to its starting
brightness. The loss mainly tells us how much damping
has happened. At 3T we see both damping and the initial
push. Subtracting a multiple of the first effect lets
the known push tell us how quickly the wave oscillated.

With perfect continuous data there is also a shorter
explanation. Take the square root near launch. Its
initial slope calibrates time because we know the push.
The curvature then gives the squared frequency up to
a small error. The [proof](PLAN.md) shows why this is
enough for rounding. The two later readings let us
get a stable answer under errors in brightness.

## Why waiting longer cannot remove the cost

When friction is fixed, [483](../483-drift/) uses the
fading of late peaks to expose a slow clock. Here a
small increase in friction can hide that effect too.

Take 1,000,000 turns with friction .5. Give 1,000,001
turns about one part per million more friction and let
a little less physical time pass at every reading.
Both the oscillations and their fading now match in
the leading approximation. The [whole-record bound](PLAN.md#cancel-the-damping-difference)
keeps the absolute brightness difference below
**27 parts per trillion** for all future time.
The remaining disagreement comes from the launch
velocity and nonlinear force.

In general the all-time bound is 27/n². Errors
of 14/(n+1)² allow identical midpoint records
for both counts. Waiting longer does not improve
the required power of n in this model.

## Precision and checks

The rule works with absolute error .05/n² after
dividing by the launch reading. For noisy gain
calibration, errors within .015/n² times the true
gain at every reading including launch suffice.
Each later sample allows total clock error .01/n³
in physical time, including any effect of recording
the first event inaccurately. The rule uses exact
processing. At one million turns these budgets are
5×10⁻¹⁴ in brightness after division and 10⁻²⁰ in
time. The latter takes 67 binary places for an
absolute tolerance of 2⁻⁶⁷. This is demanding even
though we need no clock calibration.

Both calculations agreed on [45 synthetic cases](tests.csv)
and [five clock comparisons](controls.csv). The proof
shows the reports can occur under the permitted errors.
The largest final error before rounding was below
.001623 turns. At one million turns, omitting the
correction shifted the estimate by about 10.49 turns
at friction .4, 11.01 at .5 and 11.53 at .6.

During review before freezing the forecasts we
corrected a derivative sum in the 3T term. This
changed the forecast for the uncorrected reader.
All frozen predictions passed. The checker rebuilds
the second-order terms from the wave expansion and
verifies their coefficients independently.

    python run.py 486
    python -B experiments/486-gain/check.py --details
