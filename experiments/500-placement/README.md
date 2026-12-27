# 500 · Two sites recover the entire count

**Two cameras at least 75° apart suffice for
all the smooth angle ripples of [457](../457-nodes/).**
We keep the two brightness peaks around the
[golden marker of 495](../495-opposite/) at
each camera. The clocks can disagree. This
time the four heights give the starting count
itself. Testing whether that count is Fibonacci
is a separate step.

This works from ten million turns upward with
no upper bound. If the angle ripple has at most
two cycles per lap and lower frequencies, a
single camera suffices. Allowing a third harmonic
can make one camera ambiguous.

## Two counts left, then one

Take **1,134,903,170** turns, a Fibonacci count.
Add a ripple with one and three cycles. At one
camera the spacing of two peaks gives an
estimate of 1,134,903,170.50637. Rounding it
would add a turn.

In fact [the same two reported heights](controls.csv)
can also come from 1,134,903,171 turns with a
different ripple. The error budget allows both
possibilities. We bounded how much each reading
must change to match the other launch at a common
report. The required change is below 84% of the
allowed error in every control.

Add a camera 90° away. Compare the phase from
both cameras with what each count predicts.
The two candidates miss by about .30 and .90
radians respectively in [the third test](tests.csv).
Only the first is within the .584 limit. At
180° the second camera actually picks a different
return. We can match the peaks using their
heights alone.

## Why this works

1. Measure the last peak at or above the
   marker and the first one below. The
   [spacing calculation](PLAN.md#two-estimates-from-two-heights)
   gives the count within .9275 of a turn.
   At most two consecutive integers fit.
2. Estimate where the marker falls between
   returns. When two cameras select different
   returns, align them by one whole step.
   Take the mean of the two estimates.
3. Consecutive counts predict phases about
   1.20 radians apart, measured modulo π.
   For sites far enough apart the phase error
   of the mean stays below .584. The two
   possibilities cannot overlap.

The waves arriving from the two directions
carry phase errors from different parts of the
ring. The two sites let us pair a starting point
on one ray with a nearby point on another.
The upper bound on the rate of phase change
then limits the average disturbance. The proof
allows a range of placements. [Closer pairs](#a-deduction-after-the-tests)
can fail when separated by 20° or less.

## Assumptions and verification

Each site watches roughly .382n returns with
continuous additive brightness error at most
.1/n². The marker is calibrated to the golden
angle. At a billion turns the absolute error
allowance is 10⁻¹⁹. The two candidate checks
use exact arithmetic on numbers that grow
with the count. This uses more of the wave's
history than the single pictures of [467](../467-third/)
and [471](../471-early/). The one-camera
ambiguity concerns these two retained heights
with the allowed measurement errors.

All **80 tests** recovered the count. The
cameras picked different returns in ten.
All ten controls admitted both counts.
The tests use constructed reports. One program
bounded their distance from the true nonlinear
peaks by a local expansion. The second enclosed
the peak centers separately and checked each
reading against the [wave bounds](../495-opposite/PLAN.md#the-peak-moves-a-little-from-the-phase-center).
Neither simulates every earlier swing. Both
agreed on every entry and all forecasts held.

Run with standard Python in this directory.

    python3 -B placement.py
    python3 -B check.py --details

The driver writes both tables. The checker
compares every row without writing. Omit
`--details` for the short report.

## A deduction after the tests

**Two cameras up to 20° apart can also be
fooled.** This follows from the [adjacent-count
construction](PLAN.md#how-to-hide-one-extra-turn).
It uses a different launch for each chosen
separation. The tables above test only the
single-camera ambiguity and successful recovery
at 90° and 180° with two sites.

Rotate the coordinates so the sites are ±θ,
where 0≤θ≤π/18. Put c=cos θ, h=cos(3θ).
Use the same opposite signs for the two launches
and replace the coefficients in the construction by

    a₀=(β/2+h sin(3β)/30)/(c sin β),
    a=a₀+.07/(kc sin β),
    D=(a₀ c cos β−h cos(3β)/10)/R.

At either site each sine term of frequency
j contributes its original shift multiplied
by cos(jθ). Thus Δₛ(T) at both sites still
equals (−1)ˢ(β/2+.07/k), and its derivative
differs from (−1)ˢD by .07 cot β/(kR)<.02/k.

For explicit bounds use c>.984, h>.866,
.5999<β/2<.6000, .932<sin β<.933,
.362<cos β<.363, .442<−sin(3β)<.443 and
.896<−cos(3β)<.897. These follow for example
by Taylor expansion through degree 20 with
remainder at most 4²¹/21! and taking π between
3.14159265 and 3.14159266. Substitution gives
0<a<.641 and .121<D<.128, using a₀c in D.
The angular slope still has magnitude below
.56 by the cubic maximum in the plan. The
physical derivative bounds for ψ become .25,
.151, .099 and .086. Substituting these into
the same bounds for exp(iψ) keeps the third
derivative below .23 and fourth below .23.

In the [common reports](PLAN.md#common-reports)
the deviation |.035+X(.4−2D)/4| is now below
.066 for both peaks since −2.542<X<.601.
The same expansion (4) still applies. The
required absolute error times (n+s)² is below

    .224 · (.066+.002+.0003) · 6.251 < .1.

Both sites can therefore report the same pair
of heights on both counts. The possible
separations between 20° and 75° remain open
in this comparison.
