# 568 · Release both sign products at the same time

Keep all six [566 settings](../566-invariants/PLAN.md#new-launches)
and its A=E/|Q|, B=P/|Q|. Compare signs
ρ=+1 and −1 at fixed σ=+1. All launch
parameters apart from ρ agree, and now
the two releases must share **one** time
q in [14,16]. Write

    D(q)=(A₊−A₋, B₊−B₋).

Use the values just before release.
They persist by 566's balance laws.
Either case could be read at time 16.
This differs from the collision in 566,
which permits two release times.

## Predictions

The signs at 14 and 16 in 566 predict
at least one zero in each coordinate.
A straight line between the endpoints
would put the B zero before the A zero
in all six settings. Test what the actual
trajectories do. Predict for each setting

* one crossing per coordinate, A decreasing
  and B increasing at the respective zeros,
* B first by at least .01 time units,
* minimum Euclidean distance from zero
  above .0005 for the joint measurement.

Try to falsify these statements. Keep
every miss. Test whether either coordinate
alone could be exactly ambiguous while
the joint pair stays distinct.

## Numerical measurements

Propagate from launch under g=2 to time
14 with the two independent methods of
[566](../566-invariants/). Take 768 then
1536 Fourier sites with 128 then 256
steps per unit time. Use 1536 then 2304
sites with 128 then 256 steps per unit
time for the independent scaled finite
differences. After 14 advance at 1024
steps per unit time in each solver.

On each of these coarse intervals refine
to 32768 steps per unit time if either
coordinate of D changes sign, or any
endpoint coordinate has absolute value
at most .0001. Restart the refinement
at the left coarse state and retain the
coarse endpoints. Check crossings by
linear interpolation between successive
samples. Compare all crossings. For a
single reported pair take the closest
in time, preferring earlier A then B.
Report missing coordinates and unresolved
comparisons. Compute the minimum distance
over all segments of the 1024-step
polygon, including interior projections.
Take the earliest minimizer on ties.

## Conditional test for the smooth model

Assume each computed (A,B) vector at the
fine solver's sampled points, including
refinements, has Euclidean error ≤10⁻⁸.
Agreement of methods cannot certify this
assumption. Check measured A<2.9. Use
[566's curvature argument](../566-invariants/README.md#how-much-can-the-curves-bend)
to seek ‖D″‖≤620 everywhere. On a panel
of width h, exclude zeros if both measured
endpoint values have the same sign and
absolute value above

    2·10⁻⁸ + 620 h²/8.

On every remaining panel test whether
the measured secant slope in the predicted
direction exceeds

    4·10⁻⁸/h + 620 h/2.

If so, bound all roots by the outer
endpoints of the remaining panels and
test uniqueness. Also bound the minimum
distance on the continuous interval,
separately from estimating its location.

## Tables and verification

Use ascending order of n and then a as
in 566. In tests.csv give six rows

    den,a,signal,reference,numA,numB,qA,qB,gap,qmin,dmin,loA,hiA,loB,hiB,simple

Use crossing counts, interpolated times,
absolute time separation, minimizing
polygon time and distance. Give these
times and distances rounded to 10⁻⁷.
Use −1 for a missing time or separation.
Give the outer possible root endpoints
as integer ticks since 14 at 32768 per
unit time, −1 if empty. Use simple=1
when both coordinates pass the conditional
uniqueness test, zero otherwise.

For controls.csv save the two raw vectors
every 1/64 from 14 through 16 inclusive,
129 rows per setting, with fields

    den,a,signal,reference,tick,Aplus,Bplus,Aminus,Bminus

Use tick=64q and round vectors to 10⁻⁹.
All tests precede display rounding.

Recompute through both grid levels by
both methods. Require agreement of root
counts, possible-root endpoints and
uniqueness decisions. Check interpolated
times to 10⁻⁴ and raw vectors and distances
to 10⁻⁶. Check relative charge and total
energy drift below 10⁻⁵ and edge errors
below 10⁻⁷ for |x|≥40 at sampled times.
Replay all rows by default with optional
--details. A search over a second shared
physical parameter would be a separate
experiment.
