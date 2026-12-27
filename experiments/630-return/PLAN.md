# 630 · Can detuning make a nonlinear clock repeat exactly?

The close return in 600 and the
calibration failures at dk7=4 in
622 suggest a true ambiguity near
the 721/456 ratio. Study the full
state, including all velocities.

## Predictions before any new trajectories

In the normalized X,Y triangle of
600 with X=Y=1 at rest, seek a
coupling k(A) near the linear value
for each fixed positive rational
frequency ratio p/q. Try to prove
exact return after q peaks for
all sufficiently small A by making
both velocities zero at the half
time. Test whether the linear term
of k(A) vanishes near 721/456.
Distinguish existence from stability
or identification of a unique root.

For the specific A=1/10000 set

    k*=(721²−456²)/(2·721²+456²).

I predict a root strictly between
k*−4·10⁻⁹ and k*−2·10⁻⁹. This
bracket uses the observed order of
the even phase residual in 626,
about 7.5 A² radians per cycle,
and the derivative 2.4√(5/2) of
linear ratio with respect to k.
It is within the earlier range
of detunings. Do not assume an
asymptotic estimate is accurate
enough at this amplitude.

## Certificate and controls

Attempt an exact-integer certificate
using the method of 605. No reuse
of the nominal trajectory. Check
the following exact rational k in
this order, as ids 0 through 3.

    k*−4·10⁻⁹, k*−2·10⁻⁹, .2500004, k*.

Integrate through 1432.75 in
5731 steps of 1/4. Require small
whole-step defects <10⁻¹⁹. Prove
that peak 228, counting launch as
zero, persists continuously through
this whole coupling interval. Check
Y′ at that peak. Predict signs
−,+,+,+ and magnitudes above 10⁻⁶.
In case of failure keep the failed
prediction and investigate.

In tests.csv store one row per id
and per block of 128 steps with a
short final block, 180 rows total,
in id then block order

    id block defect size signed curved maxima minima

Use 10⁻³⁰ units rounded up for
the defect and whole units rounded
up for coefficient size. Count
velocity or curvature dominance
certificates, including the starting
peak in the event counts.

In controls.csv store four rows
in id order

    id numerator denominator left right low high

Record reduced k, enclosing times
in 10⁻⁹ and enclosing scaled Y′
in 10⁻⁸ units. Verify independently
with a second polynomial recurrence
and residual calculation using
standard Python integer arithmetic.
Do not claim an exactly representable
coupling, empirical global phase
accuracy or robustness from exact
existence. Document the assumptions
behind the continuous argument.
