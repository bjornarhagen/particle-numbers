# 566 · Is the record in conserved detector quantities?

[565](../565-release/) found a record in
the detector after release. Reading it
used a spatial profile or a timed sample.
Can we read the sign product at arbitrary
times after release from global integrals
of v alone?

## Observables

Write w=v_t and use integrals over
the whole periodic line. Set

    E = ∫ (|w|²+|v_x|²+|v|²)/2 + 4|v|⁴ dx,
    P = −∫ Re(conj(w) v_x) dx,
    Q = ∫ Im(conj(v) w) dx.

E includes no cross term. During coupling
let F=g(1−|u|²)v. Predict from the
equations

    E′ = ∫ Re(conj(w) F) dx,
    P′ = −∫ Re(conj(F) v_x) dx,
    Q′ = 0.

After release all three are constants.
Measure A=E/|Q|, B=P/|Q| and their
changes from launch. This needs no
supplied b. Energy has a quartic term
so the normalization does not remove
all dependence on b or calibration.

## New launches

Use 565 with n=30,54. For each take
the three tuples (a,signal,reference)

    (−5,68,71), (0,73,66), (3,66,73).

Fix σ=1 and use ρ=±1. Simultaneous
reversal adds only conjugate copies by
556. For each of these 12 launches
evolve with g=2. Branch at q=12,14,16,
18,20 into free flights with g=0.
Measure E,P,Q on release and at four
more times q+1,…,q+4. Keep the final
reading for classification. Add q=0
as a no-interaction control.

## Predictions

* The launch Q is negative and depends
  only on n. For fixed n it cannot
  distinguish signs. Without interaction
  no integral can distinguish them.
  Predict absolute drifts in A,B and
  relative drift in Q below 10⁻⁵ after
  release. Require Q equally stable
  during coupling.
* Expect at q=16 a gap above .001
  in at least one of A,B between products
  within each setting. Calibrate using
  just n=30, a=−5 at q=16. Compare the
  two reference vectors to each observation
  by Euclidean distance, breaking ties
  toward matching signs. Repeat with A
  and B separately. Do not use launch
  readings or release time as inputs.
  Predict the joint rule gets at least
  8 of 10 held-out q=16 trials right.
* Apply the identical rules at the four
  other release times. Expect at least
  one error. Check for overlap of the
  single-coordinate ranges across the
  five times. Report the smallest
  cross-product distance among all pairs
  of opposite labels as a separate
  retrospective check.

## Verification

Use 565's NumPy solvers on the usual two
resolutions each. Compare the changes
in E,P divided by launch |Q| with time
integrals of the two rates in the driver.
Independently check the energy and
momentum exchanged with u and the
interaction energy in the replay.
Check to 10⁻⁵, with drift in total
energy below 10⁻⁵ after accounting for
work at the switch and boundary errors
below 10⁻⁷ at |x|≥40. Require all
classifications identical. Preserve
missed predictions.

## Tables

Use keys in ascending order

    den,a,signal,reference,rho,q

In tests.csv give 60 rows for q>0,
appending

    A,B,deltaA,deltaB,energy,momentum,joint

for values at q+4, changes from launch
and three answers of ±1. In controls.csv
give all 72 rows including q=0, appending

    A0,B0,charge,A,B,driftA,driftB,driftQ

for launch A,B,Q, release A,B and
maximum drifts in the four subsequent
readings from the release values. Use
absolute A,B and relative Q drifts.
Round observables in units of 10⁻⁹.
Compute decisions at full precision.
