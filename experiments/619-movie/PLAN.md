# 619 · A single continuous receiver movie

Use [599](../599-fronts/) with only
one initial positive receiver G at
rest. Observe C² everywhere on the
length 96 ring from launch through
any short positive time. Keep both
carrier data smooth. No resets,
amplitude sweep or alternative G
during a trial.

## Predictions

* For smooth G>1 which is real
  analytic on no open arc, expect
  that equal movies force equal
  pointwise Gram matrices of
  (v,v_x,v_t) at launch. Compare the
  two null energies, then exploit
  analyticity forced in four
  characteristic directions if a
  difference persists. Check the
  reduction when (f/C) is constant
  in one null direction, f being
  the coefficient of v. Address
  zeros and passage back to launch.
* Seek a global orthogonal map when
  the pointwise matrix has rank
  two everywhere. Challenge any
  analogous short-time claim on
  all smooth carriers with disjoint
  supports. A single time interval
  of arbitrary length is a separate
  problem.
* Predict that **some nonconstant
  positive analytic receivers**
  instead fail even with an infinite
  movie. Try stationary profiles
  C=G and v=A(x) exp(iθ(x)±iωt),
  bifurcating from constant A=r,
  G=√(1−2r²), with fixed nonzero
  winding h. Seek a rigorous local
  branch of nonconstant amplitudes.
  Distinguish the choice of receiver
  from adjusting the carrier in a
  given known instrument.

## Tests

Verify the bifurcation equation
by exact rational bracketing. Take
κ=2π/96, h=1,2,4,8,16,32 then
n=1,…,2h+1 and λ=n²κ². Expect
a simple root s=r² in (0,1/2) of

    λ+32s−4h²κ²−16s(1−2s)/(λ+2−4s)=0

precisely when 0<4h²κ²−λ<16.
In tests.csv write 132 rows

    h n kind left12 right12

for an outward 10⁻¹² bracket.
Use kind=1 at a crossing and
zero endpoints otherwise. Use
kind=0 when the left endpoint
already has nonnegative sign and
−1 when the right is nonpositive.

In controls.csv record 54 rows

    C y z rank4 rank3

for C=2,3,4 then y=1,…,6 and
z=−1,0,1. Check principal matrices
for the four- and three-direction
arguments. Use normalized coordinate
rates both one, amplitude factors
X=1,Y=y, I=X² Y², and Q=f/C.
For the generic calculation set
Q_ξ=1, Q_η=z. Expect full rank
except at z=0. For the reduced
calculation set Q=Q(ξ) and I_η=1,
expect full rank when the stated
eliminations are regular. These
are algebraic tests of coefficients,
without assuming such jets belong
to physical trajectories.

Use standard Python, independent
verification and no fitted examples.
Report exceptional cases and retain
failed predictions. The analytical
arguments must stand independently
of these finite algebraic checks.
