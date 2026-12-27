# 369 · A local reading of the growing motion

[366](../366-escape/) predicts the first zero
time from the growth rate λ at a stationary
one-turn dip. It also tells which launches keep
their turn if we know a projection on an exact
eigenfunction. Can a camera make that decision
from an explicit weight and just part of the ring?

## Predictions

Keep Q, p and the state norm of 366 on the
ring of length L=8π, with Q(0)=a the shortest
arrow, positive real, and winding +1. Use the
same real two-component inner products. Write

    H(q)=(|q|²−1)Id+2q⊗q,    M=−∂xx+H(Q),
    M p=−σ²p,       ‖p‖₂=1,      Re p(0)>0,
    λ=(√(γ²+4σ²)−γ)/2,       μ=γ+λ,

for damping γ>0. The negative eigenvalue and
its uniqueness are from [359](../359-kicks/).

* Predict an explicit estimate of σ² with
  absolute error below 8·10⁻⁶. Use this to
  narrow the bracket for the coefficient
  1/λ of log(1/ε) in the inward delay. At
  γ=1/2 predict width below .0001.
* At **γ=1/2**, let the initial state be
  (Q+w,v) with a known bound

      ‖w‖₂²+‖w_x‖₂²+‖v‖₂² ≤ ε²,     0<ε≤2⁻²⁰⁰.

  Take any radius 1≤R≤12. Form one real
  weighted reading on |x|≤R using the formula
  below, with absolute error at most ε/100.
  Predict that whenever its **measured** value
  S satisfies

      |S| > ( .03 + 6 · .51^R ) ε,                         (1)

  its sign decides the final winding. Positive
  keeps +1 forever, negative leads to a zero and
  a final count of zero. We allow arbitrary
  changes outside the reading interval within
  the stated norm. Smaller readings are left
  undecided. We will test whether R=3 already
  admits a useful guarantee.

This assumes known center, phase, orientation,
reference field and error budget. In particular
the camera needs displacement relative to the
exact dip for a change of shape. For velocity
kicks alone it need only read velocity. We
assume signed components. An image showing
speed alone could miss the sign by 359.

## An elementary model on the line

We use the [bracket in 355](../355-dip/bounds.csv)
as a previous result. With k=a/√2 it gives

    151566170/2³⁰ < k < 151566898/2³⁰.

The midpoint k₀=151566534/2³⁰ has error
less than 4·10⁻⁷. Define for any k in the
closed bracket

    b=√(1−3k²),     d=b/√2,        t=tanh(dx),     s=sech(dx),
    q(x)=exp(ikx)(√2 k+i b t),
    y=(√((1+k²)²+12d⁴)−1−k²)/2,
    h=−6kd/(3d²+y),
    φ(x)=exp(ikx) s (1+i h t).

The notation s=sech(dx) means 1/cosh(dx).
Use subscript zero for evaluation at the
midpoint. Our estimate of σ² is y₀. The
reading S approximates the integral

    ∫_{−R}^R φ₀ · (v+μ₀ w) dx,
    μ₀=(γ+√(γ²+4y₀))/2.                                    (2)

The proof first uses the exact k of the dip.
The profile q solves q″+(1−|q|²)q=0 on the
line. Indeed 1−|q|²=k²+b²s², t′=d(1−t²)
and s′=−dst. On fields

    exp(ikx) s (u+i v t),          u,v real constants,

the operator −∂xx+H(q) acts on (u,v) by

    [ −d²+4k²     2kd ]
    [  6kd         3d² ].

To see this remove the phase. Differentiation
becomes ∂x+ik, and the real vector in the
outer product becomes (√2 k,b t). The diagonal
parts use s″=d²(1−2s²)s and
(st)″=d²(1−6s²)st. On input i s t the real
part is 2k(st)′+2√2 k b s t²=2kd s.
On input s the imaginary part is
−2ks′+2√2 k b s t=6kd s t.

This matrix has trace 1+k² and determinant
−3d⁴. Its negative eigenvalue is −y with
eigenvector (1,h). Thus φ is an exact mode
on the line. We next bound the effect of
closing the ring.

## Transfer to the ring

Keep .141<k<.142. Throughout this interval,

    .685<d<.686,       .44<y<.46,       |h|<.33,
    |φ(x)| ≤ 3 exp(−d|x|).

In the notation of [355](../355-dip/PLAN.md#brackets-with-elementary-functions),
the extreme squared radii are A=2k² and
B=1−k²−Δ/2, with C=B+Δ and 0<Δ<10⁻⁶.
The current is k√(BC). At the center Q and q
agree, with derivatives i√(BC/2) and
i(1−k²)/√2. Their derivative mismatch is

    Δ² / [4√2 (1−k²+√(BC))] < 10⁻¹³.

Both profiles stay in the unit disk where
the derivative H of the stationary acceleration
has norm at most two. For 0≤x≤L/2 this gives

    |Q(x)−q(x)| ≤ 10⁻¹³ sinh(√2 x)/√2
                 ≤ 4·10⁻¹⁴ exp(√2 x) < 2.4·10⁻⁶.           (3)

Indeed integrate the difference twice, bounding
its norm by the initial linear term plus twice
the twice-integrated norm. The displayed series
arises by iteration, with the bounded remaining
term tending to zero by the factorial denominator.
Both profiles at −x are the conjugates of their
values at x by uniqueness of the initial value
problem.

The [phase estimate of 355](../355-dip/PLAN.md#brackets-with-elementary-functions)
also gives

    |kL+2 atan(b/a)−2π| < 10⁻⁵.

Indeed atan(b/a)+atan(a/b)=π/2. Therefore the
two limiting vectors a±i b, after putting back
the phases at x and x−L respectively, differ
by less than 10⁻⁵. Their magnitudes are below
one and their angles agree to that tolerance.
For x≥0 put z=L−x. Then

    |q(x)−q(−z)| ≤ 10⁻⁵ + (1−tanh(dx)) + (1−tanh(dz)).    (4)

This estimate matters near the seam where a
copy of φ from the next period is as large as
the original one.

### Bound the residual of the sum

Use the smooth periodic field

    Φ(x)=Σ_{n∈ℤ} φ(x+nL).

The series and its first two derivatives
converge uniformly on the ring by exponential
decay. Applying the ring operator gives

    (M+y)Φ(x)=Σ_n [H(Q(x))−H(q(x+nL))] φ(x+nL).

On the unit disk the norm of H(u)−H(v) is at
most 6|u−v| by expansion, and also at most
three since −Id≤H≤2 Id. Use symmetry to take
0≤x≤L/2. The elementary bounds needed are

    E=exp(−dL)<4·10⁻⁸,       √E<2·10⁻⁴,
    exp(√2 L/2)<6·10⁷,       exp((√2−d)L/2)<10⁴.

* For n=0 use (3) and the decay of φ to
  get at most 18 · 4·10⁻¹⁴ · 10⁴.
* For n=−1 use (3), (4) and |φ(−z)|≤3exp(−dz).
  Since exp(dx)(1−tanh(dx))=sech(dx)≤1,
  the term from 1−tanh(dx) after multiplication
  by exp(−dz) is at most E. For 1−tanh(dz)
  use 2exp(−2dz). The resulting bound is

      18 [(2.4·10⁻⁶+10⁻⁵)√E + E + 2E√E].

* Sum all remaining copies with the operator
  bound three. Their total costs at most
  9E(1+√E)/(1−E) by geometric summation.

These sum to less than 1.2·10⁻⁶ pointwise.
In particular

    ‖(M+y)Φ‖₂ < 7·10⁻⁶.                                   (5)

The copies other than n=0 in Φ have total norm
below .007 by the pointwise bound
6√E/(1−E) and L<26. Also

    ∫_ℝ |φ|² dx = 2(1+h²/3)/d

by substitution of t. Thus ‖Φ‖₂<2. On |x|≤1
we have s≥1−d²/2>3/4 by integrating
−s′=ds tanh(dx)≤d²x on the positive side.
This gives ‖Φ‖₂>1 even after subtracting the
other copies.

### Read off an eigenvalue and a direction

Write Φ=β p+Y with Y L²-orthogonal to p.
On this complement M has nonnegative form
by 359. Pairing (5) with Y gives

    y‖Y‖₂² ≤ ⟨Y,(M+y)Φ⟩ ≤ 7·10⁻⁶ ‖Y‖₂,
    ‖Y‖₂ < 1.6·10⁻⁵.

Since H≥−Id we also have

    ‖Y′‖₂² ≤ ‖Y‖₂² + 7·10⁻⁶ ‖Y‖₂ < (2·10⁻⁵)².

The [pointwise estimate in 359](../359-kicks/PLAN.md#how-much-of-the-kick-acts-in-this-direction)
implies ‖Y‖∞<3·10⁻⁵. At zero the real part
of Φ exceeds .99 from the copy bounds. Thus
β>0 since Re p(0)>0. Also .99<β<2 by the
orthogonal decomposition. Pairing (5) with p
gives

    β |y−σ²| < 7·10⁻⁶.

To use the midpoint constants, differentiate
in k. From d²=(1−3k²)/2 and
y²+(1+k²)y=3d⁴,

    |d′|=3k/(2d)<.32,
    |y′|=(2ky+18k d²)/(2y+1+k²)<1.

Here primes denote derivatives in k only.
Differentiating h(3d²+y)=−6kd yields

    |h′| ≤ [6(d+k|d′|)+|h|(9k+|y′|)]/(3d²+y) < 3.

The pointwise derivative of φ in k is bounded
by |x|(1+|h|+|d′|(1+2|h|))+|h′|<28 on the ring.
Indeed the derivatives of tanh and sech on
the real line are bounded by one. It follows
that

    |y₀−σ²| < 8·10⁻⁶,       ‖φ₀−φ‖₂ < 6·10⁻⁵.              (6)

For the latter use 28·4·10⁻⁷√26. The estimates
here concern the fixed functions in (2).
They require no measured estimate of p.

## Truncate the reading and keep the sign

Write ψ=φ₀ on |x|≤R and zero elsewhere on
the ring. Then

    ‖ψ−βp‖₂ ≤ 4·.51^R + .007 + 6·10⁻⁵ + 1.6·10⁻⁵.

The first term bounds the tail of φ₀ since
the integral of 9exp(−2d₀|x|) outside that
interval on the line is 9exp(−2d₀ R)/d₀,
and exp(−.685)<.51. The other three terms
bound the copies, change in k and orthogonal
component respectively.

At γ=1/2 we have μ<1, |μ₀−μ|<8·10⁻⁶ by
the derivative of μ in σ² and (6). Thus
‖v+μw‖₂≤√2 ε. Also ‖ψ‖₂<2 by the line
integral. With the [growing coefficient of
366](../366-escape/PLAN.md#predictions),

    α=⟨p,v+μw⟩/(λ+μ),

we obtain

    |S−β(λ+μ)α| < (.021+6·.51^R) ε.                        (7)

Indeed use 1.5 in place of √2, add 2·8·10⁻⁶
for the change in μ and .01 for measurement
error. Consequently (1) implies that α has
the sign of S and |α|>2⁻¹⁰ ε, using β<2
and λ+μ<3.

Apply [the checkpoint in 366](../366-escape/PLAN.md#an-explicit-checkpoint)
with D=1, κ=2⁻¹⁰, H=D/κ, C₀=24,
l=1/10, δ=2⁻⁸⁰. Check all five comparisons
there and C₀Dε≤δ². This proves the sign
decision. In particular it applies uniformly
to different errors in the reading at different
launch sizes. The tolerance is for the one
integral and includes any error in implementing
its weights.

### Does the rule ever speak at small R?

For example on the observed region let w=0
and give the unit interval on either side of
zero the same real velocity

    ±j ε/(16√2),      j=1,…,16.

Take zero velocity on the rest of that region.
Allow any unseen state consistent with the
norm bound. On |x|≤1 the real part of φ₀ is

    sech(d₀x) [cos(k₀x) − h₀ tanh(d₀x) sin(k₀x)]
      ≥ (3/4)(1−.142²/2) > 1/√2.

Thus the magnitude of the exact reading is
greater than j ε/16 with the indicated sign.
Even the worst permitted error leaves the
test conclusive if

    j/16 − .01 > .03 + 6·.51^R.                            (8)

This family gives examples within the model.
The sign decision (1) accepts general shapes
and velocities, subject to the stated norm
and reading bounds.

## Checks and challenges before scoring

Use standard Python, integers and fractions.
No pilots or input tables in the calculation.
Take the stated k bracket and the two analytic
error bounds on Δ and phase from 355 as given.
Use at least 128 fractional bits for radical
enclosures and round outwards when limiting
denominators. Tighten uncertain bounds. Keep
all missed predictions. A disagreement or
remaining uncertainty leaves the affected
comparison open.

### Algebra and estimates

Verify the line equation and both columns of
the two-by-two matrix by polynomial identities.
For this check treat d and k as variables and
use √2 k b=2kd and b²=2d². Take the two
components of q after removing the phase and
divide their equations by √2. They correspond
to k and d t. Use 1−|q|²=k²+2d²(1−t²).
Check the determinant and trace with
2d²=1−3k². Use polynomial coefficients in
the driver. For the checker use exact values
on a grid, with d,k,t independent. After the
phase is removed and the common factor s
divided out for the matrix, all identities
in these variables have degree at most four
in each. Use at least five distinct values
per variable, and check the trace substitution
separately.

Independently check the numerical margins
through (7), including bounds for k,d,y,h
and their derivatives, both error terms in
(3) and (4) as used in (5), all three
contributions to (5) and the five checkpoint
inequalities of 366. Use 25/8<π<22/7 and
1.414<√2<1.415. The exponential bounds can
use rational Taylor series on positive
arguments. For the driver use full arguments
and a geometric bound with the ratio of the
first omitted term to the last included term
when below one. For the checker divide the
argument by 64, use twice the first omitted
term for the tail below 1/2, then square back.
The PDE and operator arguments need proof
review.

### Rate brackets

Use γ=2^j for j=−6,…,6 in order. First bound
y₀−8·10⁻⁶ from below and y₀+8·10⁻⁶ from
above by rounding each out to billionths.
Call these bounds u and v. With

    R(x)=(γ+√(γ²+4x))/(2x)

as in [366](../366-escape/PLAN.md#how-much-does-the-positive-scalar-function-buy),
round R(v) down and R(u) up to billionths.
In `spectrum.csv` store j and those four
integers in billionths in order, u,v,R(v),R(u).
The driver uses integer square roots. The
checker verifies both y₀ comparisons via
y₀²+(1+k₀²)y₀−3d₀⁴=0, and the R comparisons
via x R²−γR−1=0, using signs at adjacent
grid points. Require positive ordered brackets
and the new coefficient intervals strictly
inside the old intervals of 366.

Predict the width in σ² below .000017.
At each damping predict a reduction in width
for 1/λ by a factor above **20,000** from
366. Recompute the old lower and upper bounds
R(.491) and R(.16) with the same outward
rounding. Compare the rounded widths for
these predictions, including the .0001
prediction at γ=1/2.

### Short readings

For integer R=1,…,12 in increasing order,
store in `windows.csv` R, the factor multiplying
ε in (1) as an exact reduced fraction, the
smallest j passing (8) or −1 if none, and
the number of passing j. Test every j in
the driver. Check the threshold by a recurrence
for its variable part in the checker, using
the strict integer cutoff after multiplying
(8) by 16. Require the counts nondecreasing.

Predict success for j=16 first at R=3,
for j=4 first at R=5 and for j=1 first at
R=9. Failure of this conservative comparison
leaves the actual signal open. No optimality
claim for the radius is intended. Check
every entry and both row counts, 13 and 12.
