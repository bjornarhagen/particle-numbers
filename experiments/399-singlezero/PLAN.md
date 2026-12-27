# 399 · Was there exactly one zero?

The [finite launch in 395](../395-oneleft/)
starts with two turns. Its endpoint tests
ask whether it has one left forever. Even
if the answer is yes, the net count could
hide extra zeros. Can we count every zero
in continuous space and time, and allow
errors that break reflection symmetry?

## Predictions

Use (1) in [395](../395-oneleft/PLAN.md#launch-and-predictions).
Keep its damped equation on the same 16π
ring and allow additions f,g to the initial
field and velocity respectively. Take any
smooth periodic complex f,g satisfying

    max(‖f‖∞, ‖f_x‖∞, ‖g‖∞) ≤ δ=2⁻⁶⁰.

No parity, phase or Fourier restriction
is imposed. Include the exact launch.

* Predict **exactly one zero in all future
  space and time**, with invertible real
  derivative from (t,x) to (Re u,Im u).
  It occurs at x=0 for the exact launch.
* For the entire class predict that this
  zero occurs before time 6, with winding
  +2 before it and +1 after it. We aim
  to locate it to better than 10⁻¹⁰ in
  both time and position, measuring position
  from 0 around the shorter side of the ring.

These predictions require the detailed
verification in 395 and the additional
checks below. They concern a neighborhood
of one finite launch. They leave the
stationary-wave limit of [392](../392-crossover/)
open. The tolerance is a sufficient one.

## What we use from 395

Use the polynomial W of 395 on each of
the 160 steps of length 1/8 from 0 to 20.
Use its [step and endpoint tables](../395-oneleft/PLAN.md#step-and-endpoint-records)
and unmodified deterministic `series.py`.
We require the full independent audit there,
including every coefficient recurrence,
trace and residual. Exact integer arithmetic
and fixed rounding give a unique sequence
from those inputs. Replaying it gives the
same witness. No new pilot or other input
table is used.

Keep S=5·2⁹⁶, P=18, M=192. On step n write

    τ=8t−(n−1),      W=Σ_{a,m} w[a,m] τ^a exp(imx/8)/S.

Let e=u−W and z=e_t+e/4. As in 395 take

    Y²=∫ [ |z|²+|e_x|²+(7/4)²|e|² ] dx.

Use the coarse radius test |W|≤13/8 in
every step. With the stored residual terms
E₀,E₁,E₂ the **pointwise** residual of W
has magnitude at most

    r_n=(E₀+E₁+64E₂)/(64 S³).

This follows from (4)–(6) in 395 before
the spatial L² bound. Round upper bounds
y_n,k_n up to multiples of 2⁻⁹⁶ at each
step, using the new y_n for k_n. Start at
y₀=32δ, k₀=3δ. Use

    y_n ≥ (9/8)(y_{n−1}+r_n),
    k_n ≥ k_{n−1}+y_n+r_n/8.                               (1)

Here and below take the least grid point
allowed by the displayed inequality.

### Why the errors control the derivatives

Initially Y≤32δ since |z|≤5δ/4, both |e|
and |e_x| are at most δ and 16π<52. Then
Y≤y_n through step n by (2) of 395, as
long as the successive bounds stay strictly
below 1/256. Also |e|≤y_n everywhere.

The two quantities q_±=z±e_x start with
magnitude at most 3δ. Let F(w)=(1−|w|²)w
and let R be the residual of W. Then

    (∂t∓∂x) q_± = −q_±/4 + e/16 + F(u)−F(W)−R.

The derivative of F on the line between
these two fields has norm bounded by
max(1,3(13/8+1/256)²−1)<7. Hence the
terms after −q_±/4 total at most 8y_n+r_n.
Integrate along the two straight characteristics
with slopes ±1, using the nonincreasing
damping multiplier. Both q_± are continuous
across steps and have magnitude at most k_n
through step n. It follows that

    |e_x|≤k_n,        |e_t|≤k_n+y_n/4.                     (2)

### Why a zero is necessary

Our initial field stays within δ of a
two-turn wave with minimum .075. At time
6 the real part at x=0 is negative by
(7) of 395 and the new error bound. This
last fact by itself need not force a zero
when the errors break symmetry.

At time 20 use (8) of 395 and y₁₆₀<1/256.
Multiplication of the true wave by
−exp(−ix/8) gives positive real part
everywhere, so its original winding is +1.
Use the reference energy bound E_ref from
395 and require

    (√E_ref+2y₁₆₀)² < .939.

This is the same energy estimate and barrier
as in 395. No zero can occur from time 20 on.
By invariance of winding under a continuous
deformation avoiding zero, at least one zero
must occur between launch and time 20.

## Exclude whole rectangles at once

Use reflection only for W. Its real
coefficients give W(t,−x)=conj W(t,x).
A magnitude lower bound checked for W on
0≤x≤8π holds on the full ring by reflection.
It applies to u with uniform loss y_n
whether or not u has that symmetry.

For each step form five nonnegative integer
sums. In the following list multiply each
weight by |w[a,m]| and sum over all a,m.

| Name | Weight | Uniform bound |
| --- | ---: | --- |
| B | a | ‖W_t‖∞≤8B/S |
| A | abs(m) | ‖W_x‖∞≤A/(8S) |
| D | a(a−1) | ‖W_tt‖∞≤64D/S |
| C | a abs(m) | ‖W_tx‖∞≤C/S |
| H | m² | ‖W_xx‖∞≤H/(64S) |

Use dyadic grids T=2¹³ and X=2¹⁸. A
rectangle in one step has integer edges

    i≤T τ≤j,       l≤X x/(8π)≤r,
    0≤i<j≤T,       0≤l<r≤X.

At its center store the real and imaginary
parts of W to within θ=2⁻⁴⁰ in each component.
Write Z for the larger absolute **stored**
component in field units. The maximum changes
from the center due to time and space are
bounded respectively by

    L_t=B(j−i)/(2TS),       L_x=11 A(r−l)/(7XS).

Indeed the spatial half-width is 4π(r−l)/X
and π<22/7. Exclude the whole rectangle,
including all boundaries and its reflection,
if

    Z > θ+y_n+L_t+L_x.                                      (3)

Start at the whole half-ring and full step.
If (3) fails, bisect the coordinate with
the larger change bound, choosing space on
a tie. If that coordinate has width just
one grid unit, bisect the other. When both
have width one and (3) fails, keep the
rectangle as unresolved. This always gives
a finite cover. No differential equation
estimate relies on point sampling alone.

## Use one box around all remaining possibilities

Take the smallest closed interval [t₀,t₁]
containing the times of all unresolved
rectangles from all steps. Let b be the
largest of their upper spatial edges r.
Use

    ℛ=[t₀,t₁] × [−8πb/X,8πb/X],     ρ=176 b/(7X).

We require a nonempty unresolved set and
b<X. Then ℛ is convex in this chart and
all zeros lie in it. Work on each step
whose intersection with [t₀,t₁] has
positive length. This includes endpoints
by continuity of W and its first derivatives.
Call that intersection's midpoint t_c and
half-length h. At x=0, W_t is real and W_x
is imaginary for every time. Evaluate at
(t_c,0) exactly. Form

    p_n=−Re W_t(t_c,0)−64hD/S−ρ C/S−k_n−y_n/4,
    q_n= Im W_x(t_c,0)−h C/S−ρ H/(64S)−k_n,
    a_n=ρ H/(64S)+k_n,        b_n=ρ C/S+k_n+y_n/4.

Take p,q to be the respective minima of
p_n,q_n and a,b′ the maxima of a_n,b_n.
The derivative bounds, (2) and the mean
value theorem give throughout ℛ

    Re u_t ≤ −p,      Im u_x ≥ q,
    |Re u_x| ≤ a,     |Im u_t| ≤ b′.

The cross terms for W vanish on the axis
at every time, which is why a_n and b_n
need only the spatial half-width. Require

    p>0,      q>0,      pq>a b′.                            (4)

Every real two-by-two matrix with the
indicated entry bounds has negative
determinant. These bounds persist on
averaging along any segment in ℛ. By
integration along the segment, two distinct
points in ℛ therefore cannot have the same
image under u. Together with existence
this proves a unique transverse zero.
For the exact launch, symmetry then forces
x=0 since b<X. The same estimates hold
for W itself, including absence of zeros
outside ℛ through time 20.

### Locate the zero more accurately

Since W(t,0) is real and changes sign
before time 6, W has exactly one zero in
this region, at some (t_*,0) in ℛ. Bracket
t_* on the grid of spacing 2⁻⁴⁸ in physical
time using exact integer signs on the axis.
Use consecutive grid points of positive and
negative value or a single point of exact
zero. The sign order follows from uniqueness
and the initial positive value.

Let Y₀ be the largest y_n over steps used
in (4). For a true zero (t,x) in ℛ the
value of u at (t_*,0) has magnitude at
most Y₀. The same segment argument gives

    p |t−t_*| ≤ Y₀+a |x|,       q |x| ≤ Y₀+b′ |t−t_*|.

Thus

    |t−t_*| ≤ Y₀(q+a)/(pq−a b′),
    |x| ≤ Y₀(p+b′)/(pq−a b′).                               (5)

These bounds apply to every allowed launch,
even when symmetry fails in the initial
field and velocity separately.

## Finite checks and challenges before scoring

Use standard Python, exact integers and
fractions with the directed rounding given
below. The earlier tables are known. The
new rectangle tests and derivative margins
have had no pilots. Compare headers, order,
row counts and every stored field. Keep
misses including equality on strict forecasts.
Failed requirements or disagreements leave
the affected conclusions open. The analysis
requires proof review.

Use the three files from 395 at their
sibling study path, or the same files
beside the script in an isolated run.
The detailed check depends on the completed
395 certificate. Require all 160 earlier
coarse steps to have passed. Check both
cuts from its endpoint table, including
(7) and (8) there. Recompute the terminal
energy bound and compare as in 395 with
the new y₁₆₀. In replay check the coefficient
sizes, exact joins, both endpoint traces and
at least the earlier V in every step.

### Tables and numerical predictions

Save the leaves of the partition in
`boxes.csv`, in increasing step order and
within each step by visiting the lower
child first at every split. Give step
n, i,j,l,r, two signed integer center
components in units of θ, and flag 1 for
excluded or 0 for unresolved. Require (3)
exactly for flag 1. For flag 0 require
both widths one. Require coverage with no
overlaps of interiors. Predict fewer than
50,000 leaves in all, and some unresolved.

In `errors.csv` give one row per step in
order. Include

* n, upper y_n and k_n in units of 2⁻⁹⁶,
  B,A,D,C,H, leaf and unresolved counts,
* the two integer edges of the intersection
  with [t₀,t₁] in units of T τ, the global
  spatial edge b, then Re W_t(t_c,0) and
  Im W_x(t_c,0) multiplied by 8S(2T)^P.
  Use five zeros on rows with no time
  intersection of positive length. The
  scaling clears all denominators because
  the local midpoint has denominator
  dividing 2T,
* both endpoints of the time bracket of
  t_* multiplied by 2⁴⁸. Save these two
  on the first row alone, using zeros
  on later rows.

Require all y_n below 1/256 and predict
y_n<10⁻⁸ and k_n<10⁻⁷ throughout. Predict
[t₀,t₁] strictly inside (0,6), with length
below 1/32, and ρ<1/1024. Require (4).
Predict p>.01 and q>.2. Require the
time bracket of t_* inside [t₀,t₁].
Predict the interval obtained by expanding
it on both sides by the first bound in (5)
has length below 10⁻¹⁰, and twice the
second bound is below 10⁻¹⁰ too.

If no unresolved rectangle occurs, use
zero placeholders for the intersection
and root fields, marking the discrepancy.
If other checks fail, retain the cover
and the measured bounds even if a valid
location cannot be inferred.

### Driver enclosures

At a rectangle center τ=(i+j)/(2T) first
evaluate the time polynomial for each mode
exactly, with common denominator S(2T)^P.
For the spatial angle use

    cos(πd/(2X)),        d=m(l+r)

and replace d by X−d for the sine. Use
periodicity and reflection to reduce every
argument to an index from 0 through X,
keeping the cosine sign. At the two endpoints
use 1 and 0 exactly. Otherwise use

    cos α=√((1+cos(2α))/2)

on [0,π/2], doubling the index recursively.
This terminates since X is a power of two.
Use integer square roots and round outward
to multiples of 2⁻¹²⁰. Intersect with
[−1,1] at each step. Cache values. Bound
both signed sums by interval arithmetic.
Round the midpoint of each component to
the nearest multiple of θ, ties upward.
Require the interval to lie within 3θ/4
of the stored estimate. If necessary double
the trigonometric precision and recompute.
Use these stored estimates in (3).

Find the root bracket by integer bisection
over [0,6]. Evaluate W(t,0) at dyadic times
by summing modes before evaluating the time
polynomial. For the derivative columns use
the two exact sums at τ=(i+j)/(2T) with
i,j now the intersection edges,

    W_t = 8 Σ a w[a,m] τ^(a−1)/S,      a≥1,
    Im W_x = Σ m w[a,m] τ^a/(8S).

### Independent checks

The default checker reads both new tables
and both tables from 395. Check (1) by
adjacent grid points, the two cut tests,
the leaf inequalities and tree order, and
rebuild the hull and (4)–(5) from the
stored data. Verify complete coverage by
joining siblings back to their parent,
including the subdivision rule. For an
independent check sum the rectangular
areas in each step. This check assumes
the stored center values and derivatives.

**Full verification needs `--details`.**
Replay W. Recompute all five coefficient
sums. Evaluate the derivative columns by
Horner recurrence, including a simultaneous
derivative for time. Check the root bracket
by exact evaluation at both claimed times.
Check signs directly for successive grid
points or exact equality for a singleton.
For the center estimates evaluate the time
polynomials by Horner recurrence. Check
the two stored components to within θ by
the independent procedure below, including
its error allowance. Check every leaf.

For the spatial angle α=π(l+r)/(2X), use

    π₀=3141592653589793238462643383279502884/10³⁶.

Verify π₀<π<π₀+10⁻³⁶ using
π=4 atan(1/2)+4 atan(1/3), from tangent
addition, and alternating sums through
powers 159 and 161. Replace π by π₀ and
round the resulting angle down to a multiple
of 2⁻¹²⁰, obtaining β. Then |β−α|<3·10⁻³⁶.

Approximate exp(iβ) by its series through
degree 80. Start at 1. Obtain term j by
multiplying the last by iβ/j, rounding
each component down to multiples of 2⁻¹²⁰.
Each local error is below 2·2⁻¹²⁰. Its
effect summed over all subsequent terms
including itself is at most exp(4) times
as large by the factorial denominators.
The Taylor remainder is at most 4⁸¹/81!
by integration along the real angle.
Thus the total error for exp(iα) is below
2⁻¹⁰⁰, using exp(4)<81.

Obtain harmonics through M by successive
multiplication by the approximate first
harmonic, rounding each component down as
above. Use conjugation for negative indices.
The error at m+1 is bounded by 1+2⁻¹⁰⁰
times that at m plus 2⁻¹⁰⁰+2·2⁻¹²⁰.
Through m=192 this is below 2⁻⁹⁰ by the
geometric sum. Since the coefficient sum
in field units is at most 2(P+1)(2M+1),
allow 2⁻⁷⁵ overall in the field estimate
with exact remaining sums. Verify these
error budgets arithmetically.

Use standard Python on one CPU. Cache
harmonics and shared time evaluations as
useful. Expect minutes for the full checks
including replay. No new compilation or
saved polynomial files are needed.
