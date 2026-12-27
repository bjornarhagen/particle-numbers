# 449 · One late zero, even with steep errors?

At half weight [443](../443-equal/)
found two turns at time 28 and
one at 32. The second short arrow
changed sign. Between these
observations, could the wave
have lost a turn, gained it back
and then lost it again?

We predict **exactly one zero**
on the ring throughout the complete
motion. At finite launches we will
also ask how well the tiny energy
error of 443 controls the place
and time of the loss, even if
we have no pointwise limit on
the slopes.

## Classes and predictions

Keep [443's notation, equation,
launches and clock](../443-equal/PLAN.md#predictions-and-limits).
Time zero is the handoff of
[440](../440-midpoint/). On the
ring of length 16π solve

    u_tt+u_t/2=u_xx+(1−|u|²)u.

Take the complete motion with
equal weights, or a finite launch
as in [443, (3)](../443-equal/PLAN.md#late-motion-and-permanent-count).
Thus for the latter use

    T≥120,     ℓ=log(16)/λ,    t₀=−T+ℓ,
    (u−Q,u_t)(t₀)=L(t₀,a)+(f,g),        |a−.5|≤2⁻⁷²,
    Y(f,g)≤2⁻⁶⁴ exp(−ΛT),
    Y²(f,g)=∫ [ |g+f/4|²+|f_x|²+(9/8)² |f|² ] dx.             (1)

Here Q is the stationary double
dip, L the two growing states
with the chosen weights and rates
λ,Λ as in 443. The integral uses
the full ring. Measure distance in
position around the shorter arc.

We need [440's full certificate](../440-midpoint/)
and [443's detailed replay](../443-equal/PLAN.md#independent-checks).
Our predictions concern all time
for the complete wave, or the whole
future from t₀ in the finite case.

1. For both classes, predict one
   common time interval of length
   below 10⁻⁵ within (28,32) that
   contains **every** zero. Predict
   every zero is within 5·10⁻⁶ of
   x=8π. At least one zero must
   occur for each wave. Allow
   arbitrary H¹×L² launch errors
   in (1), even without reflection.
2. Predict exactly one transverse
   zero of the complete wave, at
   x=8π. Predict exactly one transverse
   zero also for finite launches
   (1) with f in C¹ and g continuous,
   assuming both signs satisfy

       ‖g+f/4±f_x‖∞ ≤ R exp((T−120)/4),     R=10¹².           (2)

   Test R=10¹⁴ as a separate,
   stronger challenge. With these
   uniqueness conclusions the winding
   is +2 before that zero and +1
   after it. With reflection the
   site is again exactly x=8π.

The size in (2) refers to incoming
derivatives, in the position and
time units of the equation. It does
not permit a large launch in the
norm Y. A simple sufficient condition
is that ‖g‖∞, ‖f_x‖∞ and ‖f‖∞
are each at most one third of the
right side, **in addition to** (1).

For example at T=120 already
Y<2⁻¹⁴³. Either combination
g+f/4±f_x has squared L² norm
at most 2Y². Thus even one such
peak above 10¹² in magnitude
can occupy total length at most
2·2⁻²⁸⁶/10²⁴. Very narrow continuous
peaks can still occur. Take f=0
and a velocity bump of height R
at T=120 on a sufficiently short
arc. Its squared integral is at
most R² times the length of the arc.
We give sufficient thresholds only.
The general energy bound alone
will be used for confinement,
with no claim of uniqueness there.

## When and where to look

The complete motion has no zero
through t=0 by [440, (9)](../440-midpoint/PLAN.md#from-residual-to-error).
It has winding +2. On [t₀,0] each
finite launch has the same winding
and stays nonzero, by [443, (5)](../443-equal/PLAN.md#two-starting-error-bounds).
At time 40 both classes have winding
+1 and a positive lower bound on
length for all future times, by
[443's two tests](../443-equal/README.md#from-the-return-to-a-permanent-count)
and the neck inequality. Thus every
motion must have a zero in (0,40).
In fact the two measured windings
at 28 and 32 already force at least
one in (28,32). The H¹ state gives
a continuous field, so winding is
invariant throughout any time interval
without a zero.

Use the same polynomial W(t,x)
and residual

    E=W_tt+W_t/2−W_xx−(1−|W|²)W

as [443](../443-equal/PLAN.md#use-the-same-polynomial-steps-as-395),
steps n=1,…,320 of length 1/8.

Take its **finite** upper bound
yₙ=finite96/2⁹⁶ for both classes.
The larger initial allowance also
covers the complete wave. On step n

    |u−W|≤yₙ<1/32,      |W|≤2,
    |E|≤Uₙ=(e0+e1+64 e2)/(64 S³),        S=5·2⁹⁶.             (3)

Use physical coordinate ξ=x−8π
around the second dip, with one
lap represented by −8π≤ξ≤8π.
In [399's cover](../399-singlezero/PLAN.md#exclude-whole-rectangles-at-once)
use

    W(t,8π+ξ)=Σ_{j=0}^{18} Σ_{m=−192}^{192}
               w[j,m] τ^j exp(imξ/8)/S,       τ=8t−(n−1),

multiplying **every** original
coefficient for mode m by (−1)^m
to obtain w. Advance the steps in
the original coordinate. Apply
the sign only when examining a
polynomial. The field, physical
velocity and spatial derivative
agree at the joins.

### Spatial and time cover

Keep the exact five sums B,A,D,C,H
of 399. Each weights |w[j,m]| by
j, |m|, j(j−1), j|m|, m² respectively.
The resulting sup bounds on W_t,
W_x,W_tt,W_tx,W_xx are

    8B/S,      A/(8S),      64D/S,      C/S,      H/(64S).

The coefficients are real, so
W(t,8π−ξ)=conj W(t,8π+ξ).
It suffices to cover 0≤ξ≤8π for W.
Use grids F=2¹³ in τ and X=2¹⁸
in ξ/(8π), so F plays the role
called T in 399. For each rectangle

    i≤F τ≤j,      l≤X ξ/(8π)≤r

take the larger absolute component
Z of the stored center value in
field units. With component error
θ=2⁻⁴⁰, exclude the rectangle if

    Z > θ+yₙ+B(j−i)/(2FS)+11 A(r−l)/(7XS).                   (4)

This includes the boundary and
the reflected rectangle. It follows
from the derivative bounds, (3)
and π<22/7, with no symmetry
needed of u. Follow exactly 399's
bisection rule from the full step
and half-ring. Bisect the side with
larger estimated change in (4),
space on a tie, using the other if
that side has width one. Keep any
unexcluded cells with both widths
one as unresolved.

Take the smallest closed time
interval I containing all unresolved
cells, and b the largest upper
spatial edge r among them. Require
a nonempty set, I strictly inside
(28,32) and b<X. Reflect to form
one convex rectangle

    ℛ=I × [−8πb/X,8πb/X],        ρ=176b/(7X)>8πb/X.

This contains every zero of u.
It also contains every zero of W
on [0,40].

## A lower bound between any two points

Work with the reference W **alone**
first. In each step meeting I
over positive time, take t_c and h
to be the midpoint and half-length
of the time intersection. At ξ=0
the time derivative of W is real
and the spatial derivative imaginary.
Form

    pₙ=−Re W_t(t_c,8π)−(64hD+ρ C)/S,
    qₙ= Im W_x(t_c,8π)−(hC+ρ H/64)/S,
    aₙ=ρ H/(64S),       bₙ=ρ C/S.

Use minima p,q of the first two
bounds and maxima α,β of the last
two respectively. As in [399](../399-singlezero/PLAN.md#use-one-box-around-all-remaining-possibilities)
use the vanishing cross terms on
the axis for every time.

Thus throughout ℛ, including
the step joins,

    Re W_t≤−p,    Im W_x≥q,    |Re W_x|≤α,    |Im W_t|≤β.

Require p,q>0 and Δ=pq−αβ>0.
For any segment in ℛ with elapsed
time s and displacement d, write
A+iB for the change of W along it,
reusing these two letters locally.
Integrate the matrix of first
derivatives along the segment.
Its average has the same entry
bounds, with the first diagonal
entry negative and the second
positive. Thus

    p|s| ≤ |A|+α|d|,       q|d| ≤ |B|+β|s|.

Multiply the first inequality by
q and the second by α and add.
Do the same with factors β,p.
This gives

    Δ |s| ≤ q|A|+α|B| ≤ √(q²+α²) |A+iB|,
    Δ |d| ≤ β|A|+p|B| ≤ √(p²+β²) |A+iB|.                     (5)

Hence W is injective there, with

    |A+iB| ≥ σ max(|s|,|d|),
    σ=Δ/max(√(q²+α²),√(p²+β²)).                             (6)

The same lower bound holds for
every derivative matrix on ℛ,
by identical inequalities without
averaging. Its determinant is
negative since the product of
the diagonal entries is at most
−pq, with a cross product of
magnitude at most αβ.

### Locate all zeros, including those of rough solutions

The reference W is real on the
axis ξ=0. Require its values there
to be positive at 28 and negative
at 32. It has a zero (t_*,0) in
the translated coordinates. By
(4) and (5) this is its only zero
during [0,40]. Bracket t_* by
exact signs on the grid in 399
with spacing 2⁻⁴⁸.

Let Y_* be the maximum yₙ in the
steps used for (5). For **any**
zero (t,ξ) of u, |W(t,8π+ξ)|≤Y_*.
Use (5) on the segment to (t_*,0)
to obtain

    |t−t_*| ≤ Y_* √(q²+α²)/Δ,
    |ξ|     ≤ Y_* √(p²+β²)/Δ.                                 (7)

This only needs the pointwise
field error on u. It uses the
derivative of W between the two
points. The original estimate in
[399, (5)](../399-singlezero/PLAN.md#locate-the-zero-more-accurately)
used the derivative of u, which
(1) alone need not bound at a
given point.

## When there can be only one zero

Use continuous first derivatives
now. These hold on the complete
motion by [440, (10)](../440-midpoint/PLAN.md#from-residual-to-error)
and [443, (10)](../443-equal/PLAN.md#test-the-velocity-forecast-without-a-time-grid-gap),
continuing the characteristic
formula through 40. In the finite
class assume (2) with the stated
C¹ and continuous data. The same
formula gives continuous first
derivatives on every finite interval.
Indeed the incoming data are
continuous and the source is a
continuous function of the field,
with one-sided limits when using
an approximation piece by piece.
Integrating the transport equations
gives continuous representatives
also at joins. The distributional
derivatives of the field then agree
with those continuous functions.

For a pair of differences v,v_t put

    z_±=v_t+v/4±v_x,      Φ(w)=(17/16)w−|w|²w.

For the difference between any
two solutions u,u_* before the
handoff, v=u−u_*,

    (∂t∓∂x)z_±=−z_±/4+Φ(u)−Φ(u_*).

After the handoff take v=u−W.
Replace u_* by W on the right
and subtract E.

### Damping the incoming peaks

Take u_* to be the complete motion
on [t₀,0]. Apart from the error
(f,g), each initial z_± has magnitude
below ten. To check this, compare
the two prescribed linear terms
[L in 443](../443-equal/PLAN.md#predictions-and-limits).
Each exact growing field and its
spatial derivative are bounded by
five by [440, (4)](../440-midpoint/PLAN.md#narrow-the-input-errors).
The rates are below one half.
Thus each linear combination has
characteristics bounded by

    5(1/2+1/4+1)/16 < 1,

since both exponential factors are
at most one and the weights sum
to one. The higher part of
[440's comparison field](../440-midpoint/PLAN.md#a-finite-proposal-with-two-small-variables)
contributes at most

    .17(10+1/4+28)<7

as in [443, (4)](../443-equal/PLAN.md#two-starting-error-bounds).
The remaining error costs less than
10⁻¹⁷ by 440.

Throughout this interval the fields
have length below 1.2, so the
derivative norm of Φ is below
eight. The [uniform error of 443,
(5)](../443-equal/PLAN.md#two-starting-error-bounds)
gives |v|≤2·10⁻¹⁹ exp(λt).
Hence the forcing on the incoming
characteristics from t₀ up to time
zero costs at most

    8·2·10⁻¹⁹/(λ+1/4) < 3·10⁻¹⁸

by integrating with the damping
factor exp(t/4). Add the complete
error against W at t=0, which
costs less than 10⁻¹⁷ by [440,
(3)](../440-midpoint/PLAN.md#save-the-cut-for-a-later-experiment).
Give these two terms a total
allowance of 2·10⁻¹⁷.

The remaining initial term
continues to decay after time
zero. On ℛ, where t>28 and ℓ<6,
it costs less than

    [10+R exp((T−120)/4)] exp(−(T−ℓ+t)/4)
       ≤ (10+R) exp(−35.5) < (10+R)·2⁻⁵¹.                     (8)

Here 51 log 2<51·.694<35.5 by
the log series in 440. This gives
an allowance below .0009 at the
first challenge and .045 at the
second. The large possible slope
at earlier times does not enter
the confinement argument (7).

### Bound the derivative error for every segment

Use 443's recurrence (10) with the
larger initial allowance and the
finite yₙ from (3). Round upward to
a multiple of 2⁻⁹⁶ at each step,

    k₀=up₉₆(2·10⁻¹⁷),
    kₙ=up₉₆[kₙ₋₁+(12yₙ+Uₙ)/8].                               (9)

Indeed |Φ(u)−Φ(W)|≤12yₙ by (3).
Dropping damping for this forcing
and the residual only increases
the bounds. Put K equal to the
largest kₙ on the steps used for
(5). On ℛ each z_± for v=u−W
is bounded by K+P where

    P=0                   for the complete motion,
    P=(10+R)·2⁻⁵¹         for each finite challenge.

For any real s,d,

    s v_t+d v_x
        = [(s+d) z_+ + (s−d) z_−]/2 − s v/4,
    |s v_t+d v_x| ≤ (K+P+Y_*/4) max(|s|,|d|).

Here |s+d|+|s−d|=2 max(|s|,|d|).
Integration gives the same bound
on the difference in v between
the ends of every segment in ℛ.

Test separately for each of the
three P values

    K+P+Y_*/4 < σ.                                             (10)

Whenever this passes, (6) implies
injectivity of u on ℛ. Its derivative
is invertible too. The same holds
for the derivative along the straight
interpolation W+θv, 0≤θ≤1, since
the bound on θv is no larger. Thus
the determinant for u from (t,ξ)
to (Re u, Im u) is negative as
for W. Existence and confinement
now imply exactly one transverse
zero. The indicated winding values
follow by continuity on either
side and the endpoint counts in
443. With reflection the unique
zero must be at ξ=0 since b<X.

This proof tests sufficient conditions.
A failed peak challenge leaves the
other two checks and the confinement
of rough solutions independent.

## Finite controls before scoring

Use exact integer and rational
arithmetic in standard Python, one
CPU. No pilot. Keep all grids and
forecasts fixed. Require **all**
earlier controls of 440 and 443,
including the default checks and
both full replays. These are proof
prerequisites. They are run separately.

### Five dependencies

Use files at their linked paths
or copied unchanged beside the
programs under these names.

* [handoff.csv](../440-midpoint/handoff.csv)
  and [steps.csv](../443-equal/steps.csv).
  Check SHA-256 in that order,

      5e100c9c5d05c1e6203a8e5d657c8fa3f76dbc1d20a2b794c1b84c1282fd5fe4
      327c44efdf2471f1cc93695a8d88f1dee1a65d34a1fbc73e2053215ca3cd454b

  Check [443's order, headers and
  integer fields](../443-equal/PLAN.md#finite-controls-before-scoring)
  with 385 and 352 rows respectively.
  The handoff has columns case,m,
  field,step_velocity with case zero,
  m from −192 through 192. Its
  velocity entries are physical
  velocities divided by eight on
  the same grid as field.
* [series.py](../395-oneleft/series.py)
  for the same polynomials as in
  443. Use its packing checks and
  `propose` for each step, with
  M=192, degree 18, S=5·2⁹⁶.
  Require the starting pair, exact
  joins, size |w[j,m]|≤2S and
  443's v column equal to the sum
  of |w[j,m]| over j≥1 in every
  replayed step. Use the unshifted
  polynomial for computing the next
  step by summing at τ=1, with
  its derivative in τ for the
  next step_velocity.
* [singlezero.py](../399-singlezero/singlezero.py)
  for the existing weights and
  bisection code, and
  [check.py](../399-singlezero/check.py)
  under the local name `check399.py`
  for the independent tree, component
  and coefficient checks.

Use just the first 320 steps.
Require 0<cap≤2S and both radius
columns positive and below 1/32
after scaling at each of these
steps, complete96≤finite96, and
nonnegative residual entries. Use
the saved finite96 column directly
for yₙ in (3),(9). The archived
443 replay certifies those inputs.
Test the constants for (8)–(9)
in each program, using λ>.46645
from 443 and 440's series for log(16)
or an independent rational bound
on log 2. Verify k₀ and (9) by
adjacent grid points in the checker.

### Two tables

Write `boxes.csv` with integer
fields

    n i j l r real40 imag40 clear

for the leaves of the tree from
(4). Use increasing n and lower
child first in every split as in
[399](../399-singlezero/PLAN.md#tables-and-numerical-predictions).
Give the signed center components
in units 2⁻⁴⁰. Require clear=1
exactly when (4) passes and clear=0
otherwise. A zero flag requires
both widths one.

Write `errors.csv` in step order
n=1,…,320 with integer fields

    n y96 k96 b a d c h leaves unresolved start stop edge dt dx lo48 hi48

Use yₙ,kₙ from (3),(9) in units
of 2⁻⁹⁶, followed by B,A,D,C,H
and the total number of leaves
and number unresolved on this step.
In particular k96 excludes the
separate term P from (8).

Keep 399's remaining units. Give
start,stop as the intersection edges
of I with this step in units of F τ,
edge=b, and dt,dx as Re W_t, Im W_x
at (t_c,8π) multiplied by 8S(2F)¹⁸.
Use five zeros when the intersection
has no positive length. Give the
two root bracket endpoints in units
of 2⁻⁴⁸ on the first row, zero
on all later rows. Require ordered
consecutive ticks of strictly positive
then strictly negative reference
value or one tick repeated for
exact equality. Require this bracket
inside I.

### Further forecasts and handling of misses

Predict fewer than 75,000 leaves
in all, with some unresolved,
|I|<1/32 and ρ<1/1024. Predict
p>.05, q>.3 and σ>.045. Compare
these separately from p,q,Δ>0
and the three tests (10).

For the time window take the root
bracket length plus twice the first
allowance in (7). For position use
twice the second allowance. Predict
each full width strictly below 10⁻⁵.
Test the exact inequalities with
positive quantities before squaring.
Round only for display, outward
with 18 decimal places in the
detailed report. For the time
endpoints first widen both sides
of the bracket by the first allowance
in (7).

Keep all misses including ties
on strict predictions. If there
is no unresolved cell, use zeros
for the five intersection fields.
If the two axis signs at 28 and 32
fail, use zeros for the two root
fields. Mark such discrepancies
and retain the cover and other
available data. A failed prerequisite,
nonpositive required denominator
or disagreement leaves the dependent
claims open. Keep the width forecasts
separate from uniqueness, the
complete case separate from the
finite cases and R=10¹⁴ separate
from R=10¹².

### Independent routes

In `latezero.py` apply the [399
driver enclosures](../399-singlezero/PLAN.md#driver-enclosures)
in ξ, with the same sign reductions,
recursive dyadic cosine bounds,
120 initial bits, midpoint rounding
and 3θ/4 test. Sum the translated
modes at each time degree for
the axis bracket and derivatives,
using powers of the rational time.
Bisect on [28,32] by integer signs.
Check (7) and (10) using the two
squared numerators of (7) and Δ².

In `check.py` read both tables and
both input tables, check all headers,
indices, row counts, recurrences and
forecasts. Verify the tree by joining
siblings, checking split directions,
areas, order, counts and all leaf
inequalities. Rebuild ℛ from the
full list of unresolved cells.
Check the intersection fields and
all error transfers. For (7) and
(10) compare squares using the two
rows (q,α)/Δ and (β,p)/Δ of bounds
on the inverse in (5). The default
check takes the saved coefficient
sums, derivative and center readings
and axis signs as given.

**Full verification here requires
`--details`.** Replay every polynomial
from the same deterministic proposal
and check the joins by Horner's rule
with a simultaneous derivative.
Check the axis signs at 28 and 32
and at both root ticks. Recompute
all five sums and the two axis
derivatives for the time intersections.
Verify every leaf's center to within
θ by [399's independent procedure](../399-singlezero/PLAN.md#independent-checks)
including its π bounds, power series,
harmonic multiplication and 2⁻⁷⁵
allowance in the component checks.
Check both programs' constants against
the imported modules. Release each
polynomial after use. Aim for minutes
per full pass.
