# 419 · How many turns survive just past the switch?

[414](../414-delays/) identifies the dip
at a switch away from two turns, and
[417](../417-inbound/) follows its inward
departure to a fixed cut. We predict
that this departure leaves **one turn**.
If so, all four arcs from [410](../410-boundaries/)
have only finitely many changes of final
shape.

## Predictions

Use the complex wave on a ring of length
16π with damping 1/2,

    u_tt+u_t/2 = u_xx+(1−|u|²)u.

All fields here have reflection with
conjugation, u(t,−x)=conj(u(t,x)).
Keep the normalization of 417. In
particular Q has **one** dip at x=0,
with Q(0)>0 and winding +2. The unique
growing field P has P(0)=1. Its rate
Λ is between .43 and .44. Write U
for the complete motion selected by

    (U−Q,U_t) = −exp(Λt) (P,ΛP)/16 + O(exp(2Λt))
                                           as t→−∞.          (1)

Predict the following for (1).

* At time 20 the winding is +1 with
  energy below .939, hence permanent.
  The wave converges to the uniform
  twist of winding +1, negative at zero.
* There is exactly one zero in all of
  space and time. It is transverse at
  (t,x)=(t₀,0), 0<t₀<6. Aim for a time
  interval shorter than 10⁻¹⁰.

Now take any of [410's four arcs](../410-boundaries/PLAN.md#choose-comparable-motions)
of settings a. Use either its complete
family or the pure launches at **one fixed**
sufficiently large T. Each version has
its own changes, meaning discontinuities
of the final profile. Predict the following.

1. At every two-turn dip setting a₀
   the neighboring inward side or sides
   give a uniform **one-turn** outcome,
   with the same winding sign as the
   dip. The arrow at the dip ends up
   reversed there. On outward sides
   both turns are kept.
2. Every change is isolated, so there
   are **only finitely many** on each
   arc. The absolute winding of the
   uniform outcomes on opposite sides
   of a change differs by at most one.
   In particular on each arc starting
   with the shared push inward, an odd
   number of changes switch between
   zero and one turn. At these settings
   the motion settles to a one-turn dip.
3. On each inward side in item 1, for all
   sufficiently close settings there is
   precisely one zero **after a fixed
   late checkpoint**. It is transverse,
   at the dip location. For h=a−a₀
   approaching zero on this side the
   time of that zero satisfies

       t_z(h) = (d/Λ) log(1/|h|) + constant + o(1),          (2)

   with d the first nonzero order from
   [414](../414-delays/PLAN.md#step-3-read-the-first-failure-of-the-local-test).
   Thus each further halving eventually
   adds close to d log(2)/Λ, with d odd
   at a switch of the two-turn count.
4. At every sufficiently late time t
   there is **exactly one** such setting
   in a fixed small interval on each
   inward side. Its displacement satisfies

       h(t) ∼ e C exp(−Λt/d),      h′(t)/h(t) → −Λ/d,        (3)

   where e is that side's sign and C>0.

The last two predictions do not count
earlier zeros of the launches. We give
no numerical position of a switch, value
of d, uniform bound on the number of
changes as T grows, or conclusion about
arbitrary nonsymmetric perturbations.

## What would certify the complete motion?

Use [417's cut](../417-inbound/handoff.csv).
By [that study, (9)–(12)](../417-inbound/PLAN.md#the-comparison-mass-matters),
|U|>.12 with winding +2 for every
t≤0. The cut field f and velocity g
approximate the exact state there.
For e=U−f, e_t=U_t−g we have

    Y²=∫ [ |e_t+e/4|² + |e_x|² + (7/4)² |e|² ] dx,
    Y<2⁻⁴⁵,       ‖e_t+e/4±e_x‖∞<2⁻⁴².

In particular these are the starting
bounds used in [405](../405-slip/PLAN.md#what-would-suffice-for-the-complete-motion).
The error estimates in that argument
use the bounds, reflection and the
equation. They apply to any such cut
with the same scale and coefficient
controls. We will rerun the full
calculation on these different data.
No earlier outcome, speed, crossing
time or error table is transferred.

For 0≤t≤20 use 160 time steps of
length 1/8. On each step propose a
polynomial W in local time, degree
18, Fourier support through |m|=192.
Start with f,g, using the cut velocity
divided by eight as the first local
time coefficient. Verify all joins,
the full cubic including every mode
outside the proposed support and the
error updates of [405, (5)](../405-slip/PLAN.md#reuse-the-residual-test-with-nonzero-starting-errors).
These bound the field error by y_n,
the slope error by k_n and the velocity
error by k_n+y_n/4 throughout step n.
The bounds require every coarse step
through n to pass the radius and
error tests. Keep the separate refined
Y estimates for the endpoint checks.

### Final count without counting zeros

Apply [the endpoint checks](../405-slip/PLAN.md#protect-the-remaining-turn)
at time 20. Require the real part of
−W exp(−ix/8) bounded below by more
than 1/32 using the full cosine sum
bound there. With a valid Y below
1/256 the exact product still has
positive real part, giving winding +1
and negative center value at zero.
Test separately

    E(U) ≤ (√E_ref+2Y)² < .939

using [395's energy computation](../395-oneleft/PLAN.md#step-and-endpoint-records)
and barrier. Here Y on the right can
use the smaller valid bound. Every
later zero is excluded. Thus both the
winding and center sign persist.
[410](../410-boundaries/PLAN.md#what-happens-at-long-times)
forces convergence to the corresponding
uniform twist, since all nonuniform
profiles on the list cost more than .939.

### Count zeros and read the winding jump independently

Require U(6,0)<0 and U(6,8π)>0 by
the center margins of 405. Since U(t,0)
is real and U(0,0)>0, a zero is necessary.
Use the [rectangle check in 405](../405-slip/PLAN.md#count-all-crossings)
to exclude zeros on the full ring over
[0,20] outside a small box centered
in space at x=0 and strictly within
the time interval (0,6). It includes
all unresolved leaves and their
reflections. Require that throughout
this box

    Re U_t ≤ −p<0,         Im U_x ≥ q>0,
    |Re U_x| ≤ a,          |Im U_t| ≤ b,        pq>ab.

Here a,b are derivative bounds only in
this test. The estimates come from
the polynomial derivatives enlarged
by the error bounds above. U is C¹ by
[417](../417-inbound/PLAN.md#the-comparison-mass-matters)
and the characteristic formulas in
405. The average derivative on each
segment in the box satisfies the same
bounds. Its determinant is negative.
Two different zeros would give a
nontrivial kernel by integrating along
their segment, which is impossible.
Thus there is just one, transverse,
at (t₀,0).

This implies winding +1 at time 20
even if the conservative cosine test
fails. In coordinates (time, position)
the winding change on the whole ring
is the winding on the positively oriented
boundary of the rectangle [0,20] by
[−8π,8π]. Indeed the contributions
from x=±8π cancel, and increasing x
at the final time gives the positive
direction there. Shrink the boundary
toward its unique interior zero. This
preserves the winding since the field
stays nonzero on the shrinking curves.
On a sufficiently small rectangle the
field is homotopic to its linearization
there by straight interpolation, since
the remainder is little-o of distance
and the derivative invertible. The
linearization reverses orientation,
giving change −1. The energy check is
still needed to exclude later zeros.

Either valid route to the final count
and sign with energy protection suffices
for the next section. The later timing
and uniqueness claims require the
crossing checks too.

## Consequences for the number of changes

Use [414's two sides](../414-delays/PLAN.md#step-8-two-sides-of-a-dip)
at any two-turn dip. Normalize its
position, sign and winding as in
[417](../417-inbound/PLAN.md#why-one-solution-suffices).
This preserves the reflected space.
On each inward side, after the time
shift in [414](../414-delays/PLAN.md#a-complete-outgoing-motion-on-each-side)
the limit is exactly (1) up to a fixed
time translation. In particular the
nearby waves converge to the state of
U at its time 20 when sampled at the
corresponding shifted times. This is
convergence in H¹×L² and so includes
uniform field convergence.

Strict energy below .939, nonvanishing,
winding +1 and the negative sign at
zero all transfer. Every sufficiently
near setting on the given side must
then converge to the same uniform
twist. Undoing the transformations,
this gives **one turn with the sign
of the original winding**, and the
arrow at the dip has reversed. On an
outward side the outcome is the uniform
two-turn profile from 414.

There are three possibilities at a
change by [410](../410-boundaries/PLAN.md#three-levels-of-changes).

* Standing-wave changes are isolated,
  with the same absolute winding on
  both punctured sides by [414](../414-delays/PLAN.md#step-7-can-a-standing-wave-border-two-surviving-turns).
* At a two-turn dip the preceding
  argument gives a fixed uniform
  profile on each punctured side.
* At a one-turn dip [414](../414-delays/PLAN.md#step-8-two-sides-of-a-dip)
  gives the matching uniform twist
  on outward sides. Its inward complete
  departure converges to a unit constant.
  Take a fixed late shifted time when
  it has entered the [open stable
  neighborhood of that constant](../410-boundaries/PLAN.md#one-local-decision-about-convergence).
  As above, the whole sufficiently near
  punctured side then converges to that
  constant.

Hence all changes are isolated. Their
set is compact by 410 and therefore
finite. The endpoints are uniform and
so is each intervening interval, since
the final profile is locally constant
there and agrees near either end with
a uniform profile. In particular the
absolute winding changes between
intervals only by one or zero.

At a dip the two sides differ between
inward and outward exactly when d is
odd, by the sign of the first nonzero
coefficient in 414. Thus only odd-order
one-turn dip settings switch between
zero and nonzero winding. On each arc
starting with shared motion inward,
the initial interval has zero and the
last has one. This forces an odd number
of these switches. Similarly each arc
starting outward has an odd number of
two-turn switches as in 414. This count
compares the intervals on either side.
At a standing-wave setting itself the
stationary winding is undefined.

## Exactly one late zero

The rest of the analytic argument uses
a two-turn dip setting a₀ and a fixed
inward side. Apply the same spatial
and sign operations as above at every
nearby setting, and denote the resulting
wave by u(t,x;h) for h=a−a₀. Take time
zero at a sufficiently late **fixed**
checkpoint as in [414](../414-delays/PLAN.md#step-3-read-the-first-failure-of-the-local-test).
This adds at most a fixed time shift
to (2) and changes only C in (3).
Write

    g=Λ/d,      D_h=log(1/|h|)/g.

There is a fixed real τ such that on
every compact interval of s,

    u(D_h+s,·;h) → U(s+τ,·)                                  (4)

in the state norm with velocity included.
Indeed (4) is the convergence of 414
and the uniqueness and time convention
of 417. Here Λ is always the rate at
the **single** dip Q, distinct from the
rates used to specify the original
launch. Time zero for U is always the
cut in 417.

### Exclude all other times

For any sufficiently large fixed R,
throughout 0≤t≤D_h−R the norm of the
state relative to (Q,0) is at most

    C₀ exp(−βt/2) + C₁ |h|^d exp(Λt),                       (5)

with β>0. Here C₀ can be made as small
as needed by taking the checkpoint late.
Use [414, (8)–(9)](../414-delays/PLAN.md#step-5-follow-the-expansion-for-a-growing-time)
with N=d since there is just one rate.
Orders below d decay by the weighted
stable graph. More explicitly one can
use the stable solution at the nearby
setting and bound its difference from
the actual solution as proved below.
Thus the field stays uniformly close
enough to Q on this interval to exclude
zeros by H¹ embedding. Choose the
checkpoint and then R for this argument.

By the endpoint energy transfer no
zeros are possible after D_h+20−τ.
Take R so large that −R+τ<0. On the
remaining fixed shifted window,
uniform field convergence in (4)
excludes zeros outside any open
neighborhood of the unique limiting
zero at (s,x)=(t₀−τ,0). At least one
zero must occur by the winding change
from +2 to +1. Hence all such zeros
satisfy (2) with constant t₀−τ.

### Why derivatives converge too

For this step we use C¹ field and
continuous velocity at the checkpoint,
with continuous dependence on h in
those norms. Both launch families have
this property. The pure data of 410
use smooth fields depending linearly
on the setting. For either family the
characteristics

    u_t+u/4±u_x

obey transport with decay 1/4 and
forcing (17/16)u−|u|²u. For continuous
initial characteristics the formula
along the two rays gives continuous
characteristics at all finite times.
Recover u_t and u_x by addition and
subtraction, using the continuous field.
These are continuous representatives
of the weak derivatives and give a C¹
field. Joint continuity with the
setting follows by continuous dependence
in the energy norm on fixed time windows
and H¹ embedding applied to the forcing.

For the complete launch family start
the formula in the remote past. The
initial terms vanish in L² since the
energy is uniformly bounded and the
decay is exponential. The forcing is
uniformly bounded by the energy estimate
of [410](../410-boundaries/PLAN.md#shifted-convergence-and-energy).
Its integral over the past converges
uniformly on compact windows and the
same continuity holds. This argument
applies to (1) too.

To upgrade (4), compare the characteristics
at D_h+s using their formulas. The
initial terms from the checkpoint tend
to zero uniformly by boundedness there.
For any fixed A>R the forcing contribution
from before D_h−A is bounded by a
constant times exp(−(A−R)/4) over
−R≤s≤20−τ. Use the same bound for U
before −A+τ, increasing A as needed.
The remaining difference tends to zero
uniformly by (4) on [−A,20−τ]. Let A
grow. Both derivatives in (4) therefore
converge uniformly as well.

The derivative inequalities around
the limiting zero can be relaxed a
little while retaining strict signs
and determinant margin, by continuity
at that zero. The nearby fields inherit
them on a fixed small rectangle. The
segment argument excludes a second
zero, proving uniqueness and
transversality. Reflection fixes x=0
since the rectangle misses 8π. This
establishes item 3.

## Finding the setting for a given late time

Item 4 needs control of derivatives
with respect to the launch setting.
Pointwise convergence in (4) alone
would allow a curve to cross zero
many times near its limiting root.

Fix the side e=sign h. Write the real
center reading at observation time t as

    F(t,r)=u(t,0; e r exp(−gt)),      r>0.

For r in any compact interval inside
(0,∞), as t→∞ we have

    F(t,r) → F_∞(r)=U((log r)/g+τ,0).                       (6)

Indeed D_h=t−(log r)/g. The convergence
is uniform by (4) and also holds for
the **physical** time derivative at
fixed h, with limiting derivative U_t
at the same arguments. The limiting
root and its derivative in r are

    r_* = exp(g(t₀−τ)),
    F_∞′(r_*) = U_t(t₀,0)/(g r_*) < 0.

### Uniform control of the scaled parameter

We prove convergence of F_r near r_*.
We only complexify the real state
coordinates for analytic estimates, as
in [410](../410-boundaries/PLAN.md#analyticity-in-the-setting).
There is no conjugation of the complex
setting in this continuation.

At the fixed checkpoint write Y(s,h)
for the evolving displacement state
relative to Q at elapsed time s. Write
Z(s,h) for [the stable solution of
414](../414-delays/PLAN.md#step-3-read-the-first-failure-of-the-local-test)
with matching stable initial projection.
For all complex h sufficiently small,

    ‖Z(s,h)‖≤C₀ exp(−βs/2),       s≥0,
    ‖Y(0,h)−Z(0,h)‖≤C₂ |h|^d.

These follow from the weighted analytic
contraction there and the order d of
the test. The initial stable projection
can be made arbitrarily small by
choosing the checkpoint late and then
restricting h, so C₀ has the smallness
used in (5).

For W=Y−Z, while both solutions are
small, the linear growth estimate at
Q and the difference of the polynomial
nonlinearities give

    exp(−Λs) ‖W(s)‖ ≤ K |h|^d
       + K ∫₀ˢ (‖Z(v)‖+‖W(v)‖) exp(−Λv) ‖W(v)‖ dv.

Thus for a fixed sufficiently small
δ>0 we have ‖W(s)‖≤C₁ |h|^d exp(Λs)
throughout |h|^d exp(Λs)≤δ. Indeed
under this bound the integral of ‖W‖
is at most C₁δ/Λ. Take
C₁>2K exp(K(2C₀/β+1)), then δ so
small that C₁δ/Λ≤1 and both states
stay inside the ball. Gronwall improves
the bound, closing it by continuity.
The case h=0 is immediate. Bounded
states allow continuation by the local
contraction from 410, so the estimate
also guarantees existence there. This
proves (5) in particular.

Choose B>2r_* and then a large fixed
L with B^d exp(−ΛL)≤δ. At s=t−L
and h=e r exp(−gt), the above bounds
give an analytic state with uniformly
bounded norm for |r|<B, for all large
observation times t. Indeed for each
fixed t analyticity holds by finitely
many time steps using the complexified
contraction. The bounds control the
whole disk through those steps.
Cauchy's formula gives a uniform
Lipschitz bound on the disk |r|≤B/2.

Over the final L units the real motion
at r=r_* is uniformly bounded by its
energy. By covering this fixed interval
with finitely many contraction steps
on balls of one larger fixed radius,
a sufficiently small complex neighborhood
of its state at t−L also stays uniformly
bounded and depends analytically on
that initial state. The size needed
can be fixed independently of t. Each
short step has a fixed Lipschitz bound
on nearby data, so their finite product
controls the required shrinkage.
The preceding Lipschitz bound in r
therefore gives a disk of fixed positive
radius around r_* on which F(t,r)
is analytic and uniformly bounded.
Point evaluation is bounded on H¹.

### One crossing in the setting

On a smaller real interval about r_*,
Cauchy's estimate now bounds the
second r derivative uniformly. This
implies F_r(t,r)→F_∞′(r) uniformly on
a still smaller closed interval. Use
a first difference with a small fixed
step, take t→∞ in (6), then let the
step tend to zero. The approximation
error for F_r is bounded by a constant
times the step, and the derivative of
F_∞ is continuous.

Shrink this interval so the limiting
derivative is strictly negative there.
Then F(t,r) has exactly one zero in
the interval for every sufficiently
large t. There can be no others on
the given side close to the change.
Indeed (2) with constant t₀−τ holds
for every sufficiently small h there,
with error uniformly less than one
after restricting h. A sequence of
zeros with t→∞ in that fixed range
must have h→0, and then (2) forces
r→r_*.

The function u(t,0;h) is jointly C¹
at these points. Its time derivative
is continuous as shown above. Its h
derivative is continuous locally around
every finite time by analytic dependence
in the continuous trajectory norm on
fixed finite intervals, again by [410](../410-boundaries/PLAN.md#analyticity-in-the-setting).
Thus the implicit function theorem and
uniqueness give a differentiable choice
h(t). From (6) and the derivative limits,

    h′(t)/h(t) = −u_t(t,0;h(t))/(r F_r(t,r)) → −g,
    r=|h(t)| exp(gt) → r_*.

This proves (3) with C=r_* on the
checkpoint clock. On a given inward
side the required setting therefore
moves strictly toward the change at
late times. Both (2) and (3) concern
exact adjustments. They supply no
absolute setting or start time for
these asymptotic predictions.

## Finite checks before scoring

Use standard Python, one CPU and
exact integers and fractions. No
pilots forward from this cut. Preserve
every missed forecast, including ties
on strict tests. Keep diagnostics if
an estimate fails. Any failed control
or disagreement leaves the affected
claims open.

### New input and old arithmetic

Use just [417's cut](../417-inbound/handoff.csv)
as numerical input. Require the exact
SHA-256 digest

    c6d2281860df7065ac20ae8bb122d827ea8847894c53a8d59daeac036c14936b

and the format, order and scales
in [417](../417-inbound/PLAN.md#save-four-tables).
There are 385 frequency rows. Require
the field and step velocity coefficients
in magnitude at most 2 in field units
and a positive center at zero. Both
programs independently load these data
and verify the digest. The [402 arithmetic
used in 417](../417-inbound/PLAN.md#files-to-supply)
enters the proof through that study's
independent verification, with no need
for its sources here.

Use thin wrappers around the two
[405 programs](../405-slip/PLAN.md#driver-and-audit).
Load their sources unchanged. In memory
set the working data directory to this
study and supply the new cut reader
instead of each old input routine.
Use a 419 label at start and end to
identify the new run. The same 405
steps, rounding, controls, forecast
comparisons and diagnostic handling
apply throughout. No launch routines
or numerical tables from 395, 399,
402 or 405 enter either calculation.

For isolated runs supply the local
names below. In the project the
original sibling paths also work.

| Source | Local name | Program |
| --- | --- | --- |
| [417 handoff.csv](../417-inbound/handoff.csv) | `handoff.csv` | Both |
| [395 series.py](../395-oneleft/series.py) | `series.py` | Both |
| [395 oneleft.py](../395-oneleft/oneleft.py) | `oneleft.py` | Driver |
| [399 singlezero.py](../399-singlezero/singlezero.py) | `singlezero.py` | Driver |
| [405 slip.py](../405-slip/slip.py) | `slip.py` | Driver |
| [395 check.py](../395-oneleft/check.py) | `audit395.py` | Checker |
| [399 check.py](../399-singlezero/check.py) | `audit399.py` | Checker |
| [405 check.py](../405-slip/check.py) | `audit405.py` | Checker |

### Forecasts on the new wave

Generate and verify four tables in
the [exact formats of 405](../405-slip/PLAN.md#save-and-score-all-four-tables),
including all headers, entries, row
counts, order and zero placeholders.

* `steps.csv` with 160 rows. Predict
  valid coarse and refined Y estimates
  with the first radius cap throughout.
  Require each valid estimate below
  1/256 and predict coarse y₁₆₀<10⁻⁵.
  Start both at 2⁻⁴⁵.
* `endpoint.csv` with 770 rows. Predict
  the time 6 reference field below
  −1/64 at 0 and above 1/64 at 8π.
  At time 20 predict the cosine sum
  bound above 1/32, the smaller valid
  Y estimate below .001 and the energy
  checks below .939 and .8. The
  stronger energy forecast is separate
  from the proof of permanence.
* `errors.csv` with 160 rows. Start
  the characteristic bound at 2⁻⁴².
  Predict k₁₆₀<10⁻⁴. Use the same
  five derivative weights and the
  coarse y values from `steps.csv`.
* `boxes.csv` with one row for every
  leaf. Use the dyadic cover, time grid
  2¹³ on each step, spatial grid 2¹⁸
  on the half ring and center tolerance
  2⁻⁴⁰ in [399](../399-singlezero/PLAN.md#exclude-whole-rectangles-at-once).
  Predict fewer than 50,000 leaves and
  at least one unresolved. Require full
  coverage, disjoint interiors and the
  stated order and subdivision choices.

For the [box enclosing all unresolved
leaves](../399-singlezero/PLAN.md#use-one-box-around-all-remaining-possibilities)
predict times strictly inside (0,6),
duration below 1/32 and spatial
half-width bound below 1/1024. Test
p>.01, q>.2 and the positive margin
pq−ab. Predict the reference zero
bracket on the 2⁻⁴⁸ grid lies inside
this box. Use [the two allowances](../399-singlezero/PLAN.md#locate-the-zero-more-accurately)
to test the expanded time width and
twice the position allowance, each
strictly below 10⁻¹⁰.

### What the checker needs to replay

Verify the error updates by adjacent
grid inequalities with the 405 starting
values. Check the endpoint calculations,
tree, summed areas, derivative and
location inequalities using the tables.
Require the 395 and 399 constant checks.

**Full verification needs `--details`.**
Rebuild each polynomial from the cut
or exact previous end trace by the
same proposal. Recheck the joins,
coefficient sizes, full residual and
cap on every step by the independent
arithmetic of 395. Verify both endpoint
traces. Check every rectangle center
and derivative weight, the derivative
entries and the signs at the stated
reference bracket by the [independent
methods of 399](../399-singlezero/PLAN.md#independent-checks).
The default checker assumes the saved
residuals, cap inputs, endpoint traces,
derivative data, bracket signs and
center estimates. Allow several minutes
for the driver and the full audit.

These finite tests concern the wave
(1) only. The conclusions about all
four arcs, the timing and the unique
late setting use the analytic arguments
above and need separate proof review.
