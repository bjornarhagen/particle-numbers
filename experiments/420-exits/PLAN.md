# 420 · Two ways out of a standing wave

A wave with two stationary zeros can
leave along either of two growing
directions. [414](../414-delays/) rules
out a tie when we approach a change
on a single analytic curve. What if
we also vary **which curve**? Nearby
launches could spend a long time close
to that standing wave, then leave
with both directions visible together.

We predict that two corrected amplitudes
describe even these departures. Their
ratio after raising one to a specified
irrational power picks the exit. We
give a finite list property for the
changes of the limiting outcomes.
The number of changes of curves
approaching such a limit is a separate
question.

## The setting

Use the complex wave on a ring of
length 16π,

    u_tt+u_t/2=u_xx+(1−|u|²)u.

Use reflection with conjugation,
u(t,−x)=conj(u(t,x)), in both field
and velocity. The state space is
H¹×L² on the ring, with real scalars.
Use the energy E of [414](../414-delays/PLAN.md#predictions).

Take V to be any of the [four standing
waves of 410](../410-boundaries/PLAN.md#profiles-with-zeros),
with energy E_Z. They are real even
or imaginary odd, with two zeros.
Write X=(u−V,u_t). For the evolution
linearized at V let H(t) denote the
solution map on states. There are two
simple growing directions G₁,G₂ with
rates α,β respectively,

    H(t) G₁ = exp(αt) G₁,    H(t) G₂ = exp(βt) G₂,
    0<α<β,       r=β/α irrational,       n=⌊r⌋.

Fix the normalization of each direction
once, with field of L² norm one and
either sign. Its velocity is that field
times its rate. The modes in the table
are those of [414](../414-delays/PLAN.md#two-zeros).

| V | Slower field | Faster field |
| --- | --- | --- |
| Real even | Radial R on the real line | Imaginary multiple of f_B |
| Imaginary odd | Real multiple of f_B | Real multiple of f_C |

The spectral count is in the reflected
space. For irrationality we use [414,
Step 2](../414-delays/PLAN.md#step-2-no-exact-tie-between-standing-wave-rates),
including its application of [Huber
and Wüstholz, Proposition 19.3](https://arxiv.org/pdf/1805.10104#page=192).
The [rate bounds](../414-delays/rates.csv)
give n=1 at imaginary V and n>6·10¹²
at real V.

## Predictions

Near zero write s for the stable
projection of X, and s+ψ(s) for the
[local graph of states remaining near
zero](../410-boundaries/PLAN.md#one-local-decision-about-convergence).
We predict analytic real coordinates

    X ↔ (s,p,q)

on a neighborhood of zero. They give
the following properties.

1. The graph is exactly p=q=0.
   When s=0 the coordinates satisfy
   X=p G₁+q G₂. For s nonzero we allow
   corrections to both amplitudes.
2. For each fixed real P,Q, use initial
   amplitudes

       p=P exp(−αT),      q=Q exp(−βT).                       (1)

   With s arbitrary and sufficiently
   small, even varying with T, the
   state at time T+t converges as T→∞
   on every fixed compact t interval
   to a complete motion X_*(t;P,Q).
   Convergence is uniform on bounded
   sets of P,Q and on that ball of
   stable data. We give a local complex
   extension with uniform estimates,
   to handle further analytic tests.
3. For P,Q not both zero, the limiting
   motion is determined up to time
   translation by the signs and, when
   both are nonzero, the value

       R=|Q|/|P|^r.

   For each sign pair take the arc
   P=±(1−a), Q=±a for 0≤a≤1. On
   each arc of limiting motions the
   final profile changes only finitely
   many times. There are an odd number
   of switches between zero and one
   surviving turn, counting turns in
   either direction. These assertions
   about final settings use the inward
   dip result of [419](../419-oneturn/).
4. Near the graph any **nonzero**
   (p,q) giving a nonuniform final
   profile must have

       0<c ≤ |q|/|p|^r ≤ C <∞                               (2)

   with fixed constants. More precisely,
   along any approach to the graph
   with p,q→0, bounded small s and
   such outcomes, the ratios approach
   the finite set of change ratios
   for the corresponding signs.

The coordinates, times and limiting
arcs here are local to V. We make
no prediction that the particular
curves of 410 ever reach V. We do
not locate the changes or give
numerical sizes of the neighborhoods.
The finite arithmetic concerns the
scaling of p,q, without constructing
the very large polynomial needed in
one of the proofs.

## Build the two amplitudes

We give the construction because a
bound on a quadratic remainder with
growth β would fail when 2α<β.

### Split off the stable solution

Use [410's splitting](../410-boundaries/PLAN.md#exponential-splitting).
The stable projection is Π_s and the
other projections are Π₁,Π₂ onto the
two growing lines. The projections
commute with the linear evolution,
and for t≥0,

    ‖H(t)Π_s‖≤K exp(−bt),      ‖H(t)‖≤K exp(βt)

with fixed K,b>0. In negative time
we use H only on the two growing lines.
The polynomial remainder in the state
equation, after subtracting the linear
part, is

    N(X)=(0,−2(V·w)w−|w|²V−|w|²w),        w=u−V.

The dot product is on the real plane.
As in 410, for analytic dependence use
the bilinear extension of that product
to complexified coordinates, including
in |w|²=w·w. All product maps here are
bounded multilinear maps on the state
space by H¹ embedding. Constants in
this proof may depend on the exact
rates and the normalization.

For small complexified stable data s,
write Z(t;s) for the solution starting
on the graph s+ψ(s). By [414's weighted
contraction](../414-delays/PLAN.md#step-3-read-the-first-failure-of-the-local-test)
we have for t≥0

    ‖Z(t;s)‖+‖B(t;s)‖ ≤ C ‖s‖ exp(−bt/2),
    B(t;s)=N′(Z(t;s)).

Dependence on s is analytic, uniformly
in that weighted norm. This follows
by the two integrals of 410 on a
sufficiently small ball, with weight
exp(bt/2). Each iteration is analytic
and the uniform convergence on the
ball preserves analyticity, by the
Cauchy estimates on smaller balls
along complex lines.

### Determine finitely many coefficients

Use exponents

    ν=α, 2α, …, nα, β

in this order. We have nα<β<(n+1)α.
For each ν construct a bounded state
function W_ν(t;s) on t≥0. We want

    Y(t)= Z(t;s) + D(t),
    D(t)= Σ_{k=1}^n [p exp(αt)]^k W_{kα}(t;s)
                          + q exp(βt) W_β(t;s)               (3)

to solve the equation through all
these orders. More precisely, assign
power p^i q^j weight iα+jβ. The only
positive weights at most β are those
listed, each obtained just once.

At ν=α,β put F_ν=0. At ν=kα, k≥2,
take the coefficient of x^k in

    N(Z+W)−N(Z)−B W,
    W=Σ_{l=1}^{k−1} x^l W_{lα}(t;s).

Here x is just a formal variable.
We suppress t,s in some formulas.
Assuming the earlier W's have been
constructed, F_ν is bounded and analytic
in s as a bounded function. To match
the weight ν, W_ν must solve the
equation with evolution H shifted by
−ν and forcing Φ=B W_ν+F_ν. Indeed
the corresponding term in (3) has
the exponential exp(νt). Use the
integral formulation throughout.

Let Π_< project onto the stable
subspace and all growing rates below
ν, and Π_≥ onto the remaining lines.
Set G_α=G₁, G_β=G₂ and G_ν=0 at
the intermediate orders. Solve

    W_ν(t) = G_ν
       + ∫₀ᵗ exp(−ν(t−u)) H(t−u) Π_< Φ(u) du
       − ∫ₜ^∞ exp(−ν(t−u)) H(t−u) Π_≥ Φ(u) du.             (4)

To check this solves the desired
equation, propagate (4) at zero
forward to t and add the forcing
integral on [0,t]. The terms on Π_≥
cancel on [0,t] and G_ν is fixed by
the shifted evolution.

The first kernel decays exponentially
in forward time. The second kernel
decays exponentially in backward time
except on a line at rate exactly ν.
There it is constant and F_ν=0.
Thus the integrals with F_ν are finite.
The map involving B W_ν has bounded
function norm at most C′ ‖s‖ times
the norm of W_ν by integrability of B.
This is less than half the latter
norm for small s. Hence (4) determines
each coefficient uniquely and analytically
in s by contraction. All estimates can
be made uniform on one small complex
ball, since the list is finite.

Each W_ν tends exponentially to a
constant L_ν independent of s. For
α and β this constant is G_ν, since
the B W_ν forcing decays exponentially.
For every other ν the earlier limits
give F_ν=f_ν+O(exp(−ct)) for some
c>0, with f_ν obtained by substituting
those constants and Z=0. Decaying
errors stay exponentially small under
the two integrals, reducing c if
needed. For constant f_ν extend the
lower limit of the first integral to
−∞ at exponentially small cost. Thus

    L_ν = ∫₀^∞ exp(−νu) H(u) Π_< f_ν du
          − ∫_{−∞}⁰ exp(−νu) H(u) Π_≥ f_ν du                (5)

at intermediate orders. In particular
exp(νt)L_ν solves the linear forced
equation with source exp(νt)f_ν, in
the integral sense, by splitting the
integrals as for (4).

### Read the coordinates at time zero

Define the initial state X(0) to be
Y(0) in (3). The first projection
Π_s X(0) is s by (4). On subtracting
s+ψ(s), the two growing components
are exactly

    p a₁(s) G₁,       [Σ_{k=1}^n b_k(s) p^k + a₂(s) q] G₂.  (6)

Indeed W_{kα}(0) for k≥2 and W_β(0)
are on the faster line, and W_α(0)
may be on both. At s=0 we have B=0,
so a₁=a₂=1 and b₁=0.

For imaginary V this exhausts the
orders since n=1. For real V all the
other b_k(0) vanish as well. The slow
mode is real and the fast mode is
purely imaginary. The linear evolution,
projections and polynomial nonlinearity
at V respect conjugation, so the
successive slow power forcings at
s=0 stay real. The backward integral
on the fast line is therefore zero.
This proves the exact formula on s=0.

In general the analytic functions a₁,a₂
stay nonzero near zero. First solve
for p then q in (6), giving a local
analytic inverse. This identifies the
zero pair with the stable graph and
explains why one can use pure linear
launches at s=0 despite the extreme
ratio of rates at a real standing wave.

## A uniform estimate up to departure

For any complex p,q put

    A(t)=|p| exp(αt),       B₀(t)=|q| exp(βt),
    R₀(t)=A(t)^(n+1)+A(t)B₀(t)+B₀(t)²,
    γ=min((n+1)α,α+β,2β)>β.

The symbol B₀ denotes a size, distinct
from the operator B. On 0≤t with
A(t)+B₀(t)≤δ for a sufficiently small
fixed δ, the actual motion from (6)
satisfies

    ‖X(t)−Y(t)‖ ≤ C R₀(t).                                  (7)

To see this, (3) solves the integral
equation except for forcing of norm
at most C R₀. Indeed all lower powers
cancel by (4). Every omitted term
contains either n+1 or more slow
factors, both kinds of factor or at
least two fast factors. The expansion
is finite with bounded coefficients
and A+B₀≤1. Moreover

    R₀(u) ≤ R₀(t) exp(−γ(t−u))    for u≤t.

If both p,q vanish then (7) holds
directly. Otherwise divide the integral
estimate for the difference by R₀(t).
The starting difference is zero, and
the kernel for the forcing now costs
at most K exp(−(γ−β)(t−u)). Its integral
times C bounds the omitted terms.
While ‖X−Y‖≤A+B₀ the nonlinear
difference has Lipschitz coefficient
bounded by a constant times

    ‖Z‖+A+B₀.

Its integral is uniformly bounded by
the stable estimate and δ/α for the
two growing terms. Gronwall gives
a bound on the quotient independent
of t and δ≤1. Since R₀≤(A+B₀)²,
decrease δ to close the assumption
by continuity. The local contraction
of 410 extends the complex solution
through this interval of bounded
states. It also gives analytic
dependence at each fixed time.

## The family leaving V

Use (3) with Z=0 and W_ν replaced by
L_ν. Denote this expression by D_*(t)
with P,Q in place of p,q. Write A_*,B_*,
R_* for the corresponding three sizes.
Then on a sufficiently early half-line
there is a unique solution satisfying

    X_*(t;P,Q) = D_*(t) + O(exp(γt))     as t→−∞.           (8)

In fact the error is O(R_*(t)).
For bounded P,Q, even complex, take
the half-line t≤t₀ so that A_*+B_*≤δ
there. Equations (5) and the leading
directions match all powers through
weight β. Thus the discrepancy in
forcing is again O(R_*).

For the difference from D_* solve
the integral equation with that
discrepancy and the nonlinear
difference integrated against H from
−∞. For data in any fixed bounded
parameter set we can bound R_*(t)
by C exp(γt). On a ball in the norm
sup exp(−γt) times the difference
norm, the kernel costs at most
K/(γ−β). Choose a ball large enough
for twice the forcing bound, then
take t₀ so negative that the nonlinear
Lipschitz coefficient times this
kernel cost is below 1/2. This gives
existence and analytic dependence
by uniform iteration.
Every solution of (8) satisfies that
integral equation by sending the start
time to −∞. For uniqueness compare any
two solutions in the weighted norm,
taking t₀ earlier if needed to make
both solutions small. The sharper R_*
bound follows by the same integral
estimate on the iterates using
R_*(u)≤R_*(t) exp(−γ(t−u)).
At P=Q=0 take X_*=0.

For real P,Q continue forward at
finite energy. The total state
(V,0)+X_* starts at energy E_Z in
the remote past. If P,Q are not both
zero, (8) gives a nonconstant motion
so energy falls strictly below E_Z
at every finite time by [414](../414-delays/PLAN.md#step-6-fix-the-energy-clock).
Uniqueness in (8) gives the exact
time shift relation

    X_*(t+l;P,Q) = X_*(t;P exp(αl),Q exp(βl)).             (9)

### Uniform convergence, also for varying stable data

At scaled time t, the actual motion
from (1) is observed at elapsed time
T+t. At fixed t≤t₀ and T large we
have by (7)

    X(T+t) = Z(T+t;s)
      + Σ_{k=1}^n [P exp(αt)]^k W_{kα}(T+t;s)
      + Q exp(βt) W_β(T+t;s) + O(R_*(t)).

For each such t the displayed terms
before the error converge uniformly
to D_*(t), even for small complex s
and bounded complex P,Q. This alone
does not imply convergence of the
remainders. To compare them start at
t=−A<t₀. By (8) the difference
between the two actual solutions there
has norm at most

    C exp(−γA) + o_T(1)

for fixed A, uniformly, with C
independent of A. Compare forward.
The integrated Lipschitz coefficient
of N along the two motions up to t₀
is bounded independently of A and T,
since the Z term has bounded integral
and the others are O(exp(αt)) on this
interval. By Gronwall after removing
exp(βt), the norm difference at t₀
is at most a fixed multiple of

    exp(β(t₀+A)) [C exp(−γA)+o_T(1)].

Taking T→∞ first, then A→∞, proves
uniform convergence since γ>β.

For a compact observation window
choose t₀ earlier than its left edge.
For real P,Q the limiting solutions
have uniformly bounded energy. The
same finite-window argument as in
[419](../419-oneturn/PLAN.md#uniform-control-of-the-scaled-parameter)
extends the conclusion to the whole
window and to P,Q within a fixed
small complex neighborhood of any
compact real rectangle. Indeed at t₀
the limiting states vary analytically
and are uniformly close to their
real counterparts for nearby complex
parameters. Use finitely many uniform
contraction steps on the bounded real
trajectories, retaining boundedness,
analyticity and uniform continuous
dependence for sufficiently small
initial errors. Use the convergence
at t₀ for the actual motions, with
s allowed anywhere in its small
complex ball. This proves the claimed
uniform convergence. The size of the
neighborhood can depend on the window
and the rectangle.

In particular P,Q,s can themselves
be analytic functions of another
complex parameter in a disk. If their
values stay in these domains, the
difference from the limit evaluated
at those P,Q tends uniformly to zero.
This remains true for each fixed
number of derivatives on smaller disks
by Cauchy's formula. There is no
requirement that s converge.

## Which exits can give a further change?

Consider nonzero real (P,Q). By (9)
the representative with |P|+|Q|=1
is unique, since the sum after a
time shift increases continuously
from zero to infinity. On a given
sign pair the ratio R in the interior
is then a/(1−a)^r, strictly increasing
from zero to infinity. Thus the arcs
in prediction 3 cover all cases. At
each fixed time these are real analytic
families in a, including at the ends.

### A pure direction always leads to a uniform wave

On the axes, (8) inherits the symmetries
of the corresponding growing mode
and V. For the slow line, all L_{kα}
have the symmetry by the products
and the integrals (5). For the fast
line only the fast term occurs. Apply
uniqueness in (8) to transfer to the
whole motion.

| Starting V | Slow exit | Fast exit |
| --- | --- | --- |
| Real even | Real, final winding 0 | Sign changes over 8π, final absolute winding 1 |
| Imaginary odd | Sign changes over 8π, final absolute winding 1 | Conjugated over 8π, final winding 0 |

The symmetries and conclusions are
those of [414, Step 7](../414-delays/PLAN.md#step-7-can-a-standing-wave-border-two-surviving-turns).
All points have energy below E_Z,
excluding a standing-wave limit.
Translation by 8π preserving length
excludes a single dip. In the real
case it is the real line constraint
that excludes nonzero winding.
Thus each axis leads to a uniform
wave. By its open stable neighborhood
in the reflected space and continuous
dependence, this outcome persists
near the endpoint of each arc.

### Interior changes

By [410](../410-boundaries/PLAN.md#what-happens-at-long-times)
all the limiting motions here converge
to individual profiles on its list.
An interior setting with uniform final
profile is locally constant in that
outcome. At a change only a one-turn
or two-turn dip is possible. The
following argument spells out why the
earlier results for particular arcs
apply to this new family.

Take a sufficiently late fixed time
on the arc at a change. The real analytic
state curve at that time passes the
scalar [stable graph test of 410](../410-boundaries/PLAN.md#one-local-decision-about-convergence)
at the given dip. This scalar is analytic
in a and cannot vanish identically
nearby since all passing points converge
to that dip. Thus the test vanishes
to finite order d≥1.

For either side apply [414, Steps 3–6](../414-delays/PLAN.md#step-3-read-the-first-failure-of-the-local-test)
at this dip. Those steps require only
analyticity at the checkpoint, a stable
trajectory there, the spectral splitting
at the dip and the precompactness of
late states with bounded starting energy.
All hold here by (8), the continuation
above and 410. There is just one growing
rate μ there, so the departure limit
after shifting by (d/μ) log(1/|h|)
has a nonzero leading term proportional
to exp(μt), with h the displacement
of the setting. The signs on the two
sides are opposite exactly at odd d.
This single-rate assertion also follows
by the proof of (7)–(8) with only the
leading weight and the remainder
starting at twice that weight.

[414's neck argument](../414-delays/PLAN.md#step-8-two-sides-of-a-dip)
gives uniform outgoing limits for
both sides of a one-turn dip and the
outward side of a two-turn dip. At
a two-turn dip the complete inward
motion, up to time, translation,
conjugation and sign, is precisely
the one of [417](../417-inbound/PLAN.md#why-one-solution-suffices)
by uniqueness with the leading term.
By [419](../419-oneturn/PLAN.md#consequences-for-the-number-of-changes)
it too has a uniform outcome, with
one surviving turn. Transferring
an open stable neighborhood at fixed
shifted time gives each of these
uniform outcomes on the corresponding
punctured side, as in 419.

Thus every change is isolated. The
change set is closed since the final
profiles are from a finite list.
The compact arc therefore has finitely
many changes. The intervening intervals
all have uniform outcomes, by local
constancy and the neighboring uniform
profiles. At any change the absolute
winding on these intervals either
stays the same or changes by one,
with zero to one or one to zero only
at odd-order one-turn dips. The two
axis outcomes force an odd number of
the latter switches.

### Return to the corrected amplitudes

For p,q sufficiently small and not
both zero, define T by

    |p| exp(αT)+|q| exp(βT)=1.

As p,q tend to zero, T→∞. Put P,Q
equal to the signed scaled values
from (1). If along any sequence these
converge to a point of an arc with
uniform outcome, take a fixed shifted
time by which the limiting motion
has entered the open stable neighborhood.
Uniform convergence and continuity in
P,Q imply the actual motions have
that same outcome eventually. This
argument allows varying stable data
in the small ball. Hence nonuniform
outcomes can accumulate in the
normalized parameters only at the
finitely many interior changes. By
compactness and the preserved ratio
this proves (2) and the stronger
claim in prediction 4.

## How extreme are the two rates?

The ratio R is preserved by shifting
the clock. If both amplitudes are
halved K times, it instead changes
by a factor 2^[K(r−1)]. The least
positive number of halvings that
more than doubles R is

    D=⌊1/(r−1)⌋+1.

No tie is possible by irrationality.
For comparison at individual powers
of two use

    |p|=2^(−K),      |q|=2^(−M),      log₂ R=Kr−M.

Exactly two integers M give a ratio
between 1/2 and 2, namely ⌊Kr⌋ and
⌊Kr⌋+1. The nearer to Kr is unique.
This is an illustration of relative
launch precision. We chose [1/2,2]
for comparison. We make no claim
that this interval contains any
change ratio from (2). In particular
the results near the graph only apply
to sufficiently small p,q.

## Finite checks before scoring

Use standard Python and integer or
rational bounds. No pilots. Use just
[414's rates.csv](../414-delays/rates.csv),
with local name `rates.csv` if supplied
in an isolated run. Require the exact
bytes to have SHA-256 digest

    775af77e80858f03335b72007292ce951f56e705cce6cc52c57e9141fb84f0e9

and check its header, five ordered
rows and positive ordered rate bounds.
Use its stored lower and upper
endpoints in units of 10⁻⁴⁸ for each
of α and β. Use case zero first for
real V, modes 5 and 3 respectively.
Use case one for imaginary V, modes
3 and 4. Each rate interval applies
to either sign of V. The input bounds
depend on [414's independent verification](../414-delays/check.py).

### Tables and forecasts

In `ratios.csv` give two rows. Record
case, slow and fast mode numbers,
lower and upper endpoints of r in
units of 10⁻²⁰, n, D, then lower and
upper endpoints of

    γ−β = (n+1)α−β

in units of 10⁻⁴⁸. Indeed (n+1)α
is less than β+α and 2β. Use β_low
with α_high for the lower ratio,
the reverse for the upper. Round
outward retaining exact grid values.
Use these stored ratio endpoints for
all integer decisions. For γ−β use
α_low with β_high for the lower
endpoint and the reverse for the upper.
Require 0<γ−β<α using the stored
bounds even at opposite endpoints.

Predict the following strict ranges
except where equality is specified.

| V | r | n | D |
| --- | --- | --- | --- |
| Real | 7.10·10¹² to 7.12·10¹² | Above 7·10¹² | 1 |
| Imaginary | 1.00000020 to 1.00000021 | 1 | 4.8·10⁶ to 5·10⁶ |

Predict that in each case the whole
stored ratio interval has distance
above 10⁻⁸ from the nearest integer.
This tests the separation of the
exponents at the truncation in (3).

In `balance.csv` give 50 rows. Within
each case take j=0,…,24 in order,
K=2^j. Record case, j, K, the two
integers M in increasing order and
the nearer M. End each row with lower
and upper bounds in units of 10⁻²⁰
on Kr minus this nearer integer,
using the stored r bounds. Predict
all choices resolve, with

* the smaller M above 6·10¹²K on
  every row for real V,
* the nearer M for imaginary V equal
  to K through j=21, then K+1, K+2
  and K+3 in order.

These are calculations on exponents.
We never form arrays of the size of
the slow expansion at real V.

### Independent tests

Use all integer fields and compare
every header, entry, order and count.
Require strict decisions from the
entire interval for each of n,D
and the two M values and their nearer
member. For example require

    n < r < n+1,           (D−1)(r−1) < 1 < D(r−1).

If an interval does not resolve a
decision, keep the value from the
lower endpoint of r for diagnostics,
using ordinary floors and taking the
larger integer at a nearest tie.
Keep the failure and mark all dependent
conclusions unresolved. Keep every
forecast miss, including equality on
strict comparisons. A failed control
or disagreement leaves its result open.

* The driver uses fractions and
  directed floors and ceilings for
  the ratios. Use the formulas for
  n,D,M, and round Kr by adding
  one half before taking the floor.
  Compute γ using all three linear
  expressions at each input corner
  before subtracting β.
* The checker uses integer cross
  products against adjacent grid
  points to verify the ratios. Test
  n,D and the smaller M directly by
  adjacent inequalities, including
  the endpoint conventions. Verify
  the two choices by the distances
  to Kr, also excluding the two
  adjacent outside integers. Check the
  nearest one by its signed error.
  Use the simplified formula for γ−β.
  Check both tables by default, with
  `--details` for extra bounds.

Aim for seconds on one CPU. The results
in (2)–(9) and the conclusions on the
limiting motions need proof review.
