# 422 · Can the list of switches keep growing?

[419](../419-oneturn/) gives only
finitely many changes on a launch
curve with preparation time T fixed.
We predict **one finite bound works
for all sufficiently large T**. Even
a change at a standing wave cannot
give an unbounded number of nearby
changes.

We give a condition for the entire
list to persist in order. Without it
we can still bound the number and
how far the changes move. We use
examples from other analytic curves
to explain why a bound on the number
is a different result from persistence.

## Predictions

Use exactly the [launches of 410](../410-boundaries/PLAN.md#choose-comparable-motions)
for the complex wave

    u_tt+u_t/2=u_xx+(1−|u|²)u

on the 16π ring with reflection and
conjugation. Keep each choice of the
two signs fixed. Use a for the setting
from 0 to 1. Compare the complete
limiting curve to the pure launches
at large T with clock reset to T.
Count all **changes of final profile**,
including those that leave the same
winding on the two sides. By 419
these are exactly the settings with
nonuniform final profile.

Let λ and Λ be the two rates at the
repeated dip used in those launches.
Put

    Δ=2λ−Λ>0,        ε=exp(−Δ T).

For every limiting change a₀ write
h=a−a₀. Choose fixed disjoint small
intervals around the limiting changes.
Predict the following for all sufficiently
large T.

* Off these intervals the final profile
  agrees with the limiting one.
* At a single dip of either winding
  magnitude let d be the [order from
  414](../414-delays/PLAN.md#step-3-read-the-first-failure-of-the-local-test).
  At most d changes occur in this
  interval. All have the same final
  dip as at a₀ and

      |h|=O(ε^(1/d)).                                       (1)

  The number switching between the
  two uniform outcomes has the parity
  of d.
* At a standing wave use [420's
  coordinates](../420-exits/PLAN.md#read-the-coordinates-at-time-zero)
  at a fixed sufficiently late shifted
  time. Let d_p,d_q be the orders of
  p(h),q(h) on the limiting curve at
  h=0. Use infinity for an identically
  vanishing component. At least one
  order is finite. With r=β/α the
  irrational ratio from that study put

      d = min(d_p,d_q),
      D = min(d_p(⌊r⌋+2), 2d_q)−1,
      w = min(r d_p,d_q).

  Sum the dip orders over the four
  sign arcs of [420](../420-exits/PLAN.md#interior-changes)
  at this standing wave. Call this
  finite sum S, counting each change
  on each arc separately. We predict

      |h|=O(ε^(1/w)),      count ≤ d + 2D³ S.                (2)

  This counts all the changes in
  the interval. Some could give a
  different final profile from the
  standing wave itself.

In particular if every limiting change
is a simple dip contact (d=1), the
list persists with the same final
profiles at the changes and the same
uniform outcomes in between. No
assumption is needed for the uniform
finite bound. It is the sum of the
local bounds above. We have no numerical
values of the unknown orders, S, the
number of limiting changes, the constants
in the displacement estimates or the
required preparation time. We leave
open whether the actual list stabilizes
without the simple-contact hypothesis.

## What is uniform near a dip?

At any fixed shifted time the pure
state curves are within O(ε) of the
limiting curve on a small complex
disk around each setting, by [414,
(11)](../414-delays/PLAN.md#step-9-how-close-are-the-finite-launch-switches).
That proof uses only the analytic
expansion of 410 and finite-time
continuation. It applies regardless
of the final profile. In these disks
complexify the real state coordinates
as in 410. At a setting giving a
uniform profile, enter its open stable
neighborhood at a fixed time. All
nearby settings for every sufficiently
large T then give the same result.
Compactness proves the first prediction.
It also shows that inside each of the
chosen intervals the maximum distance
of a change from its center tends
to zero, taking zero if none exist.

The next fact applies to arbitrary
nearby real states in the reflected
space, which will matter when rescaling
the parameter several times.

### A scalar test valid on a whole neighborhood

Let V be a dip on the [list of
410](../410-boundaries/PLAN.md#the-stationary-list).
Its only growing direction G has
rate μ. Orient it to raise the
minimum. In the reflected subspace
there is no neutral direction. There
is a neighborhood of (V,0) and a real
analytic scalar f there such that

* f=0 gives convergence to V,
* f>0 and f<0 each give a fixed
  uniform outcome, the two different.

Indeed take stable data z and their
graph z+ψ(z) relative to (V,0).
For the stable solution the derivative
B of the nonlinear remainder decays
as O(‖z‖exp(−bt/2)) for some b>0,
as in [420](../420-exits/PLAN.md#split-off-the-stable-solution).
Take the single-rate specialization
of [420, (4)](../420-exits/PLAN.md#determine-finitely-many-coefficients)
with ν=μ, leading vector G, forcing
B W and no lower products. The stable
integral is forward, the growing one
backward with constant kernel. The
solution W(t) is bounded and tends
to G uniformly for small z, with
W(0)=c(z)G, c analytic and c(0)=1.
Write the initial state relative
to the dip as

    z+ψ(z)+p c(z)G.

Then f=p works. Indeed for p→0 of
fixed sign shift time by
μ⁻¹ log(1/|p|). The proof of [420,
(7)–(8)](../420-exits/PLAN.md#a-uniform-estimate-up-to-departure)
with just the term p exp(μt)W(t) has
remainder starting at weight 2μ>μ.
The same forward estimate and comparison
from a fixed early shifted time give
convergence on compact shifted windows,
uniformly in small z. The complete
departure has leading term
sign(p) exp(μt)G in its early time.

The departure on each side settles
to a uniform profile by [414](../414-delays/PLAN.md#step-8-two-sides-of-a-dip)
and [419](../419-oneturn/PLAN.md#consequences-for-the-number-of-changes).
Its absolute winding is that of V
on the positive side and one less
on the negative side. Enter an open
stable neighborhood at a fixed shifted
time and transfer to all small p
of that sign. This proves the assertion
by restricting the neighborhood once.
Thus a second long wait cannot create
a further change here. This conclusion
does not require the parametrization
to meet the graph transversely.

### Count near the original dip changes

Take a late checkpoint in that
neighborhood. At a limiting dip
change the test gives

    f(h)=h^d(c+O(h)),     c≠0,       f_T(h)=f(h)+O(ε)

on a complex disk about zero. This
uses local analytic dependence and
the estimate at a fixed time above.
Division by c(z) in the scalar test
does not affect the order. The order
is independent of the sufficiently
late fixed checkpoint by 414. Every
nearby change must be a zero of f_T.
Conversely each real zero gives the
same dip, and is isolated since
f_T cannot vanish identically for
large T. Thus it is a change.

On a fixed sufficiently small circle,
f_T has the same number d of zeros
inside, counted with multiplicity,
by Rouché's theorem. For real zeros
the bound on f(h) gives (1). The two
real ends have opposite signs just
when d is odd. Hence the number of
sign-changing zeros has that parity.
These are exactly the switches between
the two uniform outcomes. When d=1
there is precisely one real simple
zero. The first two predictions follow.

## Localize the changes near a standing wave

Let a₀ be a limiting change at V of
[420](../420-exits/). Take a fixed
late checkpoint there, keeping its
stable data in the small ball required
in 420, also on a small complex disk in
h=a−a₀. Write p,q for the corrected
amplitudes at this checkpoint, p_T,q_T
for the pure launches at the same
checkpoint. All four functions are
analytic in h and real on the real
axis. We have

    p(0)=q(0)=0,     p_T=p+O(ε),     q_T=q+O(ε)              (3)

uniformly on a small fixed disk by
analyticity of the coordinates. Both
p and q cannot vanish identically,
since the entire neighboring limiting
curve would converge to V.

At changes with p_T=q_T=0 the number
of possible settings is at most d for
large T. Use Rouché on a component
of order d. For all other changes the
outcome is nonuniform, so [420, (2)](../420-exits/PLAN.md#return-to-the-corrected-amplitudes)
gives nonzero p_T and q_T with their
ratio |q_T|/|p_T|^r approaching the
finite set of positive change ratios
on the arc with their signs. Indeed
all such changes approach h=0, and
(3) makes both amplitudes tend to
zero. We use this statement along
arbitrary sequences T→∞.

Choose either component of finite
order as A, and write B for the other.
Use the same letters with subscript T
on the pure curve. Put

    k = order of A,
    s = r if A=p,      s = 1/r if A=q.

Thus |B_T| is bounded above and below
by positive fixed multiples of |A_T|^s
at the latter changes. The exponent s
is irrational.

If along such a sequence

    |h| / ε^[1/(k max(1,s))] → ∞,

then ε=o(|h|^k) and ε=o(|h|^(ks)).
By (3), |A_T| is comparable to |h|^k,
and B_T=B+o(|h|^(ks)). But
|B|/|h|^(ks) tends to zero or infinity
since its order cannot equal ks. This
contradicts comparability. The same
assumption also precludes A_T=0.
Using each available choice of A
gives the exponent w in (2).

## Reduce the counting problem to bounded degrees

Fix the choice of A attaining the
minimum in D. Write

    m=⌊s⌋+1,      D=k+km−1.

We count changes with nonzero p_T,q_T
by assigning each to the nearest
limiting change ratio in its sign
arc, breaking ties by the smaller
ratio. For any one such target write
c for the limiting value of

    |B_T| / |A_T|^s.

For A=p this is the target ratio.
For A=q use its power −1/r. In
either case c>0. Write e for the
order of the target dip test on
the arc of 420. We prove an eventual
bound of **2D³ e** for this target.
Summing over the finite targets and
adding the at most d common zeros
will give (2). The target orders
are finite since 420 gives isolated
changes at dips, so the scalar test
cannot be identically zero there.

### A polynomial valid even close to a multiple root

Suppose the target bound fails along
a sequence T→∞. In one fixed small
complex disk A has only its zero of
order k. On a slightly smaller closed
disk factor

    A_T(h)=U_T(h) W_T(h),

where W_T is monic of degree k with
the k zeros near zero, counted with
multiplicity. They tend to zero by
Rouché and uniform convergence. The
factor U_T tends uniformly there to
A(h)/h^k, interpreted by continuity.
Indeed divide on the circle, then
apply the maximum modulus principle.
In particular |U_T| is uniformly
bounded above and away from zero.

There are polynomials P_T of degree
at most km−1 with

    B_T(h)=P_T(h)+O(|A_T(h)|^m)                              (4)

uniformly in a further fixed smaller
disk. To see this, put F=W_T^m.
Use Cauchy's formula on the preceding
circle with variable z, splitting
the kernel as

    1/(z−h) = [F(z)−F(h)]/[(z−h)F(z)] + F(h)/[(z−h)F(z)].

The integral with the first term
is a polynomial of degree at most
km−1. For the second term take out
F(h). The remaining integral is
uniformly bounded since F(z) is
bounded away from zero on the circle.
The polynomials are real by conjugate
symmetry, or by averaging the formula
with its conjugate reflection.

At every change assigned to the target,

    |P_T(h)| / |A_T(h)|^s → c                                (5)

along the sequence, uniformly over
those changes. This follows from
m>s and (4). Hence P_T is nonzero
at all such points for large T.
This control works arbitrarily close
to the roots of A_T. A fixed-order
Taylor approximation at zero alone
would have no such relative bound.

### Group nearby roots by distance

Take all complex roots of W_T and
P_T, at most D in total. Include
multiplicities. A nonzero constant
polynomial has no roots. For each
assigned setting h choose a nearest
root a, breaking ties in one fixed
order. Put ρ=|h−a|>0. For every
other root b, also allowing b=a,

    max(ρ,|a−b|)/2 ≤ |h−b| ≤ 2 max(ρ,|a−b|).

The lower bound uses both nearest
choice and the triangle inequality.
For this choice of a define

    L(ρ) = ∏_{b root of W_T} max(ρ,|a−b|),
    M(ρ) = |leading coefficient of P_T|
                   ∏_{b root of P_T} max(ρ,|a−b|).

They bound |A_T(h)| and |P_T(h)|
above and below within fixed factors
by the displayed inequality and the
bounds on U_T.

For each a split ρ>0 at the distinct
positive distances |a−b|, assigning
cut points to the interval on their
right. This gives at most D intervals.
On each one,

    M(ρ)/L(ρ)^s = constant · ρ^(j−is),

where i and j count the factors equal
to ρ in the two products. At least
one is present because a is a root.
Thus j−is≠0, and its absolute value is
bounded away from zero uniformly in T
since 0≤i,j≤D and s is fixed irrational.
By (5) any two occupied radii in
this interval differ by a bounded
factor independent of T. The constant
in the displayed formula cancels in
this comparison even if it varies
without bound.

There are at most D² groups by nearest
root and interval. Since the bound
2D³ e was assumed false, choose a
group with at least 2D e+1 assigned
settings for each T in the sequence.
Keep that many distinct settings and
choose any one of their radii R.
All their radii lie between c₁R
and c₂R for fixed positive constants.
Also R tends to zero since all the
settings and the roots of W_T tend
to zero.

### Enlarge the chosen group

Here a still denotes the chosen complex
root. Use the real center x=Re a and
the new coordinate z given by h=x+Rz.
Write θ=L(R). This tends to zero by
the comparison with |A_T| at the
representative point. Consider

    A_T(x+Rz)/θ,           B_T(x+Rz)/θ^s.                    (6)

After taking a subsequence these
converge uniformly on compact subsets
of the complex plane to real polynomials
F,G of degrees at most k,km−1. Indeed
|Im a|≤R using the representative
real point. Each factor

    (x+Rz−b)/max(R,|a−b|)

is an affine polynomial bounded on
each compact set, with bounded
coefficients. Apply this to W_T and
P_T, passing to subsequences of the
coefficients. The factor U_T(x+Rz)
tends to a nonzero constant. For
P_T also use M(R)/θ^s bounded above
and below within fixed factors of c.
Finally (4) gives normalized error
O(θ^(m−s)) on each compact set since
|A_T(x+Rz)|=O(θ) there.

Our 2D e+1 selected points have
bounded real z since their radii
are at most c₂R. Pass to a subsequence
on which each z tends to a real limit.
At **each** such limit z₀ both F
and G are nonzero. The two product
bounds prove this since L(ρ)/L(R)
and M(ρ)/M(R) are bounded above and
away from zero on all selected points.
Moreover |G(z₀)|/|F(z₀)|^s=c by (5).
At least one polynomial is nonconstant.
The chosen root has normalized coordinate
(a−x)/R of modulus at most one. Taking
a subsequence it gives a zero of F
or G by (4) and (6). Neither polynomial
vanishes identically.

## Count settings inside the enlarged group

The following step accounts for
points that could still approach
one another arbitrarily closely
after rescaling. We count with the
orders of the limiting contacts.

### The ratio test

At each distinct real limit z₀ from
the preceding paragraph let l(z₀)
be the order of

    |G(z)|/|F(z)|^s − c                                     (7)

on the real line. This function is
analytic locally since neither factor
has a zero there. Its underlying
positive ratio has logarithmic
derivative

    [F G′ − s G F′]/(F G).

The numerator is a polynomial of
degree at most D−1 and is not
identically zero. Otherwise at any
complex root of either polynomial
their multiplicities would satisfy
mult(G)=s mult(F), by the leading
terms of the logarithmic derivatives.
This is impossible by irrationality,
and a nonconstant polynomial has a
complex root. Thus all orders are
finite. Split the real line by the
real roots of FG into at most D+1
open intervals. On each interval
containing selected limits, the
numerator has at least

    Σ l(z₀) − 1

zeros counted with multiplicity,
by the derivative orders at those
points and Rolle's theorem between
consecutive ones. Hence in total

    Σ l(z₀) ≤ 2D.                                           (8)

### From ratios to a count of changes

In (6) the original signed p_T,q_T
at h=x+Rz are exactly the data form
of [420, (1)](../420-exits/PLAN.md#predictions),
using as its waiting time

    L_T = log(1/θ)/α    if A=p,
    L_T = log(1/θ)/β    if A=q.

Here α,β are the standing-wave rates.
This is a single time L_T→∞ for the
whole selected group. Indeed the
scales of A_T and B_T are θ and θ^s
respectively. The original stable
data stay in the required small ball
on each fixed compact complex z disk
for large T, since h tends uniformly
to zero there.

For each z₀ choose a small complex
disk around it. At a fixed shifted
time u after L_T, the actual states
converge uniformly there to the
complete motion of 420 at time u
with signed parameters

    (P(z),Q(z))=(F(z),G(z)) if A=p,
                         (G(z),F(z)) if A=q.

This is [420's complex convergence](../420-exits/PLAN.md#uniform-convergence-also-for-varying-stable-data)
and (6), shrinking the disk for each
fixed time if needed. The stable data
can vary with z and T. The parameters
are near their real values at z₀.

At z₀ the limit is on the chosen sign
arc up to time translation, at the
assigned change. Its final profile
is a particular dip. For nearby real
z write the limiting parameters as

    P(z)=σ (1−b(z)) exp(α t(z)),
    Q(z)=τ b(z) exp(β t(z))

with the fixed signs σ,τ and 0<b(z)<1.
These functions are real analytic.
Indeed the ratio |Q|/|P|^r uniquely
sets b by b/(1−b)^r, with derivative
strictly positive. For A=q take
the power −r of |G|/|F|^s first.
Then t follows by a logarithm.
Thus b(z)−b(z₀) has order exactly
l(z₀) from (7). By [420, (9)](../420-exits/PLAN.md#the-family-leaving-v)
the second parameter just translates
the arc's time.

Choose u sufficiently late for the
scalar dip test on a neighborhood
above. Its value on the limiting
motion is analytic jointly in b and
the shift t near b(z₀),t(z₀). This
follows from the two exponential
parameter formulas and analytic
dependence in 420 at fixed u. No
general analyticity theorem in time
is needed.

For **each fixed shift** near t(z₀)
the order of this analytic test in
b−b(z₀) is the target dip order e.
Indeed u can be chosen late enough
for that entire bounded range of
shifts. The order is the first
order of an unbounded trajectory
coefficient by [414, Step 3](../414-delays/PLAN.md#step-3-read-the-first-failure-of-the-local-test).
The proof uses an analytic state curve
at the checkpoint and exponential
splitting there, both verified for
the arc in 420. Restricting those
coefficient functions to a later
time interval does not change the
first unbounded order.

Consequently the joint test has a
factor (b−b(z₀))^e times a nonzero
analytic function locally. The lower
coefficients vanish for every such
shift, and the coefficient of order e
is nonzero at t(z₀). Substitution of
the varying b(z),t(z) gives order
exactly e l(z₀) in z.

Take a still smaller closed disk
at z₀ with just this limiting zero,
and choose these disks disjoint for
the finitely many distinct z₀. The
actual tests at the indicated times
converge uniformly on them by 420
and analyticity of the scalar test.
Rouché gives at most e l(z₀) distinct
real zeros there for large T. Each
selected point tending to z₀ must be
such a zero. Indeed any real state
in the test neighborhood failing the
test goes to a uniform outcome.
This argument includes arbitrarily
tight clusters even when derivatives
vanish at the limit.

Summing and using (8) allows at most
2D e selected points. This contradicts
our selection and proves the claimed
eventual count near that standing
wave. Together with (1) and the
fixed regions of uniform outcomes,
this proves the uniform bound.

## Why the hypotheses on persistence matter

The following are examples of other
analytic curves of reflected states
of the same equation. Their perturbations
are O(ε) on fixed complex disks, and
also after any fixed forward time by
local analytic dependence. We do
not assert these particular perturbations
occur as T changes in 410.

### A dip

At a dip take the scalar test above,
with stable coordinate zero. The test
p can be assigned directly by varying
the initial state by pG. Work on a
small interval around zero with
unperturbed p=h^d.

* At even d the contact disappears
  for p=h^d+ε and becomes two simple
  switches for p=h^d−ε. The latter
  movements have size ε^(1/d).
* At every d the perturbation
  p=∏_{i=1}^d (h−iε) gives d simple
  switches. Thus the count bound d
  cannot be improved for arbitrary
  analytic curves.

Even the choice h²+ε sin T with
ε=exp(−ΔT) alternates between no
real contacts and two along sequences
of increasing T. A uniform count bound
alone does not enforce stabilization.

### A standing wave

Use as states the complete motions
of 420 at their time zero, with the
following choices of signed P,Q near
zero. These are analytic by 420,
including at the pair (0,0) giving
the standing wave itself. At nonzero
points the final profile follows
exactly from the signs and the ratio
|Q|/|P|^r, by time translation.

1. Start with P=h^d and Q=0. At
   h=0 the final profile is V, and
   each punctured side has the pure
   slow outcome. Replace Q by ε>0.
   On each half, every change ratio c
   on the corresponding sign arc
   now gives a change at

       |h| = (ε/c)^(1/(rd)).

   These lie inside the fixed interval
   for small ε. At least one per
   half is a switch of the count by
   420. This can occur even at d=1.
2. Start with P=0 and Q=h^d. Replace
   P by ε and Q by h^d−ε. On the
   positive half, each change ratio c
   on either arc with P>0 now occurs
   at

       h^d = ε ± c ε^r,

   with the sign of Q on that arc.
   These h are asymptotic to ε^(1/d).
   In each example the ratio passes
   strictly through every indicated
   value, so the switches are genuine.

These examples attain the displacement
orders in (2). Indeed on each unperturbed
axis the corresponding corrected
component has order d, the other is
identically zero. To see the order,
the derivative of the complete state
map at (0,0) in P,Q is G₁,G₂ by
[420, (8)](../420-exits/PLAN.md#the-family-leaving-v)
and its O(R_*) error. The estimate
applies up to time zero for small
parameters by shifting a fixed early
observation time with (9) there.
At a later fixed checkpoint each
derivative just acquires its exponential
factor. By (6) of 420 the corrected
components have these same linear
coordinates.

For exact vanishing use the same
symmetries as on [420's axes](../420-exits/PLAN.md#a-pure-direction-always-leads-to-a-uniform-wave).
At real V the operations conjugation
and negative half-translation fix
the slow and fast axes respectively,
reversing the other mode. At imaginary
V use negative half-translation and
half-translation with conjugation
respectively. Here half-translation
adds 8π to position. Each operation
fixes V, commutes with the evolution
and preserves the stable graph.
On a state fixed by that operation
the growing projection after subtracting
the graph therefore has only the
fixed direction. In the slow case
the coefficients W_{kα} in (4) of 420
are also fixed, by induction in that
integral equation with invariant
stable data. Thus no fast correction
arises from any power of p. On the
fast axis p=0 directly by (6) there.
This proves the assertion on the
corrected orders.

## Finite checks before scoring

Use standard Python with integer and
rational calculations only, one CPU,
no pilots. These checks concern the
examples and arithmetic of the bounds.
They cannot identify any actual change
or order of contact on the curves of
410. In particular the proof of the
eventual upper bound needs independent
review.

### How a contact splits

Use the four dip test polynomials on
a common local scale t>0, with h=tx.
Divide the test by t^d. For d=1,…,16,
use in order

    0     x^d,
    1     x^d−1,
    2     x^d+1,
    3     ∏_{i=1}^d (x−i).

The perturbation parameter above is
t^d for 1 and 2, t for 3. Use the
interval [−d−1,d+1] in x. Every row
models an actual local test for all
sufficiently small t. We do not choose
a numerical t for the wave equation.

In `contacts.csv` give 64 rows in this
order. Give d, case, the signs at the
left and right ends as ±1, number of
distinct real roots in the interval,
sum of their multiplicities, number
of sign-changing roots and the sum
of the distinct roots. Use integers.

The driver uses the factored formulas,
checking every indicated root and both
endpoints. The checker constructs the
expanded polynomial, enumerates the
integer roots strictly between the
endpoints and finds their orders by
successive differentiation. Require
that these exhaust the real roots
by the following independent count.

Use x for the distinct root count in
case 0 and the given polynomial in
all other cases. They now have simple
roots. For cases 1 and 2 this follows
from the derivative, and for case 3
from the product. Starting with this
polynomial and its derivative, append
the negatives of successive division
remainders until a nonzero constant.
Use the difference in sign variations
between left and right ends, ignoring
zeros. Indeed adjacent polynomials
have no common zero by the remainder
identities. At an interior member's
zero its two neighbors have opposite
sign, so the variation count is unchanged.
At a root of the first member it drops
by one since the second member is the
derivative. This proves the count.

Predict the parity rule for all rows.
Case 0 has one root of order d, case 3
has d simple switches, and cases 1 and
2 give one switch each at odd d versus
two and zero respectively at even d.

### How tightly the settings are confined

Use the [ratios.csv of 420](../420-exits/ratios.csv)
unchanged, or the same local name for
an isolated run. Require its two cases,
header and exact SHA-256 digest

    c84911bf5a4829a0b8d6529c6b4301b271fb674d02a9b5022438dddb9bd6fdff

and verify n=⌊r⌋ strictly from each
stored interval. The input bounds
use [420's verification](../420-exits/check.py).
Use case 0 then 1 as in that study,
each with d_p then d_q ranging over

    1,2,3,8,16,∞

in order. Skip only ∞,∞. Write zero
for an infinite order in an input
column. Use both stored r bounds
to compute the w interval by (2).

Give 70 rows in `scales.csv` in this
order. All fields are integers.

* Case, d_p, d_q, d, D, 2D³. The last
  is the coefficient of S in the
  upper bound, without any assumed
  value for S.
* Lower and upper w in units of
  10⁻²⁰, exact on this grid. Lower
  and upper 1/w in units of 10⁻³⁰
  rounded outward using the opposite
  endpoints, retaining exact values.
* The least integer K≥0 for which
  ε=2^(−K) gives ε^(1/w)<2⁻⁶⁴.
  Thus K>64w with strict inequality.
  This compares only the power law.
  It provides no guarantee of that
  absolute displacement when the
  unknown constant is included.

Use fractions and the displayed
formulas in the driver. In the
checker enumerate the available
choices of A and derive each
degree bound as k+km−1, using the
smallest m strictly above s. Check
the reciprocal fields by integer
cross products and adjacent grid
points, and K by two adjacent tests
at both w endpoints. Require that
the same K works throughout, with
K−1≤64w<K. If unresolved keep the
K for the lower w for diagnostics.

Predict

* D=2d−1 on exactly 20 rows in
  each case. The two candidate
  degrees tie only at d_p=2,d_q=3
  in the imaginary case.
* In the imaginary case K=64d+1
  on every row. In the real case
  K=64d_q+1 whenever d_q is finite.
  Otherwise K exceeds 4·10¹⁴.

Verify every header, entry, order
and count on both tables. Keep all
misses including equality on strict
tests. Mark conclusions affected by
any failed control or disagreement
as unresolved. Run all checks by
default, with `--details` on the
checker for extra counts. Aim for
seconds on one CPU.
