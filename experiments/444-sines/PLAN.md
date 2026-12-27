# 444 · Three averages for the 400-site ring?

[438](../438-bandwidth/) gives a
four-average rule for 1 to 100 turns
when the speed may vary by 100.
Two averages can miss a prime by
[432](../432-harmonics/). Here we
test three. We predict that even
with a small error on each average,
**three suffice**. The first rule
needs just three short decimals.

We will then try to close all the
gaps in the middle column of
[438's finite comparison](../438-bandwidth/README.md#finite-guarantees).
The goal is to prove both how few
measurements can work and how many
are necessary, on those specific
grids.

## Same instrument at every size

Take M=10,20,40,80, N=M² and J=4N.
Use [432's unit wave](../432-harmonics/PLAN.md#the-instrument)
with unknown integer count 1≤n≤N,
unknown start φ in turns and real
C¹ periodic f of period one,

    u_j=exp(2πi(nj/J+φ+f(j/J))),
    n+f′>0,       |f′|≤J/4.

Use radians below. Set a=2π/J,
β=π/J. The J steps between neighbors
have directions conjugate(u_j) u_{j+1}
with indices modulo J, and angles

    θ_j>0,     |θ_j−an|≤π/2,     mean θ_j=an.

Hence 0<θ_j≤π. All strictly
admissible lists with the correct
mean are possible by [428](../428-neighbors/PLAN.md#which-step-lists-are-possible).
The mean always gives every site
weight 1/J.

Give the observer only the first d
consecutive harmonic averages

    R_l = mean exp(i l θ_j),    l=1,…,d,

each with arbitrary disk error
of radius η=e/J, e=0 or 1/4.
We require certainty for all
allowed waves and errors with
exact positions and processing.
The tasks are recovering n and
just deciding if n is prime, with
one a nonprime. For both tasks
predict the following minima.

| J | Exact reports | e=1/4 | Previous sufficient d |
| ---: | ---: | ---: | ---: |
| 400 | 3 | 3 | 4 |
| 1,600 | 4 | 4 | 4 |
| 6,400 | 5 | 5 | 5 |
| 25,600 | 5 | 5 | 6 |

These forecasts assume we still
report the lowest d harmonics.
Other choices of frequencies or
individual local angles could have
different costs.

## A short rule for 400 sites

Rotate report l through −lπ/2.
Its vertical component estimates
the mean of sin(lx_j), where
x_j=θ_j−π/2 belongs to [−π/2,π/2].
Use a weighted sum of the components
with coefficients A_l and add π/2
to estimate an. Define

    P(x)=Σ_{l=1}^d A_l sin(lx),       F(x)=x−P(x),
    E=max_{0≤x≤π/2} |F(x)|,           W=Σ |A_l|.

Oddness and the triangle inequality
bound the error by E+ηW. Thus

    J E + e W < π                                             (1)

suffices to recover n by dividing
by a and rounding. Use

    P(x)=1.650 sin x − .445 sin(2x) + .084 sin(3x).             (2)

Here W=2.179. Predict E<.0055.
This leaves room in (1) at both
error levels with J=400.

We can check this on the whole
half-circle. In u=cos x,

    F′(x)=.110−.894u+1.780u²−1.008u³.

The signs at u=0,.4,.8,1 alternate.
These three roots and the two
endpoints give every possible
extreme on the positive half. We
will bracket all of them.

### Two reports can already agree exactly

Here is a direct check using
[432's construction](../432-harmonics/PLAN.md#prove-a-failure-with-two-harmonics)
at J=400. Use p=97 and p+1=98,
h=a(p+1/2). Make a list y_j from

    v,       q−r,       −q−r

with 80,160,160 entries respectively.
Choose

    v=as+β,     r=(v−5β)/4,      C=sin v/(4 sin r),   cos q=C.
    D(s)=sin(2v)−4 sin(2r)(2C²−1).

Use s between 79.947792770 and
79.947792771 from [the earlier
bounds](../432-harmonics/witnesses.csv).
Require opposite strict signs for
D at the two ends. Check throughout

    0<r<π/2,      0<v−r−2β<π,       cos(v−r−2β)<C<1.          (3)

There is then a root with
0<q<v−r−2β. At that root the
mean y_j is β and the means of
sin y_j and sin(2y_j) are zero.
For the latter two identities,
sum the two terms shifted by −r
and use cos(2q)=2C²−1.

In particular |y_j|≤v<h, so
h−y_j and h+y_j form two lists
of positive steps. Their means
are ap and a(p+1), with deviations
at most v+β<π/2. Both waves exist.
Rotating their reports back by
l h gives conjugate means with
zero imaginary part at l=1,2.
Thus both reports agree, even
with zero error. This rules out
**every** decoder using only those
reports. The two tests together
would prove the exact minimum
in the first row of the forecast.

## How close can the angle rule get?

For higher orders, first try to
equalize the alternating extremes
of F. The following tests need no
assumption about convergence of
the procedure used to choose P.

At d+1 decreasing positive points
π/2=x₀>x₁>⋯>x_d>0 suppose

    L=min_{0≤i≤d} (−1)^i F(x_i)>0.

Then **every** sine polynomial of
degree at most d has uniform angle
error at least L. Indeed one with
smaller error differs from P with
strictly alternating signs at the
points, hence has at least d zeros
of the difference between them.
The difference is sin x times a
polynomial of degree at most d−1
in cos x, by the sine recurrence.
This is impossible. Thus L bounds
the best uniform approximation from
below. Checking all stationary
points and the endpoint bounds
it from above by E.

To find the stationary points
use the exact polynomial

    F′(x)=1−Σ l A_l T_l(cos x),      T_l(cos x)=cos(lx).        (4)

Find d disjoint brackets strictly
inside (0,π/2), with opposite
strict derivative signs at their
ends. By degree they contain all
the roots, one each. Use the roots
in decreasing angle order after
the endpoint in the alternating
test. The remaining endpoint zero
has F(0)=0.

We will compare L and E. This only
tests approximation by sines, with
no error allowance. To bound what
can be learned with **any** decoder,
including ones that process noisy
reports nonlinearly, we need actual
pairs of admissible waves.

## From real weights to physical steps

At the three larger sizes use
p=N−3, prime in each case. As
before put

    h=a(p+1/2)=π/2−5π/J.

Use d+1 positive angles u_i<h,
with signed integer multiplicities
m_i. For each take |m_i| copies
of sign(m_i) u_i. Fill remaining
sites with zero offsets. We want

    Σ |m_i| ≤ J,        Σ m_i u_i = π,
    Σ m_i sin(l u_i) = (−1)^(l+1) e        for 1≤l≤d.          (5)

The resulting list y_j has mean β.
All |y_j|<h and |y_j−β|<h+β<π/2.
The step lists h−y_j and h+y_j
therefore have the right speeds
and positive steps. This includes
the most negative offset for the
smaller count. As above both lists
are possible on C¹ waves.

After rotation by −l h the two true
reports are conjugates with imaginary
parts ±e/J up to sign. Allowed errors
can move both to their midpoint.
They become identical for all d
reports, which precludes certainty
even for the prime label alone.

### Why try alternating angles?

For a proposed P on a slightly
shorter interval, the real linear
equations in the masses in (5)
would give

    Σ m_i F(u_i) = π − e Σ (−1)^(l+1) A_l.

If the coefficients have signs
(−1)^(l+1), this is π−eW.
When F(u_i) alternate at equal
absolute value D and the mass
signs match, we would need exactly
(π−eW)/D sites before rounding.
That suggests how to get close
to (1) from the other direction.
We still have to fit the shorter
arc, round the masses to integers,
and enforce (5) exactly.

### A certificate after rounding

Fix the signed integers. Let
G(u) be the d+1 differences in
(5), with the sum of angles first,
omitting the site inequality.
At a trial vector w let G₀ be a
rational approximation using π
and all sines rounded to the nearest
multiple of q=2⁻⁹⁶. Approximate the
Jacobian by a matrix H with first
row m_i and other rows

    l m_i round_q(cos(l w_i)).

Use maximum absolute vector norm
and maximum absolute row sum for
matrices. With S=Σ |m_i|, check
H invertible and compute C=‖H⁻¹‖.
Put r=2⁻⁴⁰. Require

    0<w_i−r<w_i+r<h,         S≤J,
    C (‖G₀‖+(S+1)q) < r/2,
    C S d (q+d r) < 1/2.                                      (6)

On this closed cube of radius r
about w use u ↦ u−H⁻¹G(u).
The center displacement is below
r/2 by (6), since each residual
error is at most (S+1)q. For its
derivative use ‖G′−H‖≤Sd(q+dr)
from the unit Lipschitz constant
for cosine. This makes the map
a contraction into the cube.
Its fixed point satisfies (5)
exactly. A tiny residual alone
would not give this conclusion.

### What it costs

Keep [432's accounting](../432-harmonics/PLAN.md#counting-the-measurements).
Use J samples and conjugations,
dJ complex products, d(J−1)
additions, d scalings and d
complex readings. At d=3, J=400
that is 1,200 products, saving
400 compared with [438](../438-bandwidth/).
The rotations by multiples of π/2
only need component choices and
signs. Then take d real weighted
terms and round as in (1). Pay
separately for preparing the fixed
weights, and for using arithmetic
or a list of labels after recovering
the count.

At positive e use a disk allowance
of 1/(4J) per complex average.
For example 1/(8J) absolute error
on each real component suffices
to meet that specification. There
is no extra allowance for uncertain
sample positions, errors in the
individual steps or in processing
the reported numbers. Keeping the
individual angles would instead let
us sum the positive changes, with
[other precision and readout costs](../432-harmonics/PLAN.md#two-alternatives-with-the-same-sites).

## Finite controls before scoring

Use two standalone standard Python
programs on one CPU. Use exact
fractions, integers and rational
bounds, no pilots and no input
tables. Do not change an order,
coefficient, grid or iteration
count after seeing the results.

### First check 400 sites separately

Always test (2) on its own. Check
the four derivative signs as
displayed and enclose the three
extrema by the bracket procedure
below, starting with this very
polynomial. Compare E with .0055,
W with 2.179 and (1) at both e.

Check (3) and the strict signs of
D directly, independent of any
new approximation. Use endpoint
bounds on sine and cosine, or
an endpoint enlarged by the
argument interval width using the
unit Lipschitz bound for the whole
interval of s. Check v<h and
v+β<π/2. The endpoints, (3)
and both inequalities for v are
controls for this example.

### Propose weights on a chosen interval

Write R for rounding to the
nearest multiple of q=2⁻⁹⁶,
ties toward positive infinity.
Always round **only** as specified.
Use B=π/2 to estimate angles
on the full required half-circle.
Use B=π/2−32/J to propose mirrored
offsets on a slightly shorter
arc. In either case put b=R(B)
and initialize

    x_i=R(b R(cos(iπ/(2d+1)))),       0≤i≤d.

Keep x₀=b. With all trig entries
rounded as shown, solve the d+1
linear equations exactly,

    Σ_{l=1}^d A_l R(sin(l x_i)) + (−1)^i D = x_i.

Now round the coefficients A_l
by R. Find d proposed stationary
angles as specified next. Replace
x₁,…,x_d by those angles, largest
first. Do six such updates, then
solve and round the coefficients
a seventh time and find the final
stationary angles. Use b followed
by these last angles for the
mirror proposals. For the full
arc check the actual endpoint
π/2 in the certificate.

### Propose and then certify stationary angles

For proposals evaluate the exact
polynomial in (4) at R(cos x).
Use the sign at x=j b/64 for
j=0,…,64. Use the positive sign
for exact zeros. Require exactly d
changes. Bisect each sign change
60 times with this same test on
the exact midpoints. Use R of
each final midpoint as the proposal.
For the direct rule (2) use
b=R(π/2) and the exact decimal
coefficients, with **no updates**.

For each final proposal enclose
the actual derivative using the
separate R(cos(lx)) with allowance
q per cosine. Require opposite
strict signs at the two ends of
a bracket of radius 2⁻⁵⁶ about
each proposal. Require all brackets
disjoint and internal to (0,B).
Failure of a proposal test gives
no successful certificate for
that construction.

On the full arc evaluate F at
the proposed centers using each
R(sin(lx)) with allowance q.
Enlarge the result by

    2⁻⁵⁶ (1+Σ l |A_l|)

on each side for the whole bracket.
Use the exact sines at π/2.
Check the signs required by L
at the stationary points and that
endpoint. Bound E above and below
using all these intervals. The
largest absolute value of a
candidate from each interval gives
a bound on the maximum, by taking
the largest upper bounds and the
largest lower bounds separately.
Apply the corresponding minimum
test to L. The signs and L test
serve to assess optimality. They
are unnecessary for (1) itself.

### The first table

In `envelopes.csv` save 42 integer
rows with fields

    rule M J e4 d products A1 A2 A3 A4 A5 A6 W10 L10 E10 pass

Use rule 0 for (2) at M=10 and
rule 1 for the full arc proposals
at each M and d=2,…,6. Sort by
rule,M,e4,d increasing, with e4=4e.
Use products=dJ. Store coefficients
in units q/1000, zero for l>d.
Give W,L,E rounded down after
multiplication by 10¹⁰. Use the
signed minimum for L, even in
assessing the direct rule. Compare
(1) **before** rounding. Use pass=1
on success and 0 on strict failure.
If a proposal or required bracket,
floor or comparison cannot be
resolved, use pass=−1. Keep the
coefficients if available. Use
zero placeholders for unavailable
values from A1 through E10. Leave
claims requiring missing quantities
unresolved.

### Mirror proposals and second table

Use the shorter interval at the
following M,d for both e.

| M | d |
| ---: | ---: |
| 20 | 3 |
| 40 | 4 |
| 80 | 4, 5 |

Use the final shorter-arc proposals
as angles u_i, including u₀=b.
Solve (5) linearly for real masses
using R(π) and R of each sine.
Round each signed mass to the
nearest integer with ties toward
positive infinity. These give m_i.
Keep the masses even if the site
total S exceeds J. When S≤J and
every mass is nonzero, start w at
these proposed angles and use eight
Newton updates

    w ← R(w−H⁻¹G₀),

recomputing H and G₀ at each step
and rounding the final vector
componentwise in each update.
Stop the proposal early if a trial
vector has any |w_i|>2 or a needed
linear system is singular. Test
(6) on the final w using recomputed
G₀,H.

In `mirrors.csv` use eight rows in
increasing M,e4,d order. Save

    M J p e4 d m0 m1 m2 m3 m4 m5 S w0 w1 w2 w3 w4 w5 code

with w_i in units of q and zero
for i>d. Use the following codes.

* 1 means (6) passed.
* 0 means S>J, a zero mass, a
  singular system after rounding
  the masses, an early stop on
  |w_i|, or a failed inequality
  in (6). Keep the last vector w
  available, using the initial
  one if the updates were skipped.
* −1 means the proposed angles,
  real masses or a required rounding
  or comparison were unresolved.
  Keep available quantities with
  zero for unavailable ones.

Only code 1 establishes a collision.
A failure to find one gives no
evidence of a mathematical separation.

### Predictions

Use these additional forecasts,
separate from the controls.

* At 400 sites expect E<.0055 and
  success for (2) at both e.
* In each full arc proposal of
  rule 1 expect 0<L≤E and
  E−L<10⁻¹⁰. At d=3 predict
  E<.0045. Expect W to increase
  strictly from d=2 through 6.
* Expect the **first** passing
  d among the rule 1 proposals
  to match the forecast table at
  each size and error. Expect this
  independently for the necessary
  d supplied by the collisions.
  In the mirror table predict
  success on every attempt with
  d<5 and S>J on both attempts
  at d=5.

Use the best available mathematical
bounds, including [438's already
checked upper orders](../438-bandwidth/orders.csv)
in the table at the start. The
earlier [exact two-report examples](../432-harmonics/witnesses.csv)
are available at all four sizes.
Independently, a certified mirror
here carries to every larger listed
grid with the same d and e. Keep
all its signed angles and integer
multiplicities, fill with additional
zero offsets and use the new p,h.
Then h increases and (5) still
holds. The same construction works
at larger allowed e with the old
target in (5). A d-report collision
also works with fewer reports.

Score the proposed upper and lower
orders separately for **these new
tests**, using the direct replay at
400 as a lower example and using
the transfers above. For the lower
forecast take one plus the largest d
certified to fail. When the bounds
meet, both tasks have that exact
minimum. Keep an open interval if
they do not. Keep all forecast
misses even if other estimates
succeed.

### Two independent routes

Use [428's two π bounds](../428-neighbors/PLAN.md#two-calculation-routes)
with 128 arctangent terms and the
next term. For all four grids
check p=N−3 is the last prime,
p+1 is even, and the center h and
allowances match (5). Use [432's
two classroom lists](../432-harmonics/PLAN.md#independent-calculations).
The driver strikes all second and
later multiples for 2 through M.
The checker removes products in
range of any two integers at least
two. Use no external tables for
these checks.

Use rational enclosures with at
least 180 fractional bits in the
working grid for trigonometric
evaluations. Every required R must
be justified. Use exact values on
known quarter turns. Rational
rounding with ties uses the stated
rule. Keep all intermediate linear
systems rational, including their
solutions before snapping.

* In the driver evaluate sines
  and cosines by Taylor expansion
  at zero through degree 160 with
  absolute remainder at most
  |x|^161/161! on |x|≤12. Use
  the recursion T_l=2u T_{l−1}
  −T_{l−2} with T₀=1, T₁=u.
  Solve the linear equations by
  elimination and form H⁻¹ by
  augmenting with the identity.
  Evaluate D(s) directly in (3).

* In the checker divide the
  argument by eight and use
  40 alternating terms each for
  sine and cosine with the next
  term bounding each remainder,
  since |x/8|≤1.5. Double the
  angle three times. Use T_l
  from the even powers of i√(1−u²)
  in (u+i√(1−u²))^l. Replay
  the proposals with determinants
  and column replacements. Use
  cofactors for the inverse norm.
  Clear the positive denominator
  in C for the signs of D and
  comparisons in (3).

Require 42 and eight rows, both
headers and every entry checked
by default. Offer `--details`
in the checker for extra reporting.
Keep the short rule, the earlier
two-harmonic test, the proposed
weights and each of the mirror
tests separate. Report unresolved
controls and disagreements with
the affected claims. Review the
analytic implications separately.
Aim for seconds to minutes on a
single CPU.
