# 408 · What initial peaks can hide extra crossings?

[405](../405-slip/) predicts a common
location for the loss of one turn. Two
or more zeros might still fall inside
that shrinking window. How much control
on the launch suffices to count them?
Do we need to inspect the whole ring?

## Use two small parts of the launch

Keep the setting and notation of [405](../405-slip/PLAN.md#which-small-launches).
Use the continuous ring of length 16π
and the complex equation

    u_tt + u_t/2 = u_xx + (1−|u|²)u.

Use the families (2) there, with field
of class C¹ and continuous velocity.
In particular b is the alternating
coefficient, 0<|b|→0, and the equal
coefficient c satisfies |c|/|b|^(λ/Λ)→0.
The state difference from the stationary
two-turn wave Q at launch is bounded in
H¹×L² by K(|b|+|c|) for a fixed K. Set

    T=log(1/(16 |b|))/Λ,
    x₀=0 for b<0,      x₀=8π for b>0.

Use the [limiting wave U of 402](../402-branch/)
and require the full results of 405,
including its single crossing at time
t₀ and position zero. At that point let

    U_t=−A,      U_x=iB,      C=exp(t₀/4) A.

These directions follow from reflection
with conjugation. We predict 0<A<B and
.16<C<.19. All estimates here use the
time convention of 402 and 405.

Take any fixed small radius δ>0. Inspect
the two intervals on the ring of radius δ
around

    X₊=x₀+(T+t₀),       X₋=x₀−(T+t₀).

They may overlap or coincide. At launch
write v=u_t(0) and w=u_x(0). Use the
two measured peaks

    p₊=exp(−T/4) sup_{|x−X₊|≤δ} |v(x)+w(x)|,
    p₋=exp(−T/4) sup_{|x−X₋|≤δ} |v(x)−w(x)|.             (1)

### Predictions

Choose two nonnegative finite budgets
a₊,a₋ for the respective upper limits
of (1). Define

    D(a₊,a₋)² = [(a₊+a₋)/(2C)]²
                  + [(a₊−a₋)/(2 exp(t₀/4) B)]².           (2)

* If D(a₊,a₋)<1, every sufficiently
  late member of the sequence has exactly
  one zero. It is transverse. No additional
  peak bound outside the two intervals
  is needed.
* For **every boundary pair** D(a₊,a₋)=1
  and any positive integer n we predict
  a sequence with p₊→a₊ and p₋→a₋ and
  **exactly 2n+1 transverse zeros** in
  its future. The winding alternates
  between +2 and +1. The examples can
  even have n growing to infinity.
  Thus upper limits alone cannot guarantee
  uniqueness on the boundary or anywhere
  outside, since larger budgets allow a
  pair on the boundary.
* As a single measurement on the whole
  ring use either of the following.

      exp(−T/4) (‖v‖∞+‖w‖∞),
      exp(−T/4) sup_x (|v(x)|+|w(x)|).

  For each we predict **the same sharp
  threshold C**. An upper limit strictly
  below C guarantees uniqueness. An upper
  limit equal to C permits the examples
  with a₊=a₋=C, with both measurements
  tending to C at once.

These are asymptotic tests on sequences.
Equality in an upper limit allows individual
values slightly above it. No claim at a
prescribed finite T is intended. The sharp
threshold concerns the number of zeros.
The permanent count and location to o(1)
are already fixed by 405.

## What reaches the crossing?

Take b<0 after translating by 8π if
necessary. Compare u(T+t,x) with U(t,x)
on bounded t windows. By 405 all zeros
are within o(1) of (t₀,0) in these
coordinates. Also u(T+t)→U(t) in H¹
uniformly on every fixed time window.

For the difference e=u−U in the shifted
clock, the characteristic errors

    q_±=e_t+e/4±e_x

travel at speeds ∓1 with decay rate 1/4.
The [integral argument in 405](../405-slip/PLAN.md#why-the-peak-condition-permits-counting-individual-zeros)
gives, uniformly on fixed windows,

    q_±(t,x)=exp(−(T+t)/4)
                   (v±w)(x±(T+t)) + o(1).                (3)

Indeed the only use of 405's additional
peak condition was on the transported
initial term. In (3) we keep that term.
The bounded initial field and limiting
derivatives contribute o(1) after decay.
The integral over the last R units tends
to zero by field convergence, while the
earlier part costs O(exp(−R/4)) by the
uniform energy bound. This gives (3)
without any global derivative assumption
beyond the stated regularity.

The spatial arguments for points within
o(1) of this crossing lie in the windows
of (1) eventually, separately for each
sign. Even if the two windows overlap,
(3) uses their respective characteristic
components. In applications one can
allow a fixed error in locating their
centers by adding that allowance to
each radius.

### Rule out a singular average derivative

Identify complex numbers with real vectors
in the plane. Write L(h,k)=−A h+iB k.
The derivative of U approaches L at the
crossing. For u the extra derivative on
a unit direction (h,k) is

    e_t h+e_x k = [(h+k)q₊+(h−k)q₋]/2 − e h/4.

Since the field error vanishes, (3) bounds
its magnitude, uniformly near the crossing
on any shrinking neighborhood, by

    exp(−t₀/4) [a₊|h+k|+a₋|h−k|]/2 + o(1).               (4)

The maximum of the leading expression
divided by |L(h,k)| is D(a₊,a₋).
Indeed choose signs independently in
the absolute values and maximize the
resulting linear functions on the ellipse
A²h²+B²k²=1. By Cauchy–Schwarz after
rescaling the coordinates, the equal-sign
choice gives (2) after squaring. The
opposite signs interchange A and B
and give no more since A<B. The same
maximum applies on unit directions by
homogeneity.

If uniqueness or transversality fails
infinitely often, take two zeros and
their joining segment, or a single
degenerate zero. In each case an average
derivative (a point derivative in the
second case) must annihilate a unit
direction. These segments lie within
o(1) of (t₀,0) by 405. When D<1,
(4) and |L(h,k)|≥A give a strict gap
from cancellation also after averaging.
This contradiction proves the first
prediction. Each whole-ring quantity
bounds both peaks, so a common upper
limit below C suffices as well.

## Make a prescribed number of crossings

Fix any boundary pair. Put

    r=(a₊−a₋)/(a₊+a₋),          s=r(A/B)²,
    d=(1,s),                     D₀=L(d)=−A+iBs,
    ω₊=(1+r)(1+s)/(2(1+rs)),
    ω₋=(1−r)(1−s)/(2(1+rs)).

Thus |r|≤1, |s|<1, both weights are
nonnegative and their sum is one.
The direction d attains the maximum in
(4). The following identities follow
from (2) at equality.

    |D₀| = A√(1+rs),
    a_± = C (1±r)/√(1+rs)
        = exp(t₀/4) 2|D₀| ω_±/(1±s).                     (5)

We will use two pulses built from a
single real function g that changes
sign repeatedly.

### A profile with very small negative slopes

Fix n≥1 and 0<η≤1. Start with g(0)=0.
For j=0,…,n−1 on j≤t≤j+1 put

    g(t)=(−1)^(n−j) η (t−j)(j+1−t).

The slopes agree at joins. At n we
have g(n)=0 and g′(n)=η. Continue by
prescribing g′ as follows.

* Rise linearly from η to H on [n,n+1],
  where H=(6n+5−η)/(4n+4).
* Keep the value H for 2n+1 units.
* Fall linearly to 1 over the next unit,
  reaching it at t=3n+3.
* Keep g′=1 thereafter.

We have 1<H<3/2. The integral after n
to 3n+3 equals (η+1)/2+(2n+2)H=3n+3,
so g(t)=t thereafter. Extend g oddly.
Then g is C¹ with precisely the simple
roots −n,…,n. Its slope at any such j
equals (−1)^(n−j)η. Put F(t)=g(t)−t.
It has compact support, and

    ‖F′‖∞ = 1+η.                                           (6)

### Put the profile at the limiting event

Use a small length h>0 and coordinates
τ=(t−t₀)/h, ξ=x/h. Define the free wave

    V(τ,ξ)=D₀ [ ω₊ F((τ+ξ)/(1+s))
                    + ω₋ F((τ−ξ)/(1−s)) ].

At time t₀ take data for a new solution
U_h by adding

    h V(0,x/h),       V_τ(0,x/h)

to U and U_t respectively. Use the chart
about zero, with h small enough to keep
the support strictly inside that chart.
The initial field perturbation is O(h)
in sup norm, and the perturbations in
slope and velocity are bounded on a set
of length O(h). Thus the state change
is O(√h) in H¹×L². Constants here may
depend on n and η.

We need to go backwards as well as forwards
from these data. On any **fixed** time
interval the [local theory of 355](../355-dip/PLAN.md#what-compactness-gives-without-the-lower-barrier)
works in either direction. For example,
run the mass-one wave without damping and
treat damping or its reversal as a bounded
velocity term in the integral equation.
The energy in reversed time grows at
most at its current value since half
the integrated squared velocity is one
of its terms. This gives continuation
for every finite time. Continuous dependence
on each such interval gives convergence
of U_h to U in the state norm uniformly
in time. The [transport formulas of 405](../405-slip/PLAN.md#reuse-the-residual-test-with-nonzero-starting-errors)
give C¹ fields by using continuous data
and forcing, also in reversed time.

### The scaled limit and its roots

On any fixed bounded set of τ,ξ we have

    U_h(t₀+hτ,hξ)/h → L(τ,ξ)+V(τ,ξ)                        (7)

in C¹. We also need control **outside**
these scaled sets. Put
Z=exp((t−t₀)/4)(U_h−U). Then

    Z_tt−Z_xx = Z/16+exp((t−t₀)/4)[f(U_h)−f(U)],
    f(u)=(1−|u|²)u.

On a fixed physical interval about t₀
the right side is bounded by a constant
times |Z|, by the uniform state bounds.
At t₀ the field for Z has sup norm O(h)
and its velocity has L¹ norm O(h) on
the ring. D'Alembert's formula therefore
bounds the free solution by O(h) on the
fixed interval, including both directions
of time. Indeed it averages two translated
initial values and adds half the integral
of velocity between them, on the periodic
lift with a bounded number of laps. The
forced part integrates half the forcing
over the intervening triangle. Bounding
its width by a constant and applying
Gronwall's inequality gives

    ‖U_h−U‖∞ = O(h)                                         (8)

throughout that fixed physical interval.

For bounded scaled coordinates the free
solution for Z is exactly h V plus the
contribution of the additional initial
velocity h V(0,x/h)/4. This extra piece
is O(h²) with first derivatives O(h)
in physical coordinates. The forced part
is O(h³) and its derivatives are O(h²),
by integrating the O(h) forcing over a
triangle of height O(h) or its two sides.
Undo the exponential and use U(t₀,0)=0
and continuity of its derivative to get
(7). These wave formulas with continuous
forcing follow by integration along the
characteristics as in 405.

A zero of the limit in (7) must have
(τ,ξ) parallel to d since L is invertible
and V is parallel to L(d). On ξ=sτ
the full limit is D₀ g(τ). Consequently
the only zeros are (j,sj) for −n≤j≤n.
In the positively oriented basis
d,(0,1) the derivative in direction d
there is D₀ g′(j) and the second column
is iB plus a real multiple of D₀. Thus
the determinant is

    −AB g′(j).                                              (9)

All these zeros persist singly in (7).
For clarity, around each take a small
closed disk where multiplication of
the derivative by the inverse derivative
at its center changes it to within 1/4
of the identity. The same bound with
1/2 holds for sufficiently small h.
Subtracting the scaled field multiplied
by that fixed inverse from the identity
gives a contraction mapping the disk into
itself, since the displacement at the
center tends to zero. This gives exactly
one transverse zero in each disk, tending
to the center, with the sign of (9).

### Count every zero over the full time interval

For any fixed S>0 consider U_h starting
at time −S. At time 20 the positive
margin for the limiting energy and
winding persists by convergence. No
later zeros can occur by 405's barrier.
On [−S,20] the only possible zeros for
small h are near (t₀,0) by compactness
and convergence of the fields. In that
neighborhood

    |U(t,x)| ≥ c₁ max(|t−t₀|,|x|)

for some c₁>0 by the invertible derivative
there. Thus (8) forces every zero to a
fixed bounded set in the scaled coordinates,
for the chosen S,n,η. Enlarge this set
to a closed square containing all the
disks above. Off their interiors the
limit has a positive minimum length on
that square, so (7) excludes extra zeros.

The true times and positions are therefore

    t=t₀+h(j+o(1)),       x=h(sj+o(1))                     (10)

as h→0 at fixed S,n,η. When r=0, s=0
and the pulses have equal weight. The
added field at t₀ then vanishes and the
velocity perturbation is real and even.
Reflection with conjugation preserves
U_h, so each such crossing occurs exactly
at x=0 by uniqueness near its limiting
root. The disks can be chosen symmetric
about that axis.

In chronological order the determinant
signs start negative and alternate. Each
is the change in winding across that
event. Indeed take a small time strip
containing just that crossing. Cut the
ring off the crossing, giving a rectangle
in the positively oriented (t,x) chart.
The winding on its boundary equals the
later count minus the earlier one since
the cut edges cancel. Shrink the boundary
to a small loop enclosing the zero, with
no other zero in between. Its winding is
the determinant sign by comparison with
the invertible linear derivative on a
small enough circle. Since the starting
winding is +2 by convergence, the counts
alternate as claimed.

## Move the observation to the launch

Now choose S→∞ and use U_h(−S) and its
velocity as launch data. For each S fix
a desired n (possibly depending on S)
and take η tending to zero. Choose h
only after these parameters are fixed.

First require the H¹×L² distance between
U_h and U throughout [−S,20] to be
below exp(−2ΛS) and the sup field error
there smaller than any prescribed positive
tolerance for this S. Also enforce the
exact count and make the two scaled errors
in (10) less than 1/S for every j. We
can take h(n+1)<1/S. Each condition
holds for all sufficiently small h for
the fixed parameters by the arguments
above. No uniform rate in n,η or S is
assumed.

By (1) of 405 and the continuous linear
projections of 392 these launches have

    b=−exp(−ΛS)/16 + O(exp(−2ΛS)),
    c=O(exp(−2ΛS)),       T=S+O(exp(−ΛS)).

The state change from Q is O(exp(−ΛS)),
so (2) of 405 holds. The physical clock
has launch at zero and all events occur
at S+t₀+h(j+o(1)). Replacing S by T in
this expression incurs o(1), which need
not be small compared with h.

### Compute the peaks at the original time

For e=U_h−U, at t=t₀ we have exactly

    e_t±e_x = 2D₀ ω_±/(1±s) F′(±x/(h(1±s))).

The terms e/4 added to these are uniformly
o(1). By (5)–(6) the sup norms in the
display are exp(−t₀/4) a_±(1+η).
The support radii are at most
2h(3n+3), tending to zero. This also
covers a missing pulse when one weight
is zero.

Transport these two errors backwards to
−S. Multiply the result by exp(−T/4).
The respective initial peaks there now
come from copies centered at ±(S+t₀),
multiplied by exp((S+t₀−T)/4), up to
uniform o(1). Indeed the integrated
forcing contribution after scaling is
bounded by a constant times

    exp((S−T)/4) ∫_{−S}^{t₀} exp(t/4) ‖e(t)‖∞ dt=o(1),

using the chosen uniform state error
and uniform bounds on U. The limiting
field and its derivatives at −S are
bounded by 402. Their contribution to
each scaled peak tends to zero. Thus each
v±w after scaling is just its designated
pulse plus a uniform o(1) error. This
calculation is separate for the two signs,
even when their centers coincide.

Because |T−S|→0 the windows in (1)
eventually contain the full supports.
Hence p_±→a_±, proving boundary
attainability. This holds also for the
two axis endpoints in (2), when just
one incoming pulse is used.

For the sharp whole-ring examples take
a₊=a₋=C and

    S=(8m+4)π−t₀,         m→∞ through integers.

Now the two pulse centers are 8π apart
on the 16π ring. On their disjoint
supports each of v,w comes from half
the corresponding pulse up to the same
vanishing normalized errors. Their
individual scaled maxima tend to C/2
each. Since either whole-ring measure
is at least the largest peak in (1)
and bounded above by the sum of the
two separate scaled maxima, both tend
to C. This proves the two sharpness
claims using the separated centers.

### What a measurement can miss

For any finite list of winding readings
at times fixed for a chosen S before
choosing h, take the equal pulses above.
We can squeeze all extra events between
readings on either side of S+t₀. Even a
reading exactly at S+t₀ gives the same
undefined winding as for U, since the
fields agree there. Every other reading
gives the same winding on the two waves.
Yet one wave has one crossing and the
other has 2n+1, with adjacent crossings
separated by h(1+o(1)). Likewise knowing
the field with any prescribed positive
absolute error throughout the observation
from launch to S+20 can be consistent
with both waves by the choice of h.
These claims allow the observer to know
the location of the loss to o(1).
They concern the counts and field alone.
The peak measurements in (1) use the
initial velocity and spatial derivative.

## Finite challenges before scoring

Use standard Python, exact integers and
rational arithmetic. Keep all misses and
treat equality as a miss on strict tests.
Compare every field, header, row count
and ordering independently. A failed
check, missing prerequisite or disagreement
leaves the affected conclusions open.
The general proof, including the limiting
and observation statements, requires
independent review.

### Read the crossing data

Use [405's errors.csv](../405-slip/errors.csv)
as the only input table, at its original
path or beside the program. Require its
SHA-256 to equal

    55c1fa3cd064f49ec5b78780a59db5aff359dba724e73efe53fe721f23d6e467.

The earlier cut and crossing results are
known. There have been no new pilots.
Check the header, 160 steps in order and
the single positive intersection at step
19. Use [399's definitions](../399-singlezero/PLAN.md#tables-and-numerical-predictions)
with G=2⁹⁶, S=5G, T₁=2¹³ and
F₁=8S(2T₁)¹⁸. Put

    h₁=(stop−start)/(16 T₁),   y=y96/G,    k=k96/G.

Since the exact crossing is at x=0 within
that time interval, use the midpoint
derivatives dt,dx stored in units of 1/F₁.
The error bounds for A and B at the crossing
require no spatial allowance. Use intervals

    A ∈ −dt/F₁ ± (64 h₁ d/S + k + y/4),
    B ∈  dx/F₁ ± (h₁ c/S + k).

Here d and c are the two coefficient sums
with those headers in the table. Require
0<A<B on the full intervals. Use

    t₀ ∈ [lo48/2⁴⁸ − 10⁻¹⁰, hi48/2⁴⁸ + 10⁻¹⁰]

from the first row since 405 verifies
the expanded bracket width below 10⁻¹⁰.
Require this wider bracket still lies
inside the step 19 intersection.

### What margins can be read numerically?

Take r=i/4 with i=−4,…,4 in order.
Bound the average of the two launch
budgets in (5),

    M(r)=exp(t₀/4) A B/√(B²+r²A²).

This increases in A and is nondecreasing
in B. Use the lower endpoints for A,B,t₀
together for the lower bound and the upper
endpoints together for the upper bound.
Use opposite ends of positive divisions
for s=r(A/B)² and account for the sign
of r. Use a_±=(1±r) M(r).

In `threshold.csv` give nine rows. Give
i, then lower and upper endpoints in
order for A,B,s,M(r),a₊,a₋, each rounded
outwards in units of 10⁻⁹. Apply the
final rounding to each quantity on its
own. Before this rounding, bound exp(t₀/4)
at each rational endpoint as follows.
For x=t₀/4>0 take the sum through j=20
of x^j/j! as the lower endpoint. Add

    x²¹/21! /(1−x/22)

for the upper endpoint by the successive
term ratios, checking x<22. Use the
appropriate endpoint of this exponential
estimate when bounding M(r). Retain the
square root exactly until final rounding.
Use exact zeros for vanishing endpoints.

The driver uses integer square roots
after clearing denominators. The checker
uses rational tests against adjacent grid
points after squaring nonnegative quantities
and computes the exponential sum by nested
evaluation. Verify sign reversal and exchange
of the two budgets under i↦−i.

Predict the following on the stored bounds.

* .09<A<.11 and .65<B<.75.
* .16<M(r)<.19, with interval widths
  below 10⁻⁴. As |i| increases, consecutive
  M intervals are strictly separated in
  decreasing order.
* |s|<.03, and at i=4 the single nonzero
  budget lies strictly between .33 and .38.

### Check the pulses

For n=1,2,4,8,16,32,64,128 in order and
η=2⁻ᵏ at k=0,3,6,9,12 in order, verify
the entire piecewise profile in (6).
Use exact rationals to check each join,
the final value and derivative, all roots,
the intervening signs, extrema of F′ and
the orientation at each root. Check for
each r above the direction and weight
identities (5) after squaring positive
lengths. Use the exact rational midpoint
values −dt/F₁ and dx/F₁ as the two slopes
for these identities, with the common
exponential factor canceled. Include
directions with a zero weight. Check
ω₊+ω₋=1 and the peak ratio of both
transported components using (6).

In `profiles.csv` save 40 rows giving
n,k, positive support endpoint 3n+3,
number of roots, number of negative then
positive crossing orientations, then
the reduced fractions H, maximum |F′|,
and ∫_ℝ |F′|². Give each fraction as two
integers, numerator then positive denominator.
The last integral times h would be the
squared L² norm of F′(x/h) on the line.
It measures why shrinking the support
can preserve a high peak at little cost
in energy. Predict for every row

    2n < ∫_ℝ |F′|² < 6n.

The driver constructs g and g′ piece by
piece on the positive half, uses odd
reflection, and integrates each squared
linear derivative by expanding it. The
checker walks through all knots using
derivative values, integrating trapezoids
to recover g. For an interval of length
l with endpoint values u,v of F′, use
l(u²+uv+v²)/3 for the integral there.
Check root signs from the reconstructed
quadratics. Verify the linear map taking
d to D₀ and the determinant factors of
(9) in the two coordinate directions.
These test the limiting pulses only.
They give no finite h or finite launch
time. Expect seconds on one CPU.
