# 424 · The speed limit for a single light

At speed error one, [421](../421-power/)
removed the separate frequency channels
by one extra convolution of the filtered
wave with itself. Can more such steps
match the tolerance of the earlier
[bank of channels](../411-filter/)?
How many are necessary near the limit?

We predict the **same exact supremum**
for the sampled instruments. It lies
within the bracket left by
411 for its bank. At the supremum the
bank can still work with exact settings.
No finite number of the extra steps
with the power tests below will work
at that endpoint.

With a fixed error allowance on reading
the power and a fixed bound on signal
size, we predict one extra step per
halving of the distance to the limit
up to a bounded total discrepancy.
We also predict increasing precision
costs earlier in the instrument.

## The task

Use integers M≥4, N=M², J=4N as in
[421](../421-power/PLAN.md). The input
at the J sites x=j/J, 0≤j<J, is

    u(x)=e(nx+φ+f(x)),        e(t)=exp(2πit).

Here n is the unknown integer count
between one and N. The initial angle
φ is unknown and f is a real C¹ periodic
function of period one. The speed n+f′
must be strictly positive and

    |f′|≤d

everywhere. We need the correct prime
label on every such wave, counting one
as nonprime. For a fixed speed allowance
d the distortions may differ from one
count to another.

Use normalized circular convolution,
the mean for power, the root mean
square norm ‖·‖ and the Fourier
coefficients ŷ_k on k=0,…,J−1 of
[421](../421-power/PLAN.md#what-we-keep-from-the-old-filter).
In particular convolution multiplies
coefficients and ‖y‖²=Σ|ŷ_k|².

Keep either filter of [418](../418-polynomial/).
Use its output v, with

    v̂_k=p_k û_k,         |p_k|≤1 for every k,
    p_k=1 for primes in range,
    |p_k|≤1/2 for nonprimes in range,        p₄>2/5.           (1)

These are properties of the fixed
filter, with no explicit selection
of frequencies by the instrument.

### Which tests are allowed?

Start at v with a fixed scalar gain
and form successive self-convolutions.
Allow a fixed scalar gain at each step.
Compare the mean power with a threshold
at the start and after each step, using
any preassigned real thresholds.
Stop and report prime if any reading
strictly exceeds its threshold. If none
does by step s, report nonprime. One
can omit tests. The gains and thresholds
may depend on the design and d.
The only feedback is stopping.

Each step beyond the filter needs
one convolution of a classical wave
with itself. No frequency coefficients
are read by this instrument. At step i
an exact reading equals

    L_i Σ_k |v̂_k|^p,         p=2^(i+1)                       (2)

for a nonnegative constant L_i that
accounts for all gains through step i.
Indeed each convolution squares every
coefficient. This form is used only
for proof and checking.

We also give a precision budget. For
the lower bound on s with errors,
require only that

* the power reading can have arbitrary
  additive error up to one in magnitude
  each time, and
* the norm of each wave presented for
  a test is at most 11, including when
  earlier readings had errors.

Our construction will allow further
errors as well. These particular scales
are fixed in the study. We make no
lower bound claim for other decision
rules on several readings, for other
filters, or for unbounded amplification.

## The predicted crossing

Take 1≤d≤6/5. Smaller budgets follow
from d=1 and larger ones include
the obstructions here. Put

    W(d)=sin(πd/2)/(πd/2),       D(d)=d/(1+d),
    x=πd/J,    h=(1+d)/J,       q=⌊1/h⌋+1,
    C(d)=W(d) x cot x,
    B(d)=1−[q+sin(πqh)/sin(πh)]/J.

We will show

    |û_n| > C(d),         |û_k| ≤ B(d) at every k≠n,         (3)

with both bounds sharp in the limit.
The first is approached at seven
turns and the second at four turns
in channel five. In particular the
positive speed requirement poses
no obstacle to sharpness.

Write d_* for the crossing W=D in
411 and d_J for the crossing C=B.
We predict 1.13<d_J<1.165 and

    d_*−d_J = K/J² + O(1/J³),
    K = π² d_*² W(d_*)/[3(D′(d_*)−W′(d_*))].              (4)

The bank of 411 will work through d_J
with exact readings. For the power
tests in (2) the exact criterion with
some finite s is d<d_J. With the two
extra requirements above the minimum
number of extra convolutions is

    s_min = log₂(1/(d_J−d)) + O(1)                         (5)

uniformly in J as d approaches d_J
from below. This counts the extra
stages in the worst case.

## Exactly how small can the center get?

Put H=d/J, m=J/2 and l equal to the
range length of f on the grid.
Interpolate the sampled f by straight
lines. Each step has absolute change
at most H, and each arc between the
two extremes spans at least l in
total variation. Hence l≤mH=d/2.
Subtract the midpoint of the range,
absorbing it into φ. To bound |û_n|
from below we can now take the mean
of cos(2πf) on the grid.

For the interpolated function the
integral of this cosine is at least

    A(l) = 2 sin(πl)/(πd) + (1−2l/d) cos(πl)

by [411, (3)](../411-filter/PLAN.md#how-much-remains-in-the-original-frequency).
In brief, subtract the minimum cos(πl).
Multiply this nonnegative integrand
by |f′|/d≤1 and use both traversals
of the range. The derivative A′(l)
equals −π(1−2l/d) sin(πl), and
A(mH)=W(d).

### If the sampled range falls short

Put t=mH−l. On each sampling interval
with absolute phase increment a the
mean of the two endpoint cosines is
exactly the interval average multiplied
by

    r(a)=πa cot(πa),         r(0)=1.

Indeed the two averages equal the
cosine at the midpoint times cos(πa)
and sin(πa)/(πa), respectively.
On 0≤a≤H we have

    r(a)≥.99,        0≤−r′(a)≤7a.

For example with u=πa<.06 use
cos u≥1−u²/2, sin u≤u and

    −r′(a) = π[u−sin(2u)/2]/sin²u.

The numerator in brackets lies between
zero and 2u³/3, and sin u≥u−u³/6.

If l≤1/2 all cosine values are
nonnegative so the sampled mean is
at least r(H) A(l), strictly above
C(d) for t>0. For l>1/2 even the
most negative value is above −.31,
since l≤.6. Also Σ(H−a)≤2t by the
two traversals. Thus the mean is at
least

    r(H) A(l) − .31·7H·2t/J.

On [1/2,.6] the sine sin(πl) exceeds
.95. Integrating the derivative gives

    A(l)−W(d) ≥ .95π t²/d.

Consequently for t≥2H/J the sampled
mean is strictly above C(d) again.
Here and below elementary numerical
sine and cosine bounds can use
3.14<π<22/7 and the alternating
Taylor bounds at angles of magnitude
at most one, after symmetry.

### If the range is almost maximal

Now 0≤t<2H/J. Since l>(m−1)H both
arcs must have exactly m steps. Take
either arc in order from the minimum
to the maximum. Its successive signed
increments are H−t_j, 0≤j<m, where
t_j≥0 and Σ t_j=t. The centered
values are

    y_i+z_i,       y_i=(i−m/2)H,
    z_i=t/2−Σ_{j<i} t_j,          0≤i≤m.

Weight the endpoints by 1/2 and all
other points by one, denoting these
weights by w_i. The weighted sum of
sin(2π y_i) vanishes by symmetry.
The linear term of the cosine sum
in the perturbations z_i is therefore

    2π Σ_j t_j Σ_{i>j} w_i sin(2π y_i).

Every inner sum is at least
sin(πd/2)/2. Indeed its smallest
value occurs at one of the ends
since the terms change from negative
to positive. The absolute Taylor
remainder is at most

    2π² Σ_i w_i z_i² ≤ π² m t²/2.

Since mt<H<.019 the linear term
dominates strictly for positive t.
Adding both arcs and dividing by J
gives at least the triangular mean
C(d), using r(H) and the exact integral
W(d) at t=0. Equality needs t=0.
Then every interval attains the full
slope in one direction, incompatible
with C¹ at the corners. This proves
the strict lower bound in (3).

As in 411 the limit is approached with

    f(x)=d [dist(x,ℤ)−1/4],

smoothed by averaging tiny translations
with smooth nonnegative weights.
This preserves the slope bound,
gives uniform approximation and keeps
positive speed at n=7.

## Exactly how large can a neighbor get?

At a frequency with shortest distance
l≥2 modulo J from n, [411, (5)](../411-filter/PLAN.md#what-changes-on-a-sampled-ring)
gives magnitude below .38. As in
[421](../421-power/PLAN.md#a-uniform-margin-at-q)
use the sign of the shorter direction.
The bound holds through l=J/2 since
l+d lies between 2+d and J−(2+d),
so the denominator sine is at least
its value at 2+d.

For distance one take g(x)=x±f(x)
plus a constant, using conjugation
if needed. Choose the constant to
put the average along the nonnegative
real axis. The sampled g_i=g(i/J)
satisfies g_{i+J}=g_i+1 and steps
of absolute value at most h. We
seek a lower bound on the loss

    Σ_i [1−cos(2πg_i)]

over one period. The term at distance
u from the half turn is 1+cos(2πu)
for 0≤u≤1/2, decreasing in u.

### One required crossing

On the lifted line take an upward
crossing g_j≤1/2≤g_{j+1}. One exists
by the period relation. Set a=1/2−g_j,
so 0≤a≤h. For indices j−k and j+1+k
with k≥0 the distances to 1/2 are
bounded above by

    a+kh,           h−a+kh,

respectively. These bounds use only
the step limit. They allow backward
motion between samples. Charge the
corresponding losses for the points
of the lattice

    −a+hℤ  in  [−1/2,1/2).

They use distinct indices modulo J
since they form a consecutive string
of at most q<J indices. Dropping all
other nonnegative terms gives a lower
bound on the total loss.

For a string of b points with midpoint
c, a geometric sum gives the bound

    b + [sin(πbh)/sin(πh)] cos(2πc).

There are q−1 or q points and |c|≤h/2.
With q points the coefficient of the
cosine is negative, so the smallest
bound occurs at c=0. With q−1 points
it is nonnegative. If positive, sliding
this lattice away from c=0 can only
decrease the expression up to where
another point joins at an endpoint.
Indeed the spacing leaves less than a
full step of slack on either side and
a new point joins before an old one
leaves when (q−1)h<1. Its cost at
the endpoint is zero, so the bound
extends continuously and the minimum
with q points suffices. If (q−1)h=1
the sum is q−1, also the displayed
value at b=q and c=0. Thus we obtain
the upper bound B(d) in (3).

### A centered ramp

Use a piecewise linear g, constant
at zero, then rising from zero to one
at slope 1+d, then constant at one.
Extend over successive laps by adding
one per lap. Center the ramp at
(q−1)/(2J) modulo one. Its sampled
values through the ramp, allowing the
start of the ramp just before site zero,
are

    1/2 + (j−(q−1)/2)h,      0≤j<q.

All other samples are integers. The
mean of e(g) is real by symmetry and
equals B(d). This choice corresponds
to f(x)=x−g(x) at count four, channel
five. Its slopes are 1 and −d.
Smooth f as for the triangle. The
full speed remains positive, showing
sharpness in the limit.

To see that B is positive and compare
to continuous scanning put u=q−1/h
so 0<u≤1. Then

    B(d)−D(d) = [sin(πuh)/sin(πh)−u]/J.

This is nonnegative by concavity, and
O(J⁻³) uniformly by Taylor's formula.
In particular B≥1/2.

## Where the two amplitudes meet

Both bounds in (3) are continuous.
In B the expressions match when
1/h is integral by the last identity.
On each piece B strictly increases
with d. Indeed the derivative of
sin(πqh)/sin(πh) in h has numerator

    π[q cos(πqh) sin(πh)−cos(πh) sin(πqh)].

Here cos(πqh)≤−cos(πh) and
|sin(πqh)|≤sin(πh). The numerator
is strictly negative. In contrast
C strictly decreases since W and r
do. At d=1.13 we have C>.55 and
B<.54 using the bounds of 411.
At 1.165 already W<.53 and D>.535.
Hence d_J exists uniquely in the
stated interval.

As J grows,

    B(d)−C(d) = D(d)−W(d)
               + W(d)π²d²/(3J²) + O(J⁻³)

uniformly on this interval by expanding
x cot x. Since D′−W′ is positive and
bounded away from zero, the displacement
is O(J⁻²). Substitute d_J into the
expansion and Taylor expand at d_* to
get (4). Also uniformly on this interval

    Δ = C(d)−B(d) ≍ d_J−d        for d<d_J.                   (6)

Indeed the decrease in C alone has
derivative bounded away from zero.
The one-sided derivatives of B are
bounded since q=O(J), sin(πh) is
of order 1/J, and dh/dd=1/J.

### The exact endpoint for 411

The [channel tests of 411](../411-filter/PLAN.md#the-two-instruments)
can use threshold B(d_J). At a prime
the center clears the threshold by
strictness in (3). At a nonprime the
center is suppressed by at least a
factor two in amplitude, using enough
repetitions if necessary. The remaining
channels are bounded by B(d_J).
This covers every smaller d too.

For d>d_J close to it, count four
requires a threshold at least B(d)
in both designs since five passes
unchanged. In the repeated design
the steady count one requires the
threshold to be at least the largest
nonprime gain, attained at one by 411.
In the explicit design those gains
are zero. At seven, use the triangular
limit. Other primes are at least two
away and the central amplitude can
be brought below B(d). This prevents
certainty. At equality the same limits
rule out positive margin.

Thus the supremum of 411 is attained.
It lies between [the roots a_J,b_J
of 411](../411-filter/PLAN.md#a-finite-bracket).
In fact C is strictly above the old
lower bound W−x²/3 since
W(1−x cot x)<x²/3 for x=πd/J here.
Use sin x−x cos x≤x³/3 by integration,
sin x≥x−x³/6 and W≤2/π.
Consequently d_J>a_J. We use d_J≤b_J
at the other end.

## A finite number of extra steps at each positive gap

Take 1≤d<d_J, Δ=C−B>0, T=(C+B)/2.
Use the output v with an allowed
additive error at most Δ/8 in norm.
Divide by T exactly to produce b₀.
At each step i starting at zero
measure the mean power of b_i, with
absolute error at most one. If it
exceeds nine, report prime. If still
undecided and i<s, use

    b_{i+1} = b_i * b_i + e_i,        ‖e_i‖≤Δ/8,

where * denotes normalized convolution.
Stop after the test at

    s=⌈log₂(24/Δ)⌉.                                         (7)

If the threshold never fired, report
nonprime.

For analysis put m_i=max_k |b̂_{i,k}|.
Every coefficient of the error is
bounded by its norm. Therefore

    m_i²−Δ/8 ≤ m_{i+1} ≤ m_i²+Δ/8,
    ‖b_{i+1}‖ ≤ m_i ‖b_i‖ + Δ/8.

As T≥1/2 and Δ<1, the initial norm
is at most 9/4. If the instrument
continues, the current power is at
most ten even allowing for the error.
The next norm is at most 10+Δ/8<11.

At any nonprime, (1) and (3) bound
every filtered amplitude by B, since
B≥1/2. Thus m₀≤1−Δ/4 even with the
initial error and scaling. This upper
bound persists by the first inequality
since (1−Δ/4)²+Δ/8≤1−Δ/4. The norm
stays at most 9/4 by the second.
The lamp cannot fire.

At a prime m₀≥1+Δ/4. Then

    m_{i+1}−1 ≥ 2(m_i−1)−Δ/8,
    m_i−1 ≥ (2^i+1)Δ/8.

At step s the norm is at least four
if the lamp has not already fired,
so even the lowest allowed reading
passes the threshold.

## Why even many power readings have a limit

Take d between 1.13 and 1.165 inclusive.
Compare the centered ramp at four turns
with the triangle at seven, before
smoothing. Their filtered amplitudes
at frequencies five and seven are
respectively B and C by (1). In each
wave call all the other frequencies
its side terms.

We claim strict dominance in the same
direction at every exponent p in (2),

    Σ_sides |v̂_k(4)|^p > Σ_sides |v̂_k(7)|^p.                 (8)

This includes ordinary power p=2.
We need bounds on only a few individual
coefficients. All triangle corners are
at sample sites. The ramp corners need
not be at sample sites.

### The sides at seven

The center C exceeds .526. Both raw
neighbors at distance one exceed .520,
and the one at nine exceeds .246.
Here are details. Integrating over
the two halves of the triangle gives
continuous magnitudes at offsets ±1
and 2 respectively

    d/(1+d) · sin y/y,         y=π(d−1)/2,
    2d cos y/[π(4−d²)].

Indeed the two exponential integrals
at offset l combine with denominators
d−l and d+l and numerator proportional
to (−1)^l e(d/2)−1. For the center
use W=2 cos y/(πd). The error in each
magnitude on sampling is at most

    π²(d+|l|)²/(3J²)

by the interval trapezoid estimate
in 411. With y<.26 use cos y≥1−y²/2,
sin y/y≥1−y²/6 and J≥64 to get the
stated lower bounds.

The three channels 6,8,9 have
absolute gain at most 1/2. Thus
the sum of the filtered side powers
is at most

    1−.526²−(3/4)(2·.520²+.246²) < .273.

Every filtered side amplitude is at
most .38. The two nearest frequencies
have the extra suppression by half
applied to the nearest-neighbor bound
of (3), with B<.55 in this interval
by 411. All others have raw bound
.38 by the [wrapped distance argument](#exactly-how-large-can-a-neighbor-get)
above for the full range 1≤d≤6/5.

### The sides at four

Use the ramp with f=x−g. At offset
−1 and zero respectively the continuous
magnitudes are

    sin(πz)/(2πz),       z=(d−1)/(d+1),
    sin(πD)/(πD),        D=d/(1+d).

Indeed on a lap beginning with the
plateau of g, the phase f+x has slopes
2 and 1−d over durations D and 1−D.
It changes by 1+z and −z respectively.
The phase f has slopes 1 and −d, with
changes D and −D.

For either offset l the error on
sampling is bounded by

    [4π²(d+|l|)²+4π(1+d)]/(8J²).

On a sampling interval the trapezoid
error is an integral of the second
derivative times half the product of
distances to the endpoints. With a
corner add the jump of the derivative
times the same weight there, by
integrating by parts on each piece.
The weight is at most 1/(8J²).
Use the two slope jumps of magnitude
1+d to obtain the displayed bound.

Since z<.077 and 1/2<D<.54, we get
sampled amplitudes above .488 at
three and .58 at four by the same
sine and cosine inequalities.
Using (1) their combined filtered
power is above .488²+(.4·.58)²>.291.
This proves (8) for p=2. For p≥4
already

    .488^p > .273 · .38^(p−2),

which proves the remaining cases.

### Exact failure at and above the endpoint

When d=d_J, B=C. By (8) the nonprime
reading strictly beats the prime
reading for every finite p in (2)
with positive L_i. For any fixed finite
schedule, smooth the two shapes enough
to keep all these strict inequalities.
At zero gains the readings are identical.
A correct decision at four requires
never crossing a threshold. Thus seven
cannot cross one either. This rules out
every d≥d_J, including with perfect
precision, under the rule (2).

### The cost of a fixed readout tolerance

Now take 1.13≤d<d_J. Consider any
schedule meeting the two additional
requirements. Use the exact operations
and the permitted reading errors.
At four every tested mean power plus
one must be at most its threshold,
even in the ramp limit. At seven
some mean power minus one must clear
the corresponding threshold. Passing
to the triangular limit gives at least
a weak inequality for some i, since
the schedule is finite. The exact
all-steps sequence at seven is
understood here by continuing the
recurrence on paper.

Using (8), that test has positive L_i
and must obey

    2 < L_i(C^p−B^p) ≤ 121[(C/B)^p−1].

Indeed four reaches all the tests
and its exact power is capped by
121 even in the limit. Since
log(C/B)≤2Δ and log(123/121)≥2/123,

    2^(s+1) ≥ p > 1/(123Δ).                                  (9)

Equations (6), (7) and (9) give (5).

Even with perfect later steps the
initial filtered wave must be accurate
on this scale if its error is arbitrary.
With an allowed norm error Δ/2, decrease
the center amplitude at seven by Δ/2
and increase the amplitude at five
from the four-turn ramp by Δ/2.
Each change can use just one Fourier
mode in phase or opposite to that
coefficient. In the limit both
amplitudes equal T and (8) persists.
Once again smoothing sufficiently
little defeats any finite schedule.
This concerns an adversarial error
on the whole filtered wave. It does
not impose the same necessary accuracy
on any particular preparation method.

## Precision and cost for (7)

As in [421](../421-power/PLAN.md#precision-at-each-stage),
split the initial allowance Δ/8.

* Position errors up to Δ/[128(N+2)]
  laps change the input by at most
  Δ/16 in norm using 2π<8 and speed
  at most N+2. The filter is a
  contraction on all J indices.
* On the perturbed input allow uniform
  error γ in the normalized reference,
  and additive norm error γ on every
  unscaled filter update. Use the
  [sharp joint error E of 418](../418-polynomial/PLAN.md#errors-in-the-stored-reference-as-well)
  with E(γ)≤Δ/16. With m the filter
  degree, the least bit count b≥0
  giving this at γ=2⁻ᵇ is
  2 log₂ m+log₂(1/Δ)+O(1).
  Indeed E(γ)≥2D₀γ/5 and
  E(γ)≤19D₀γ at γ≤1/(4096D₀),
  D₀=m(m+1)/2. For example
  γ≤Δ/(4096D₀) suffices.

Use exact scalar factors including
the normalization and T. The update
and measurement budgets above are
aggregate allowances. A per-product
precision or cost of synthesizing a
real gain is outside this model.

Reuse the J input sites, reference,
unit phase table and three J-entry
work arrays of [421](../421-power/PLAN.md#how-much-work).
Use its same preparation and filtering
charges. Add J real scalings for 1/T.
For each extra convolution use J²
complex products, J(J−1) additions
and J scalings. For each of the s+1
power checks in the longest path
use J squared magnitudes, J−1 real
additions, one scaling and one
threshold comparison. The worst
complex product count is

    2J+(m+s)J².

An exact bank on the raw wave already
gives n through the same endpoint by
(3) using threshold B(d_J).
Below it use threshold T to tolerate
per-channel amplitude error strictly
below Δ/2. This costs just JN complex
products, plus N(J−1) additions, N
scalings and N channel comparisons.
It allows ordinary arithmetic on the
count. Our new tests give a label
without reading separate channels.

## Finite controls before scoring

Use standard Python with integers and
exact rational bounds. No new pilots,
input files or random choices. Use
M=4,7,8,10 in order with the following
known [root controls of 411](../411-filter/limits.csv)
and [higher-peak degrees of 418](../418-polynomial/passes.csv).
The first two entries after M are
floors in units of 10⁻¹¹. Use the same
unit for the old floor 115383530217
at d_*.

| M | a_J | b_J | m with H=G of 418 |
| ---: | ---: | ---: | ---: |
| 4 | 115183302651 | 115318972998 | 7 |
| 7 | 115362134120 | 115376646292 | 14 |
| 8 | 115370986841 | 115379494967 | 15 |
| 10 | 115378391979 | 115381877372 | 21 |

### Speed levels

Give four rows in `levels.csv`. Save
M,J, the floors of d_* and d_J in units
of 10⁻¹⁵, q at d_J and the floors of
K and J²(d_*−d_J) in billionths.
For the latter floor refine both
root brackets internally to spacing
10⁻²¹ by bisection. In the checker
use the corresponding sampled sums
for that refinement as well.
Finally record lower and upper bounds
in billionths on

    J³(d_*−d_J−K/J²).

For these last two columns use the
stored floors and next integers for
both roots and K, allowing them to
vary independently. Round outward,
leaving exact integers unchanged.

Check opposite strict signs at the
stored root endpoints, the earlier
d_* floor, the full new root bracket
inside [1.13,1.165], and the same q
on that whole bracket. For K in (4)
use D′=1/(1+d)², W′=[cos(πd/2)−W]/d,
using the stored d_* interval.
Predict in every row

* d_J falls strictly between the
  saved upper endpoint for a_J
  and lower endpoint for b_J,
* K and J²(d_*−d_J) both lie strictly
  between 2.5 and 2.8,
* the last two bounds lie strictly
  between −5 and 5.

### The extra steps

Give sixteen rows in `turns.csv`. At
each size, in order, use these four
exact choices of d, where f is d_J
rounded down as stored in the first
table,

    1.13,   1.15,   f−1/J²,   f−1/J⁴.

Use T and the steps of (7). Give M,
case number 0,…,3, d as a reduced
fraction, the floors of C,B,Δ in
units of 10⁻¹⁵ and then

* the least nonnegative i passing
  2^(i+1)>1/(123Δ), a lower bound
  for every robust design above,
* the sufficient number s in (7),
* the first test index at the triangular
  seven-turn limit giving power above
  nine without errors,
* three precision costs, the least
  nonnegative bits for position,
  joint filter errors and extra
  convolutions respectively,
* degree m in 418 at the higher peak,
  m+s and the worst direct product
  cost 2J+(m+s)J².

Bits b mean an allowance of 2⁻ᵇ using
the corresponding inequalities above.
For the joint filter cost use E and
for the extra steps use Δ/8. Test both
sides at adjacent integers for every
depth or precision cutoff. Require
Δ>0, m as in 418 and the stated
operations. Costs are for exact T
and the budgets for the other errors.

Check the sampled amplitude bounds
for offsets 0,1,−1,2 at seven and
−1,0,1 at four, and the side power
bounds giving (8), including the
comparison at p=4. Certify the first
stop at seven by requiring every
earlier upper bound below nine and
the stated lower bound above nine.
Use the following enclosures before
any stopping, with p=2^(i+1),

    (C/T)^p ≤ power ≤ (C/T)^p + (.273/T²)(.38/T)^(p−2).

Use (1), (3) and the norm bound to
check that four stays below threshold
for the entire schedule. For example
in the exact calculation B/T<1 and
the initial norm is at most 1/T.

Predict

* In every row the two bounds on
  depth differ by at most 13 and the
  seven-turn stop is between three
  and five steps earlier than s,
  inclusive.
* The three bit costs, compared
  separately, rise strictly with
  case number for each M. In case 3
  even the extra steps need above
  25 bits at every size.
* Through 100 at d=1.15, s≤15 and
  the direct cost is below six million
  complex products. At M=10 in
  case 3, s>35
  and the direct cost exceeds nine
  million products.

### Independent routes

Compare all fields, headers, ordering
and tests in both programs. Use the
two methods for trigonometry in
[421](../421-power/PLAN.md#independent-replay),
including the π bounds at 128 terms.
Use first-quadrant symmetry, exact axes
and directed endpoints throughout.
Allow outward rounding to spacing
2⁻¹⁵⁰ in the driver and 10⁻³⁶ in
the checker for π, arguments and
trigonometric values. In the checker
use the first 24 and 25 terms for
sine at the endpoints. Verify the
argument bounds lie inside [0,π/2]
before applying monotonicity.
The driver uses Taylor
through degree 48 at interval midpoints,
with error at most |x|⁴⁹/49! at the
midpoint x plus the half-width of
the argument interval.

* The driver locates the two roots by
  bisection on the stated grid with
  C,B in closed form. For the sampled
  side estimates use the continuous
  lower bounds minus their respective
  trapezoid costs above. Use the
  scalar T and U recurrences of 418
  for degree and precision. Enclose
  successive powers by squaring from
  the ratio C/T and a geometric bound
  for the side term.
* The checker tests both signs at
  each new root bracket. For C,B
  use the actual grid, summing cosines
  at the triangle and centered ramp.
  Use these same computations in
  the second table. At each indicated
  side offset sum the sampled complex
  phases directly before bounding
  magnitudes. Index by sample j.
  At seven use the phase
  d [min(j,J−j)/J−1/4]−lj/J.
  At four use (1−l)j/J−g(j/J).
  Compare squared magnitudes when
  convenient. Test the degree and E
  by the binary matrix powers, trace
  and column sum identity of 418.
  For the seven-turn check verify
  the inequalities after multiplying
  by T^p or use normalized powers
  with binary exponentiation at each
  required p.

Both routes can round outward on the
same respective grids as above between
successive powers. Test all thresholds,
floors and predicted inequalities on
full enclosures. Retain misses, including
equality on a strict test. Keep any
undecided sign or rounding, failed
control or disagreement unresolved
for all affected results. The checker
runs all tests by default with extra
reporting on `--details`.

This predicts the inequalities on
the signals. It does not carry out
the costly physical sweeps. Aim for
seconds to a minute per program on
one CPU.
