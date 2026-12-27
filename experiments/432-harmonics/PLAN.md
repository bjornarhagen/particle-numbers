# 432 · What does a second average buy?

With 400 sites [428](../428-neighbors/)
lost the distinction between 97 and
98 when the speed could change by
about 35.75 turns per lap. Can the
same sites handle a wider range?

Keep the average step. **Also double
each step angle and take a second
average.** We predict a higher speed
limit with a different growth rate.
We give sharp leading constants for
any fixed number of such averages,
including errors on every reading.

## The instrument

Use [428's unit wave](../428-neighbors/PLAN.md#what-is-measured).
Take integer M≥4, N=M², J=4N sites,
unknown n in 1,…,N, unknown start φ
and real C¹ periodic f of period one,

    u_j = exp(2πi(nj/J + φ + f(j/J))),
    |f′|≤δ,      n+f′>0.

Let v_j=conjugate(u_j) u_{j+1}, using
indices modulo J. Use radians for angles.
With a=2π/J these step arrows have
unwrapped angles

    θ_j=an+x_j,       mean x_j=0,       |x_j|≤t=aδ,       θ_j>0.

For positive integer d report the
first d harmonics,

    R_l = mean v_j^l = mean exp(i l θ_j),       l=1,…,d,

each with an arbitrary complex error
of magnitude at most e/J, e≥0. Mean
always averages all J sites equally.
Here v_j^l is an ordinary pointwise
power. Take it **before** averaging.
No other data enter the decoder.
We allow arbitrary processing of
these numbers.

Require certainty on every allowed
wave and every set of errors. As in
428 compare recovering n and just
its prime label, counting one as
a nonprime.

## Prediction with fixed d

Hold d fixed as J grows. Put

    m=2d+1,       H_d=1+1/2+⋯+1/d,
    b_d=1/[m binom(2d,d)],       K_d=b_d/2^(2d).

Use speed budget δ=A J^(1−1/m)
with fixed A>0 and fixed e≥0. We
predict the same boundary for the
two tasks,

    K_d (2πA)^m + H_d e = π.                                   (1)

Strictly below this value we can
recover n for all sufficiently
large J. Strictly above, two adjacent
counts with opposite labels can
give identical reports, also for
all sufficiently large J. The claim
leaves equality open.

For exact readings this gives the
equivalent for the largest speed
budget, understood as a supremum,

    [ (π/K_d)^(1/m) / (2π) ] J^(1−1/m).

Indeed success persists on decreasing
δ and failure persists on increasing
it. For d=1 we get K₁=1/24 and
[428's two-thirds power](../428-neighbors/PLAN.md#why-the-two-thirds-power-appears).
For d=2 we get K₂=1/480 and the
four-fifths power. For both use
exactly the same sites, with twice
the products and two complex readings
for the second design.

An exactly steady input, A=0, is
different. We predict the error
boundary e=dπ there. Even very small
fixed positive A permits much more
variation than a steady input as J
grows. We consider growing numbers
of harmonics separately below.

## Why the second harmonic helps

The mean of the true angles θ_j is
exactly an. Near a known center h
we could recover it by adding h to
the mean of θ_j−h. But we can only
use reported harmonics. After rotating
R_l by −lh, its imaginary part gives
the mean of sin(l(θ_j−h)).

For x near zero,

    sin x = x−x³/6+O(x⁵),
    B₂(x) = (4/3) sin x−(1/6) sin(2x)
          = x−x⁵/30+O(x⁷).

The second average cancels the cubic
error. We can improve the coefficient
by allowing two smaller errors of
opposite signs within the interval.
Replace B₂ by

    B₂ + (t²/24)(2 sin x−sin(2x)) − (t⁴/96) B₂.

For x=ts, |s|≤1, subtracting this
from x leaves

    (t⁵/480)(16s⁵−20s³+5s)+O(t⁷).

At s=cos y the polynomial in parentheses
is cos(5y), bounded between −1 and 1.
The leading worst error of this formula
drops from t⁵/30 to t⁵/480. We still
need to find a good center, and to
show that even nonlinear decoding
cannot improve the leading constant.

## Estimate the mean for any fixed d

First take

    B_d(x) = Σ_{l=1}^d c_l sin(lx),
    c_l = 2(−1)^(l+1) binom(2d,d−l)/[l binom(2d,d)].

The binomial expansion gives

    1−B_d′(x) = (2−2cos x)^d / binom(2d,d),
    x−B_d(x) = b_d x^m + O(x^(m+2)).                          (2)

Indeed expand (1−exp(ix))^d times
its conjugate and integrate.

We have Σ |c_l|=H_d. To see this,
include a zero at l=d in the previous
list for d−1, starting with an empty
list at zero. Its coefficients are
those for d multiplied by 1−l²/d².
The increase in the absolute sum is

    2 Σ_{l=1}^d l binom(2d,d−l) / [d² binom(2d,d)] = 1/d,

using

    l binom(2d,d−l)
      = d[binom(2d−1,d−l)−binom(2d−1,d−l−1)].

For each 0≤r<d form a linear
combination G_r of these d sines
with

    G_r(x) = x^(2r+1)+O(x^m).

Matching odd Taylor coefficients
through x^(m−2) gives an invertible
system. After scaling rows and
columns by nonzero factors it is
the Vandermonde matrix of the distinct
numbers 1²,2²,…,d². In particular
G₀=B_d.

Use the polynomial T_m defined by
T_m(cos y)=cos(my). From the recurrence
in [418](../418-polynomial/PLAN.md#the-best-polynomial)
it is odd with leading coefficient
2^(m−1). Write

    T_m(s) = 2^(2d) s^m + Σ_{r<d} q_r s^(2r+1).

Replace B_d by

    P_t = B_d − K_d Σ_{r<d} q_r t^(m−2r−1) G_r.

Its sine coefficients are c_l+O(t²).
Uniformly on |x|≤2t, as t tends to
zero,

    x−P_t(x) = K_d t^m T_m(x/t) + O(t^(m+2)).                 (3)

Indeed the smallest extra power on
any G_r is two, so all omitted terms
have this error bound.

For h take the principal argument
in (−π,π] of the first noisy report.
Before errors, rotating by −an gives
real part ≥1−t²/2 and imaginary part
of magnitude ≤t³/6 from the zero
mean in the steps. Since 1/J has
order t^m and 0<an≤π/2, there is
no branch ambiguity for large J and

    h−an=O(t³).

Now estimate an by h plus the mean of
P_t(θ_j−h) obtained from the rotated
reports. Here |θ_j−h|≤t+O(t³), so
|T_m((θ_j−h)/t)|≤1+O(t²) by a fixed
derivative bound near [−1,1]. This
estimate holds for every admissible
first error, even though that same
reading supplies h. Rotation preserves
the error disk in each calculation.
Thus the total angle error is at most

    K_d t^m + O(t^(m+2)) + [H_d+O(t²)] e/J.

The leading expression times J is
the left side of (1). Below the
boundary this beats a/2=π/J.
Rounding recovers n.

## A collision that defeats every decoder

Suppose the left side of (1) is
strictly above π, keeping A>0. Put
T=(2πA)^m, so t^m=T/J. Choose
0≤e′≤e with

    0 < π−H_d e′ < K_d T.                                    (4)

Indeed the available interval for
π−H_d e′ runs from π−H_d e to π.
If e=0 the inequalities already
hold at zero.

Take an odd prime p with N/2<p<N by
[Bertrand's postulate, Erdős §5](https://users.renyi.hu/~p_erdos/1932-01.pdf#page=4)
applied at ⌊N/2⌋. The even count
p+1 is in range. Both exceed δ
eventually. With h=a(p+1/2), give
the two waves step angles h−y_j
and h+y_j respectively. We need

    mean y_j = π/J,
    mean sin(l y_j) = s_l e′/J,      s_l=sign c_l.            (5)

It suffices to have |y_j|≤r′t
with some fixed r′<1. Indeed the
step changes relative to each count
then have magnitudes at most
r′t+π/J<t eventually, since m≥3.
Use [428's step interpolation](../428-neighbors/PLAN.md#which-step-lists-are-possible)
for both waves. After rotating the
lth report by −lh the two true means
are conjugates. Their common real
part is within e′/J of each, so
both can give identical reports.

### Fit d+1 groups of steps

We prove (5) with the correct finite
number J of steps for every large J.
Define the additional function

    G_d(x)=(x−G₀(x))/b_d = x^m+O(x^(m+2)).

Let a_{rl} be the sine coefficients
of G_r for r<d. Make d+1 groups of
equal steps within each group,
y=t z_i with proportions w_i for
0≤i≤d. The w_i sum to one. In the
following equations use a weighted
mean over these groups. Require

    mean G_r(t z_i)/t^(2r+1)
         = t^(m−2r−1) (e′/T) Σ_l a_{rl} s_l       for 0≤r<d,
    mean G_d(t z_i)/t^m
         = (π−H_d e′)/(b_d T).                               (6)

For t>0 these are equivalent to (5).
The first d equations give all the
required sine means by the invertible
coefficient matrix. The last then
gives the required first moment
since G₀ has mean H_d e′/J.

The quotients extend analytically
through t=0 by their Taylor series,
with values z_i^(2r+1). Use the
limiting group sizes

    w₀=1/m,          w_i=2/m for 1≤i≤d,

and set

    z_i = r₀ cos(2πi/m),
    r₀ = [(π−H_d e′)/(K_d T)]^(1/m) ∈ (0,1).

These solve (6) at zero. Indeed the
weighted values of the cosine give
the same average as over all m roots
of unity. Each odd moment below m
vanishes by expanding in exponentials.
The mth moment of the cosine is
2/2^m=2^(−2d), from the two extreme
powers. This gives exactly the last
right side in (6).

The derivative matrix in the z_i has
entries

    (2r+1) w_i z_i^(2r).

It is invertible. The squared cosines
are distinct because m is odd and
the angles chosen are distinct in
[0,π). A supplementary pair would
require 2(i+j)=m. Thus column and
row scalings leave another invertible
Vandermonde matrix.

The implicit function theorem now
gives real solutions near these values
for all sufficiently small t and
nearby proportions. Take integer
group sizes by rounding the first d
proportions times J down and completing
to J with the last group. The resulting
proportions converge to the chosen
ones. We may use any fixed r′ strictly
between r₀ and one for large J.
This proves the collision, even with
the moment equations exact on a grid
and with zero measurement error when
e=0.

## What changes for a perfectly steady wave?

Now take A=0 and d fixed. For all
large J the exact condition is

    e/J < sin(dπ/J).                                         (7)

For two counts differing by k, the
distance at harmonic l is 2|sin(πlk/J)|.
For k≥d use l=1 and k≤N−1<J/2.
For 1≤k<d use l=d and J≥2d².
In either case one distance is at
least twice the right side of (7),
so the disks separate the counts.
For three and four equality in (7)
allows common reports by taking all
midpoints. Thus e<dπ works eventually,
and e≥dπ fails.

For example two harmonics on steady
waves allow e<2π eventually. With
positive A tending to zero **after**
the large J limit, (1) instead gives
a limiting budget of 2π/3. Distortion
within even a small fixed positive
A at that scale can arrange different
errors on different harmonics, as
shown in (5). This gives no assertion
for arbitrary sequences A tending
to zero with J.

## A growing number of harmonics

Estimates (1)–(6) used **fixed** d.
Here is a separate result for a
linear speed allowance δ=cJ with
fixed c≥0.

* For c<3/4, at most order log J
  harmonics suffice, with the
  constant depending on c. One
  choice tolerates disk errors
  π/(4J H_d) on every report.
* For c>3/4 even every harmonic
  exactly measured can miss the
  prime label.
* At c=3/4 the first J harmonics
  with zero error suffice. No finite
  number of them can guarantee the
  label with any positive common
  error allowance.

### From the first d harmonics to the count

When c<3/4 all unwrapped θ_j are in

    (0,2b],       b=π/4+πc<π.

Using (2), for |x|≤b we get

    |x−B_d(x)| ≤ b (2d+1) sin(b/2)^(2d).                      (8)

Indeed the central binomial coefficient
is the largest of 2d+1 terms summing
to 4^d. Bound the derivative on the
whole interval and integrate. Take d
large enough to put (8) below π/(2J).
A sufficiently large constant times
log J works since sin(b/2)<1.
Estimate an by b plus the mean of
B_d(θ_j−b) from the rotated reports.
Their errors cost at most π/(4J)
by the exact sum of absolute weights.
This is enough for rounding.

This proves sufficiency with growing
d. We do not claim a matching lower
bound on d. In particular, (1) does
not say how many harmonics are needed
for speed error cJ.

### When even the original sampled arrows can coincide

At c>3/4 take counts 2 and N. Put
K=N−2. Choose 0<ρ<min(1,δ−3J/4)
and use these cell speeds θ_j/a,

| Count | First K cells | Remaining J−K cells |
| ---: | ---: | ---: |
| 2 | ρ | (2J−Kρ)/(J−K) |
| N | J+ρ | (2J−Kρ)/(J−K) |

Their means are 2 and N. The common
value is positive and below three.
All speeds are strictly inside the
allowed bounds, so [the interpolation
in 428](../428-neighbors/PLAN.md#which-step-lists-are-possible)
gives smooth turning in the C¹ class.
Each difference in angle is an integer
number of full turns. With a common
first arrow every sampled arrow agrees.
Count 2 is prime and N=M² is not.

For c=3/4 let ρ tend to zero in the
first row. In the second take ρ=0
itself. The first K cells in the
second row use the full upper limit
and the rest have slack, so they are
still attainable by the interpolation.
All sampled arrows of the two waves
can now be arbitrarily close. Hence
any fixed finite vector of harmonics
admits identical reports with positive
disk errors by continuity.

With zero error and c=3/4 the angles
are in (0,2π]. The J power sums of
v_j determine these J points with
multiplicity. For example form

    P(z)=∏_j (1−v_j z).

The coefficients through degree J
are determined successively from
P(0)=1 and

    P′(z)=−P(z) Σ_{l≥1} J R_l z^(l−1),

by formal expansion of the logarithmic
derivative. The roots recover the
multiset of step arrows. Their angles
in (0,2π] are unique and their mean
is an. This is an exact identifiability
argument, with no stability or efficient
implementation implied.

## Counting the measurements

Charge J equally spaced samples, J
conjugations and J complex products
for the steps. To use another harmonic,
multiply the last power at each site
by the original step. For d harmonics
this totals dJ complex products. Use
d(J−1) complex additions and d real
scalings for the means. Each term
has unit magnitude on ideal waves,
and unnormalized partial sums have
magnitude at most J. A streaming
implementation can keep one first
and one previous arrow, the current
step and power and d running sums.
At the end read d complex means.

A disk tolerance replaces a pair of
coordinate tolerances. For example,
error e/(√2 J) per coordinate suffices
for e/J in a disk. At fixed d and
fixed positive e in (1) this costs
log₂ J+O(1) fractional bits on each
of 2d coordinates. Even on steady
waves larger **order** of common
error is impossible by (7). With
(8) and d of order log J the displayed
sufficient tolerance uses log₂ J
plus log₂ H_d and a bounded number
of further bits per coordinate.

As in 428 these are errors **on the
means**. To compare with errors on
individual arrows, if each stored
complex u_j differs from the ideal
one by at most C/J in magnitude of
the difference, the step error is at
most

    2C/J+C²/J².

For any fixed harmonic l the error
is at most (1+C/J)^(2l)−1, by expanding
the product. Thus the first average
has error at most (2C+o(1))/J and
l averages up to index l have errors
at most (2lC+o(1))/J each. This is
sufficient and need not be sharp for
shared errors. Changing the wave
amplitude itself would also change
these normalized step assumptions.

### Two alternatives with the same sites

* At a budget of 2J complex products
  one could form the ordinary first
  mean twice, with the same starting
  data. With arbitrary errors bounded
  per report, identical errors on
  both copies are allowed. The exact
  collision from [428](../428-neighbors/)
  still works. This comparison gives
  no independent noise averaging.
  Using both harmonics at the same
  product and report counts can
  instead cancel a leading source
  of drift. On steady waves the two
  harmonics also improve the exact
  measurement tolerance.
* If all J individual arrow angles
  can be read, use [local phase
  differences as in 415](../415-lifts/).
  For δ=cJ with c<3/4 use the center
  b above. Allow angular errors of
  magnitude below (π−b)/2 radians
  at each arrow. The same error
  occurs with opposite signs in
  its two incident steps. Thus the
  correct lift of each reported step,
  including its error, lies in
  (b−π,b+π). Choose that lift and
  add the J results. The errors
  cancel and the sum is exactly 2πn.
  This takes J local reports, J
  subtractions and reductions and
  J−1 additions, with no complex
  products required once angles
  are given. It permits constant
  angular precision per arrow.
  Separate measurement errors on
  the step angles need not cancel.

Count decoding once means are known
uses rotations, scalar combinations,
an initial argument for (3) and
rounding. In (8) the center is given.
We grant exact processing and constants
after the reported errors. Arithmetic
on the count or N stored labels can
give the prime decision. All comparisons
keep site count and wave fixed and
change the information read. We make
no claim of overall time or energy
advantage.

## Two harmonics on finite grids

For a concrete comparison take
M=10,20,40,80 and let

    β=a/2,       e=0 or 1/4,       η=e/J,
    L=⌊(11/20) J^(4/5)⌋,    t=aL,    R=t+β.

Here R without an index is a radius.
Give the same sites, product budget
2J, two complex reports and per-report
error radius η to these two designs,

* take two copies of the ordinary
  first average,
* take harmonics one and two.

We predict the first design can miss
the prime label even without errors
at speed budget L, while the second
guarantees the whole count there.
Also give a speed allowance U at
which even the second design can
miss a prime. This will give a
finite bracket, without assuming the
lower and upper constructions optimal.

### Prove a working radius

Use an explicit choice of two sine
weights. Put

    C₁=cos(R cos(π/5)),    C₂=cos(R cos(2π/5)),
    D=1/2+C₁ C₂,    A₁=(C₁+C₂)/D,     A₂=−1/(4D),
    P(x)=A₁ sin x+A₂ sin(2x).

This version of the fifth-degree
idea places the turning points of
the error exactly where we want them,

    1−P′(x)=(cos x−C₁)(cos x−C₂)/D.                            (9)

Check R<π/2, 0<C₁<C₂ and C₁+C₂>1/2.
Then P is strictly increasing on
[−π/2,π/2]. As a quadratic in cos x,
P′ is concave and positive at zero
and one in that variable. On [−R,R]
the largest absolute error is exactly

    E=max |x−P(x)|     at x=R, R cos(π/5), R cos(2π/5).

Indeed the error is odd and (9)
lists both stationary points on
the positive half.

Check with

    V=(t³/24+t⁵/120+η)/(cos t−η)

that

    cos t>η,      t+2V<π/2,     E+(A₁−A₂)η<β.                (10)

The [third moment bound of 428](../428-neighbors/PLAN.md#why-the-two-thirds-power-appears)
and the sine remainder through the
cubic give |mean sin x_j|≤t³/24+t⁵/120.
Thus the first reported argument h
differs from an by at most V, using
|arctan x|≤|x| and (10). Keep all
counts whose steady angle lies within
V of h. As before h is the principal
argument, with no wrap since
0<an≤π/2 and V<π/4.

Between successive candidates take
the midpoint H of their steady angles.
The true an lies within 2V of H, on
one side by at least β. On the right
we have θ_j−H≥x_j+β at each step,
so the true mean of P(θ_j−H) is at
least that of P(x_j+β) by (10).
The latter is at least β−E.
Similarly on the left it is at most
−β+E. From the two reports rotate
each by −lH and combine the imaginary
parts with A₁,A₂. The error is at most
(A₁−A₂)η. Thus the sign decides which
side contains n. These comparisons,
or a lone candidate, give certainty.

For the repeated first average take
k=⌊J/3⌋ and verify

    F_k(t,β)=[(J−k) sin(kt/(J−k)−β)−k sin(t+β)]/J>0.          (11)

Also check t<3π/8 and an odd prime
L<p<N. By [428](../428-neighbors/PLAN.md#read-the-direction-or-force-a-collision)
the mirrored pair at p,p+1 already
has an exact collision at some
smaller speed budget. Duplicating
the reading preserves it.

### Prove a failure with two harmonics

Keep β=π/J and take the three groups
of (6) with proportions 1/5,2/5,2/5.
They are exact here since 5 divides J.
We want

    mean y=β,     mean sin y=η,     mean sin(2y)=−η.             (12)

Use three offsets

    y₀=v,       y₁=q−r,       y₂=−q−r,      r=(v−5β)/4.

The mean is automatic. Use

    C=(sin v−5η)/(4 sin r),
    F(v)=sin(2v)+5η−4 sin(2r)(2C²−1).                          (13)

At a root with −1<C<1 take q in (0,π)
with cos q=C. The sum of the sines
at the last two offsets is −2 sin r
times cos q, giving the second equation
in (12). Using cos(2q)=2C²−1 gives
the third by (13).

Let s=(v−β)/a. Find two consecutive
billionth ticks of s with opposite
strict signs in (13), writing U for
the **upper** tick in speed units.
On their entire closed interval
require

    0<r<π/2,       0<v−r−2β<π,
    cos(v−r−2β)<C<1,       L<U<p<N.                           (14)

Continuity gives a root with q<v−r−2β.
Hence |y_i−β|<v−β for i=1,2.
The remaining value y₀−β=v−β is
positive, attaining the step bound
at s. All magnitudes are strictly
below aU. Both counts p,p+1 have
positive speed by (14). The mirrored
pair of (5) now gives identical
reports at allowance U, since the
two imaginary parts for each harmonic
can be moved to zero, in coordinates
rotated by that harmonic of the
midpoint.

## Checks before scoring

Use standard Python, one CPU and
rational bounds only. No pilots or
random choices. No input files for
the driver. Check every equality
and inequality used in the finite
comparisons by algebra or bounds.
A check affected by failed controls,
undecided rounding or disagreement
is unresolved. Retain all misses,
including ties on strict predictions.

### Eight pairs of bounds

Use `witnesses.csv` in order M=10,20,40,80
and within each size case 0 then 1,
meaning e=0 then e=1/4. Take p to
be the largest prime below N. Give
M,N,J, case,p,L, then E, V, the
positive slack β−E−(A₁−A₂)η and
the left side F_k of (11). Then
give U, C at U, the local arrow
error threshold (π−b)/2 at δ=L,
and the number 2J of complex products.
Here b=π/4+πL/J. Only errors strictly
below this local threshold are claimed.
Store E,V, slack, F_k, C and the
local threshold rounded down in
billionths and U as an integer in
the same units.

Require all checks for (9)–(14)
at every design. For (13) bisect
on integer ticks starting at L
and N−1/2, requiring negative and
positive values there respectively.
Use the integer midpoint rounded
down at each step, moving the lower
end if negative and the upper if
positive. Require strict signs and
verify (14) only on the final tick
interval. No uniqueness assumption
is needed. Check that (12) gives
matching reports by the sine addition
identities, including the sign of
the needed imaginary correction on
each harmonic.

Include two cost comparisons behind
(7)–(8). Check that e=1/4 fits the
steady two-harmonic bound, and test
the growing-d guarantee at δ=J/4
on these same sizes. There b=π/2,
so take the smallest positive d₀ with

    2^d₀ > J(2d₀+1).

This gives (8) below π/(2J). Require
the previous integer to fail that
strict test. Add d₀, the least positive
integer B with 2⁻ᴮ≤π/(4J H_{d₀}),
and Jd₀ products at the end of each
row. Check both neighbors for the
precision. Also verify the identities
in (2) for every integer d through
d₀ by binomial coefficients and
check Σ |c_l|=H_d exactly.

Predict

* all working and failure bounds
  above pass. Each U lies strictly
  between .60 and .80 times J^(4/5)
  and is smaller with noise than
  without noise,
* the additional harmonics at δ=J/4
  require fewer than 24J products
  and fewer than 18 bits per disk in
  the convention above, at every size,
* at M=10 the guaranteed two-harmonic
  budget exceeds 60 and both upper
  bounds stay below 90. Compare to
  the known perfect first-harmonic
  boundary in [428](../428-neighbors/limits.csv),
  strictly between 35 and 36.

Use the stored integers directly
for these forecasts.

### Check a correction from 428 on other grids

A separate test asks whether the
[approximation written after scoring
428](../428-neighbors/README.md#why-137-steps)
still works. The original explanation
gave 11 of 12 correct rounded group
sizes on its own data. Here we use
four sizes outside those data.
This has no bearing on (1).

Use `limits.csv` for M=12,15,16,20
in order and cases 0,1,2 within
each, with 12 rows in all. Take
one harmonic in [428's three cases](../428-neighbors/PLAN.md#where-do-the-complex-answers-meet),
with β₀=B/J, η₀=E₀/J,

| Case | B | E₀ |
| ---: | ---: | ---: |
| 0 | π | 0 |
| 1 | π/2 | 0 |
| 2 | π | 1 |

For these cases use t=aδ and find
the first δ at which

    max_{1≤k≤J/2} F_k(t,β₀) = −η₀

with F_k as in (11). This time
η₀ is the allowance on the single
complex reading, or zero in the
direction case 1 where the angular
uncertainty has already reduced β₀.
Use the predicted group size k̂
given by rounding to the nearest
integer, ties upward, in

    J/3 + J [24(B−E₀)/J]^(2/3) [10B/(B−E₀)−1]/360.              (15)

Give M, J, case, the prediction k̂,
the actual maximizing k at the crossing,
the signed difference k−k̂ and δ at
that crossing rounded down in billionths.
Use [428's proof](../428-neighbors/PLAN.md#complex-reading-with-errors)
for monotonicity and the finite
candidate set. Bisect δ in billionths
between 0 and J/8 as in 428. At
the lower tick every k must be
strictly below the target. Require
the winner there to exceed the target
at the next tick, and already beat all
other candidates even evaluated on
that upper tick. These checks certify
the bracket and uniqueness of k
throughout it. No relationship to
any constant of nature is tested.

Predict (15) rounds correctly in
every row, with k strictly above
J/3 and strictly below 2J/5.
At each size predict at least two
distinct maximizing k among the
three cases.

### Independent calculations

Use outward enclosures with at
least 120 fractional bits of working
precision. Keep enough information
to determine every stored rounding.
Use [428's two bounds for π](../428-neighbors/PLAN.md#two-calculation-routes)
including the same 128 arctangent
terms, and the same sine and cosine
remainder or alternating bounds.
For angles in radians one can avoid
quadrant reduction when the absolute
value is at most two in the driver
or at most π in the checker. The
alternating tails in the checker
are decreasing after the first 24
terms there. Larger arguments in the
driver can use duplication from the
half angle. Keep the sign of sine
when using symmetry. Bound the full
step interval in (14) by interval
arithmetic or monotonicity on the
component angles. Compare integral
powers by integers, and bound the
cube root in (15) by adjacent powers
or test the rounded integer by cubing
after removing the shift and scale.

* The driver obtains classroom labels
  by striking every second or later
  multiple of each integer from two
  through M in the range 2,…,N.
  Calculate the weights (9) from
  cosines, and use sine directly in P.
  Use (13) without clearing the
  denominator. In (2) combine the
  two conjugate binomial expansions
  by convolution of their coefficient
  lists to verify the derivative
  and compare with the explicit
  c_l. For (15) use the shifted
  sines of F_k as in 428.
* The checker removes the products of
  any two integers at least two and
  at most N with product ≤N. Use
  cos(π/5)=(1+√5)/4 and
  cos(2π/5)=(√5−1)/4, by the sum
  of the fifth roots of unity and
  doubling. Use integer square root.
  Solve P′=1 at the two prescribed
  points by two linear equations
  and evaluate P through sin x and
  cos x. For (13) use sine and
  cosine of v and r, double angles
  and verify signs after multiplying
  the residual by sin r>0. In (2)
  repeatedly multiply the trigonometric
  coefficient list by 2−2cos x.
  Reconstruct the bounds on each
  saved tick interval, including
  its two endpoints. For (15) take
  the two components of the mean
  step first and then project as
  in 428.

Check all headers, fields, row
counts, order, controls and forecasts
by default. Use `--details` for extra
output. Both programs check their
own bounds. Aim for seconds to a
minute per program.
