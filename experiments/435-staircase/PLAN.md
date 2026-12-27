# 435 · How many extra harmonics are useful at each speed?

An exactly steady wave allows twice
as much error with two harmonics as
with one. But [432](../432-harmonics/)
gave a different answer on much more
uneven waves. What happens in between?

We predict a **sequence of speed ranges**.
With three readings, for instance,
the limiting tolerable error will drop
from 3π to 6π/7 and then to 6π/11,
in the units below. At each transition
we predict the entire curve of
intermediate values. Some of the leading
weights can vanish along parts of
the curve.

## What is measured?

Use the instrument and errors of
[432](../432-harmonics/PLAN.md#the-instrument).
Let M≥4 be integral, N=M², J=4N,
and a=2π/J. The frozen wave makes
n turns, 1≤n≤N, with any starting
phase. Its speed n+f′ is positive,
where f is real, C¹ of period one
and |f′|≤δ. Here δ can depend on J.
The steps on the J equal cells have
angles

    θ_j=an+x_j,     mean x_j=0,     |x_j|≤t=aδ,     θ_j>0.

For **fixed** integer d≥1 take
d complex reports

    R_l = mean exp(i l θ_j) + error_l,      l=1,…,d.

Each error can be any complex number
of magnitude at most e/J, with e≥0
fixed. Only these reports are given.
All measurements use the same wave.
We allow arbitrary decoding and want
certainty on every allowed input and
error. The task is either to give
the count n or to report its prime
label, counting one as a nonprime.


## The proposed boundary

Choose 1≤r≤d and put b=2r+1.
Take any sequence of speed budgets
with

    J t^b / [2^(b−1) b!] → B,       0≤B<∞,
    J t^(b−2) → ∞                    if r>1.                  (1)

A positive B means δ is asymptotic
to A J^(1−1/b), with

    B=(2πA)^b / [2^(b−1) b!].

Zero B describes the range below
this scale but above the previous
one. For r=1 it even includes δ=0.

Take real coefficients c₁,…,c_d and
write

    M_j(c)=Σ_l c_l l^(2j+1),     W(c)=Σ_l |c_l|.

We predict the boundary is given by

    V = min  e W(c) + B |M_r(c)|                              (2)
        over M₀(c)=1,   M_j(c)=0 for 1≤j<r.

* For V<π we can recover n for all
  sufficiently large J.
* For V>π an odd prime and the
  following even count can give
  identical reports for all
  sufficiently large J.

Both claims hold at every fixed d.
The boundary is sharp in this strict
sense, leaving equality open. We
give below a finite list attaining
(2). The reader can reproduce the
answer for any d using fractions.

The lower odd powers in (2) are
the errors we must cancel to keep
a fixed margin. The power b is
just becoming important. We can
either suppress it or keep it and
use less of the available error
budget on the measurement itself.
The same choice is forced even if
we allow arbitrary nonlinear rules.

Once δ/J^(1−1/(2d+1)) tends to
infinity, the collision of
[432](../432-harmonics/PLAN.md#a-collision-that-defeats-every-decoder)
at a sufficiently large fixed A
works even with zero error. For
oscillating budgets these statements
apply along the respective subsequences.
Indeed one can pass to a subsequence
on which all d scaled powers in (1)
have limits in [0,∞]. The first
finite one gives (1), or they are
all infinite.

## Recover the count below the boundary

Take coefficients c giving a strict
value below π. Use the first report
to set h equal to its principal
argument. As in [432](../432-harmonics/PLAN.md#estimate-the-mean-for-any-fixed-d),
rotating its ideal average by −an
leaves real part at least 1−t²/2
and imaginary part of magnitude
at most t³/6 since the x_j sum to
zero. Thus there is no wrap for
large J, even with the allowed
errors, and

    h−an=O(t³+1/J).

For an odd sine sum P(x) we can
estimate an by h plus the mean of
P(θ_j−h). For each sin(lx) take
the imaginary part of R_l rotated
by −lh. Every report error still
has magnitude at most e/J even when
its value affected the choice of h.

For P₀(x)=Σ c_l sin(lx) and

    κ=(−1)^(r+1) M_r(c)/b!,

the constraints in (2) give

    x−P₀(x)=κ x^b+O(x^(b+2)).                                 (3)

If B=0 use P₀ unchanged. The largest
|θ_j−h| is O(t+1/J), so the error
from (3) is o(1/J). The reports
cost at most eW(c)/J. Thus the
estimate is within π/J of an and
rounding gives n.

For B>0 use the polynomial

    T_b(s)=2^(b−1) s^b + Σ_{j<r} q_j s^(2j+1)
    with T_b(cos u)=cos(bu).

Use the first r harmonics to form
each G_j(x)=x^(2j+1)+O(x^b) for
0≤j<r. Matching odd Taylor terms
gives an invertible Vandermonde
system at 1²,…,r² after scaling.
As in [432](../432-harmonics/PLAN.md#estimate-the-mean-for-any-fixed-d)
use

    P_t(x)=P₀(x)−κ 2^(1−b) Σ_{j<r} q_j t^(b−2j−1) G_j(x).

Each weight changes by O(t²).
Now 1/J=O(t^b), hence |θ_j−h|≤t+O(t³).
On that interval

    x−P_t(x)=κ 2^(1−b) t^b T_b(x/t)+O(t^(b+2)),
    |T_b(x/t)|≤1+O(t²).

The second bound uses the fixed
polynomial's bounded derivative on
[−2,2]. Multiplying the full error
bound by J gives at most

    B |M_r(c)| + e W(c) + o(1) < π

eventually, again giving the count.

## Why every decoder fails above the boundary

First take e>0. Let v_j be the
vector with entries l^(2j+1) for
l=1,…,d. Consider in real d-space

    C=[−e,e]^d + [−B,B] v_r + span(v₁,…,v_{r−1}).

This is closed and convex, as a
sum of a compact convex set and
a linear subspace. If π<λ<V,
then λv₀ belongs to C. Otherwise
let h₀ be its nearest point in C.
The vector c=λv₀−h₀ satisfies

    c·λv₀ > c·h₀ ≥ c·h      for all h in C,

by differentiating squared distance
along each segment from h₀ to h.
Since 0 is in C, c·v₀ is positive.
Since the subspace is unbounded
in each of its nonzero directions,
M_j(c)=0 for 1≤j<r. The maximum
of c·h over C is eW(c)+B|M_r(c)|.
Dividing c by c·v₀ now contradicts
the definition of V.

Scale a representation of λv₀ by
π/λ and move the moment terms to
the other side. We have real h_j
and a vector ξ with

    π v₀ + Σ_{j=1}^r h_j v_j = ξ,        |ξ_l|<e,              (4)
    |h_r|<B if B>0,     h_r=0 if B=0.

When r=1 and B=0 this just requires
e>dπ. The exact steady collision
from [432](../432-harmonics/PLAN.md#what-changes-for-a-perfectly-steady-wave)
already suffices. Otherwise Jt→∞
by (1).

### Build two lists of step angles

Choose an odd prime N/2<p<N as
in [432](../432-harmonics/PLAN.md#a-collision-that-defeats-every-decoder),
using [Erdős §5](https://users.renyi.hu/~p_erdos/1932-01.pdf#page=4)
at ⌊N/2⌋. Since t→0 we have p>δ
eventually. Give p and p+1 the
respective lists

    a(p+1/2)−y_i,     a(p+1/2)+y_i

of J angles each. Write y_i=t z_i.
Require all |z_i| bounded by a fixed
number below one. Put h₀′=π and
h_j′=h_j for j≥1. Impose

    mean z_i^(2j+1) = (−1)^j (2j+1)! h_j′ / (J t^(2j+1))       (5)

for j=0,…,r if B>0, and for j=0,…,r−1
if B=0. This gives mean y_i=π/J.
The steps have the required means
and differ from them by strictly
less than t for large J since Jt→∞.
Thus [428's interpolation](../428-neighbors/PLAN.md#which-step-lists-are-possible)
realizes both as forward waves with
continuous speed.

Expanding each sine now gives

    J mean sin(l y_i) = ξ_l+o(1).

For B>0 the omitted terms are
O(Jt^(b+2)) and for B=0 they are
O(Jt^b). Both tend to zero. In
coordinates rotated by −la(p+1/2)
the two ideal reports have a common
real part and opposite imaginary
parts. By the strict inequalities
in (4) these imaginary parts can
be erased by errors smaller than
e/J, giving identical reports.

### Exact group sizes and small moments

It remains to realize (5) by J
equally weighted steps. For j<r
the targets tend to zero by (1).
If B>0 the final target tends to

    (−1)^r h_r / [2^(b−1) B],

strictly between ±2^(1−b). Choose
a fixed radius ρ<1 sufficiently
near one. Use the r+1 locations

    z=ρ cos(2πi/b),        i=0,…,r,

with weights 1/b at i=0 and 2/b
at the other locations. These
weights amount to counting the
cosine on all b roots of unity.
Expanding in exponentials shows
that all odd moments below b vanish,
and moment b is ρ^b/2^(b−1) from
the two extreme powers. Negate
the locations to reverse that last
moment. A mixture of the two lists,
using a positive share of each,
attains the limiting target exactly.

Keep these 2(r+1) groups. Allow the
r+1 locations of the original list
to vary. In the map to the r+1 odd
moments, their derivative columns
have entries

    (2j+1) w_i z_i^(2j),      0≤j≤r,

where w_i is the actual share of
that group in the mixture. This
matrix is invertible by the distinct
squares of the selected cosines.
Indeed a supplementary pair would
require 2(i+i′)=b, impossible for
odd b.

For B=0 use r pairs at ±i/(r+1)
for i=1,…,r with equal weights,
and vary just the positive r
locations. The same matrix for
j<r is invertible, and the limiting
targets are all zero.

In both cases round all but the
last group sizes down after multiplying
by J and complete the last group to
J in total. The new proportions
converge to the strictly positive
ones above. The implicit function
theorem with **both proportions
and target moments as parameters**
gives nearby locations matching
(5) exactly for all sufficiently
large J. Thus we do not need any
comparison between a rounding error
and an individual vanishing target.
All locations stay a fixed positive
distance inside (−1,1).

### Zero measurement error

For e=0 the case V>π requires
r=d and B>0. Indeed for r<d one
can set M_r=0 as well by matching
r+1 moments. At r=d we show below
that |M_d|=(d!)². Thus

    B (d!)² = K_d (2πA)^(2d+1) > π,

where K_d is from [432](../432-harmonics/PLAN.md#prediction-with-fixed-d).
Take a slightly smaller positive A
preserving this strict inequality.
Its speed allowance fits eventually
by (1), so the [exact sine equations
of 432](../432-harmonics/PLAN.md#fit-d1-groups-of-steps)
give a collision with no residual
measurement error.

## A finite formula for the boundary

Use subsets I of {1,…,d} of size r
or r+1. For l in I put

    c_l(I)= (1/l) ∏_{k in I, k≠l} k²/(k²−l²),

setting the other coefficients
to zero. Write

    W_I=Σ_l |c_l(I)|,         P_I=∏_{l in I} l² for size r,
                              P_I=0 for size r+1.

Then

    V = min_I [e W_I + B P_I].                                (6)

Indeed the weights l c_l(I) interpolate
a polynomial at zero from its values
at the l². They give the unique match
of M₀=1 and M_j=0 for 1≤j<|I|,
by Lagrange interpolation. Thus
M_r=0 for size r+1. For size r apply
the interpolation rule to the
polynomial

    s^r−∏_{l in I}(s−l²)

of degree at most r−1. This gives
M_r=(−1)^(r−1) P_I. A support of
size less than r is impossible.
The polynomial vanishing just at
its squared indices would have
degree less than r and nonzero
value at zero.

To see why this list suffices, take
any feasible c. If M_r≠0 and more
than r entries are nonzero, move
along a line supported there which
preserves M₀,…,M_{r−1}. A nonzero
direction exists by dimension.
Until a sign changes in c or M_r,
the cost is affine. Move toward
decreasing cost until one of these
quantities vanishes. That endpoint
must be finite since the cost is
nonnegative. For constant cost take
a direction with a finite endpoint,
possible by one changing coordinate.
Once M_r=0 preserve it too and
continue whenever the support has
size above r+1. Each move reduces
the support or adds this last
constraint permanently. The resulting
list member costs no more. This
also proves attainment in (2).

### How to read the curve

Use x=B/π, y=e/π. At fixed x the
limiting threshold for y is

    Y_{d,r}(x)=max(0, max_I (1−xP_I)/W_I).                    (7)

Strictly below it there is certainty
and strictly above it there is a
collision. If the maximum of the
subset lines alone is negative,
even y=0 fails. The zero line in
(7) is just a way to draw that region.

Write A_{d,r}=min_{|I|=r} W_I.
At x=0 the height is 1/A_{d,r}.
For r<d the last horizontal part
has height 1/A_{d,r+1}. To see
the strict drop, take a minimizing
list for r+1 constraints. Multiply
each coefficient by 1−ε l², where
0<ε<1/d². It still meets the first
r constraints and its absolute sum
is strictly smaller. At B=0 in
(2) one can reduce every support
to r by the line argument above,
ignoring M_r altogether. Hence

    A_{d,1}=1/d < A_{d,2} < ⋯ < A_{d,d}=H_d

when d>1. The last equality follows
from [432, (2)](../432-harmonics/PLAN.md#estimate-the-mean-for-any-fixed-d)
by uniqueness. At r=d the single
subset line descends to zero at
x=1/(d!)².

Each curve is continuous, convex
and nonincreasing, as a maximum
of finitely many such lines. Its
terminal height gives the constant
budget through the next range of
speeds in (1), until x at the next
r becomes positive. The first
height d agrees with the steady
threshold of 432. The last line
recovers that study's fixed-d law
at positive A.

## Two and three reports

In each row x means the scaled
power for **that** r. Take the
maximum of the listed lines and
zero. Omit lines which cannot
win in the interior of any interval.

| d | r | Lines for Y | Changes at positive x |
| ---: | ---: | :--- | :--- |
| 2 | 1 | 2−8x, 1−x, 2/3 | 1/7, 1/3 |
| 2 | 2 | (2/3)(1−4x) | 1/4 |
| 3 | 1 | 3−27x, 2−8x, 6/7 | 1/19, 1/7 |
| 3 | 2 | (6/7)(1−9x), (2/3)(1−4x), 6/11 | 2/53, 1/22 |
| 3 | 3 | (6/11)(1−36x) | 1/36 |

For example with d=2 through the
first transition the dominant
weight starts at 1/2 on the second
harmonic. The second reading has
twice the response to the count
on a steady wave. But its sine
bends faster. When x exceeds 1/7
the single first harmonic supplies
the larger allowance. Beyond 1/3
one should cancel the cubic term,
using weights 4/3, −1/6. The next
drop only appears at speeds of
order J^(4/5).

With d=3 the first transition can
end at 6/7 by using harmonics
1 and 3 or 2 and 3. Both choices
give W_I=7/6. In the next transition
the pair 1 and 3 costs P_I=9 and
the pair 2 and 3 costs P_I=36.
Thus the tie breaks as soon as
the fifth power matters. Even
the pair 1 and 2 wins for a while
before all three are needed.

### What this costs

Use [432's accounting](../432-harmonics/PLAN.md#counting-the-measurements).
For all d harmonics take J complex
samples, dJ complex products,
d(J−1) additions, d scalings and
d complex readings with disk errors
e/J. At fixed e>0 this requires
log₂ J plus a bounded number of
fractional bits per coordinate.
Assume exact processing and exact
knowledge of the speed bound. For
fixed d the finite choice of weights
can precede the measurement. The
whole count also permits an ordinary
arithmetic or lookup decision on
the label.

The subsets in (6) describe leading
weights. Even with zero leading
weight the first harmonic can
supply the center, and the small
corrections to (3) can use additional
harmonics. We count all d reports
throughout and make no minimal
hardware claim. This comparison
keeps the amplitude constant,
as in 432. [433](../433-amplitudes/)
examines varying lengths.

## Exact controls at three edges

Here are further checks with no
restriction on finite d.

* At r=1 each singleton l gives
  l−l³x. Adjacent lines l and l−1
  cross at 1/(3l²−3l+1) for l≥2,
  in increasing order as l decreases.
  Thus the best singleton decreases
  one at a time. To find where the
  horizontal part takes over, a
  pair i<k has

      W_{i,k}=k/[i(k−i)]−1/k.

  For fixed k this is smallest at
  i nearest to k/2. The minimum
  strictly decreases as k increases.
  Indeed the even case gives 3/k
  and the odd case gives
  3/k+4/[k(k²−1)], between 3/k
  and 3/(k−1). Hence with g=⌊d²/4⌋
  the terminal height is dg/(d²−g).
  It meets the singleton ⌈d/2⌉ at
  x=1/(d²−g). For even d this occurs
  strictly between the two neighboring
  singleton crossings, using infinity
  on the right for l=1. For odd
  d≥3 it is exactly at the crossing
  with ⌊d/2⌋. Thus there are
  ⌊d/2⌋+1 positive-length sloping
  pieces from d through ⌈d/2⌉.
  At d=1 the terminal height is
  zero with the same formula.
* At r=d−1 for d≥2, write C_l for
  the weights on the full set from
  (6). Dropping k gives weights
  C_l(1−l²/k²), by interpolation.
  This sloping line meets the
  horizontal line 1/H_d at

      x = Σ_l |C_l| [k²−|k²−l²|] / [(d!)² H_d].

  The numerator is at most
  Σ_l |C_l| l²=d by the [binomial
  sum of 432](../432-harmonics/PLAN.md#estimate-the-mean-for-any-fixed-d).
  Equality holds only for k=d.
  Thus the final sloping line uses
  1,…,d−1 and ends at d/[(d!)² H_d].
* At r=d the single slope ends at
  1/(d!)² by (6).

## Finite checks before scoring

Use standard Python on one CPU, exact
rational arithmetic, no input tables,
pilots, or random choices. Test every
1≤r≤d≤10 in increasing d then r.
Use the integer mask Σ_{l in I}2^(l−1)
for a subset I. Include the zero
line as mask 0. This is a control
for the maximum in (7). It has no
corresponding choice of harmonics.

For all fractions use coprime integers
with positive denominator, including
0/1 for zero. Where a column needs
a list of masks, give the distinct
masks in increasing order separated
by a single space. Keep **all ties**.
When selecting one representative
use the smallest mask in the list.

### frontiers.csv

For each d,r give one row per
maximal straight piece of (7) of
positive length, in increasing x.
Always include the final horizontal
piece extending to infinity. Use

    d r part xn xd yn yd mask wn wd P at inside

with part starting at one for each
curve. Give the starting x and y
as xn/xd and yn/yd. In at give the
list of masks attaining this y at
this x. In inside give the list
attaining (7) on the open piece.
In mask give the representative
for **inside** and in wn/wd and P
give its W_I and P_I. For the zero
line use 0/1 and 0 by convention.

Require the first start at zero,
strict increase of starts and of
slopes, continuity, strict decrease
of starting heights through the
last start and nonnegativity
throughout. Check every endpoint
against every line, including that
all equality cases are recorded.
Check the interior winner lists by
midpoints, using the start plus one
on the last piece, and equality of
line coefficients for each tie
there. At infinity require the
chosen slope zero and all other
slopes nonpositive. These checks
certify the full curves by linearity.

### stages.csv

Give 55 rows of integers with columns

    d r candidates slopes active touches startn startd endn endd lastn lastd

Record the number of size r and
size r+1 subsets combined, excluding
the extra zero line. Give the number
of sloping pieces, the number of
distinct subset masks winning on
any open piece, then the number of
other subset masks winning just at
one or more endpoints. Exclude
mask 0 from both mask counts. Use
start and end for the initial and
terminal heights and last for the
x where the horizontal piece starts,
each as numerator and denominator.

Check all matching heights between
successive r at fixed d, strict drops,
the two small examples and all three
edge formulas. For the examples
verify the stated lines on their open
pieces, the change locations, ties
mentioned in the text and the final
horizontal parts.

### Additional forecasts

We predict these patterns across
the finite menu. Score each statement
on each applicable curve, keeping
the affected supports in the table.

* Every open sloping piece has a
  unique winning mask.
* Whenever two consecutive sloping
  pieces occur, the representative
  changes by moving exactly one
  harmonic from l to l−1.
* At r<d the last sloping representative
  can be obtained by dropping the
  largest harmonic of **some** winning
  horizontal subset.
* At each d≥4 the curve r=2 has
  more sloping pieces than r=1.
  Score once per d.

These are guesses beyond the three
symbolic controls. The proof of
(1)–(7) does not rely on them.

### Two calculations

The driver should enumerate combinations
of indices. Use the product formula
(6), checking every moment through
the first unconstrained one and
the sign of each coefficient in
increasing index order, alternating
from positive. For the upper envelope,
sort by increasing slope, retaining
the highest intercept on parallel
lines and all identical winners.
Append one line at a time. While the
new crossing lies at or before the
start of the last retained line,
discard that line and recompute the
crossing. Restrict this list to x≥0
and recover all endpoint ties from
the full list.

In the checker enumerate integer masks
and solve the odd moment equations
by elimination over fractions. Read
P_I from |M_r| and compare with the
specified product or zero. For each
candidate line intersect x≥0 with
all the half-lines on which it beats
or ties each competing line. Parallel
lines can give no restriction or an
empty intersection. Keep singleton
intersections for endpoint ties.
Collect positive-length intervals
with the same endpoints as one piece.
Compare the masks, fractions and
all counts with the tables.

Check every header, field, order,
control and forecast by default.
The checker should also offer
`--details` for extra reporting.
Keep all misses. Leave conclusions
depending on a failed control or
calculation disagreement unresolved.
The largest pair of subset sizes has
at most 462 masks combined. Aim for
seconds to a minute per calculation.
