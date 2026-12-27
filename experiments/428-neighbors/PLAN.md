# 428 · Can the average step identify the whole count?

[425](../425-doubling/) spends 320,000
products per new wave through 100.
Its lamp reports a prime label without
reading out the count. We ask what
happens if **one precise average** may
give the count along the way.

Take the step from each arrow to its
neighbor. Average the steps as unit
arrows. This costs only **400 products**
for the same 100 counts. We predict
that even with uneven turning the
direction can identify the whole count.
The useful speed range should grow like
the two-thirds power of the number of
sites.

## What is measured?

Keep integer M≥4, N=M², J=4N samples
and unknown n in 1,…,N. Use the same
frozen wave as in [421](../421-power/PLAN.md#the-task),
allowing a variable speed budget δ≥0,

    u_j = exp(2πi(nj/J + φ + f(j/J))),
    |f′| ≤ δ,       n+f′ > 0.

Here φ is arbitrary and f is real,
C¹ of period one. We require a correct
answer for all these waves and all
allowed measurement errors. Compare
two tasks,

* report n,
* report whether n is prime, counting
  one as a nonprime.

Use the mean

    R = J⁻¹ Σ_j conjugate(u_j) u_{j+1},

with indices taken circularly. The
starting phase cancels. Keep either R
or one real projection of R fixed before
the measurement. Allow additive error
bounded in absolute value by η on
the reported number. For complex R
this is Euclidean distance. Also consider
reporting just its direction with error
bounded in radians. We permit arbitrary
processing of the one report. Individual
arrows, products and partial sums are
unavailable to the decision.

Write

    a=2π/J,      t=aδ,      x_j=2π(f((j+1)/J)−f(j/J)).

Then

    R = exp(ian) Z,       Z=mean exp(ix_j),
    Σ x_j=0,       |x_j|≤t,       x_j>−an.                     (1)

A steady wave has Z=1. Below we often
bound the effect of uneven speed
without the last constraint and
construct examples where it holds.

## Predictions for perfect readings

For each M take the supremum of the δ
allowing certainty. As J grows we
predict the following equivalents.

| One report | Whole count | Prime label |
| --- | ---: | ---: |
| Complex R or its direction | (3/π²)^(1/3) J^(2/3) | (3/π²)^(1/3) J^(2/3) |
| Best fixed real projection | √(J/π) | √(J/π) |
| Plain real part | 5/2 | √7 |

We give the exact finite boundary in
the first row, also with errors.
For the second, the projection
(Re R−Im R)/√2 achieves the leading
constant. For the third we include
the two limiting values themselves
in the guarantee at every size.

At any fixed fraction below these
limits the error one can tolerate
has order J⁻¹ in the first two rows
and J⁻² in the last. Thus a single
number can be enough, but the reading
needs increasing precision.

## Which step lists are possible?

Let y_j=x_j/a be the average change
from speed n over cell j. The list
has mean zero. For n>δ we can realize
every list in [−δ,δ] **except** one
with adjacent opposite extremes when
δ>0. Include the last and first cell
as neighbors. At an extreme the
derivative f′ must take that value
throughout the cell. Opposite extremes
cannot meet continuously.

For sufficiency use the [interpolation
in 426](../426-residues/PLAN.md#which-steps-fit-a-smooth-wave).
Assign the extreme derivatives on
their whole cells and zero at all
remaining unassigned joins. On each
remaining cell ramp from the left
value to a constant, then back to
the right value. Use equal short ramps
and choose the constant for the exact
mean. As the widths go to zero it tends
to the required mean, in the interior.
This also works when n≤δ if all means
are in the open interval (−n,δ) and
strictly within the speed bound.
Integration gives a periodic C¹
function. Lists needing opposite
extremes can still be approached
by scaling toward zero.

## Complex reading with errors

Use 0≤t≤3π/8 for the moment and
0<β≤π/J. Put

    c_k = k/(J−k),
    F_k(t,β) = [(J−k)sin(c_k t−β)−k sin(t+β)]/J,
    D(t,β) = −max_{1≤k≤J/2} F_k(t,β).                        (2)

For the complex measurement set β=π/J.
For a direction reading alone with
error at most ω radians, set β=π/J−ω
and use η=0 in the test below. At
ω≥π/J the steady waves at three and
four already admit the same direction
report.

For **either task** predict certainty
exactly when

    η < D(t,β),                                              (3)

also allowing equality if t>0 and J/2
is the **only** maximizing k in (2).
For larger t than the stated range
we predict failure even with zero
error.

### Extremal steps for a given β

Maximize the mean of g(x)=sin(x−β)
over |x_j|≤t and Σ x_j=0. Ignore
smoothness and positivity for now.
A maximum exists by compactness.
At t=0 the answer is clear. Otherwise
we claim a maximum has k entries
−t and J−k entries c_k t. In fact
the optimal value is the maximum
in (2).

On the lower side x<β the function
is strictly convex. On the upper
side x>β it is strictly concave,
since t+β<π here. At most one
coordinate can be in (−t,β) and
strictly below t. Two such interior
coordinates could be moved in opposite
directions, increasing the sum by
strict convexity in one direction.

Suppose one such coordinate ξ occurs.
There must be another interior
coordinate. Otherwise ξ is minus a
sum of an odd number of endpoints,
impossible in (−t,t) since J is even.
This also rules out ξ altogether
when t≤β. The other interior value
v must have g′(v)=g′(ξ) by two-sided
variation at fixed sum. It cannot be
β because g′(ξ)<1. Thus v>β,
and equality of cosines implies
v+ξ=2β since the shifted arguments
are in (−π,π). Replace both by β.
Their sum is preserved and their
two contributions still sum to zero.

Now all coordinates are at −t or in
[β,t], unless t<β when they are all
endpoints. In the latter case take
k=J/2. Otherwise concavity on [β,t]
puts the maximum at equal upper
coordinates. In particular any
maximizer already of this form has
all its upper entries equal, by strict
concavity between distinct points
of this interval. The mean constraint
gives c_k t as claimed. Conversely
every listed pattern is feasible for
the relaxed problem. If k=J/2 alone
maximizes and t>0 then **only**
balanced endpoints can maximize.
Indeed a replacement above would
have put a β strictly below t among
the upper entries.

### The first zero and a prime with room to spare

For 0<t≤3π/8 each derivative

    ∂F_k/∂t = (k/J)[cos(c_k t−β)−cos(t+β)]

is positive since |c_k t−β|<t+β<π.
Thus D decreases strictly from sin β.
It reaches zero at a unique t_* in
this range. To see the crossing take
k=⌊J/3⌋, so k/J>.32 and c_k≤1/2.
Shifting sine by β costs at most β.
Using the cubic lower and quintic
upper Taylor bounds for sine gives

    F_k(t,β) ≥ (k/J)[(1−c_k²)t³/6−t⁵/120]−β.                 (4)

This is positive at t=3π/8 for J≥64
and at t=π/4 for J≥196, using
3.14<π<22/7. At the crossing k=J/2
cannot be a maximizer since its
value is −cos t sin β<0.

For all t≤t_* there is an odd prime p
with

    δ=t/a < p < p+1 ≤ N.

For M=4,5,6 use 13,23,31 respectively,
all above 3N/4. For M≥7 use
[Bertrand's postulate, Erdős §5](https://users.renyi.hu/~p_erdos/1932-01.pdf#page=4)
with ⌊N/2⌋>1. A prime strictly between
that integer and its double exceeds
N/2 and is below N. This suffices
since t_*<π/4. These pairs have
opposite labels as p+1 is even
and above two.

### Read the direction or force a collision

In coordinates rotated by −an the
distances of Z to the two boundary
lines of the sector of half-angle β,
signed positively inside, are

    sin β Re Z ± cos β Im Z.

By (2) and reflection both are at
least D(t,β). Strict separation from
the lines therefore persists under
(3) for complex error η. At the
exceptional equality both distances
are strictly larger than the bound,
since a balanced list of both extreme
steps would have an adjacent opposite
pair. For direction errors this argument
first puts the true direction strictly
within β of an, leaving room for ω.
In both cases choose the nearest of
the steady directions. No zero vector
can enter this decision.

To prove sharpness take the pair
p,p+1 above. At p use a maximizing
pattern from (2). At p+1 use its
negative. Their Z values are complex
conjugates. Rotate the means into
coordinates with first axis at angle
ap+π/J. For β=π/J they have identical
first coordinate and second coordinates
−D,+D. While D≥0, errors of size D
can put both at their midpoint.
At t=0 these are steady inputs.
For t>0 and k<J/2 the positive step
c_k t has slack, so both lists are
attainable by the interpolation
above. If only k=J/2 maximizes, we
can approach the midpoint test by
shrinking t a little, enough whenever
η>D.

At t=t_* the boundary itself is
attained. For the complex case the
two means coincide. For a direction
report with β=π/J−ω the maximizing
Z makes angle β since its real part
is positive and its signed distance
to that line is zero. The two original
directions are 2ω apart and can
report the same direction. For any
larger speed allowance keep this
very pair at the crossing. This
also handles t beyond 3π/8.

### Why the two-thirds power appears

The real part of Z drops by at most
t²/2. Its sideways change starts
at cubic order since the linear
term has mean zero. For |s|≤1,

    (s+1)(s−1/2)²=s³−3s/4+1/4 ≥ 0.

Apply this to x_j/t and its negative.
It gives |mean x_j³|≤t³/4. The
pattern k=⌊J/3⌋ in (2) has mean cube
−t³(1/4+o(1)). Its limiting proportions
are a third at −t and two thirds at
t/2. Thus by Taylor expansion, for
t=O(J^(−1/3)) and 0<β≤π/J,

    D(t,β) = β−t³/24+o(1/J).                                  (5)

Indeed the real part correction costs
O(β t²+β³) and the fifth-order
sine remainder costs O(t⁵). The
error estimate is uniform in these
ranges with fixed implied bound on t.

At δ=C J^(2/3) the leading margin
for β=π/J becomes

    [π−π³ C³/3]/J.

This changes sign at the first constant
in the table. With either complex or
direction errors strictly below that
speed scale by a fixed fraction, the
tolerable error has order 1/J.
For example (5) still gives room
for some ω=c/J with c>0. Steady
adjacent opposite labels preclude
larger order for either measurement.

## A single real projection

Choose a fixed angle θ, possibly
depending on J, and report

    Re(exp(iθ)R)
      = b_n(1−d)−sin(θ+an) v,        b_n=cos(θ+an),
    0≤d=1−Re Z≤t²/2,                |v|=|Im Z|≤t³/6.            (6)

The last bound uses |sin x−x|≤|x|³/6
and (1). We predict the best tolerable
radius of real measurement error, as
a supremum over fixed projections,
for δ=C√(J/π) with 0≤C<1 fixed. For
either task it is

    η_* = (1−C²) a/(2√2) + o(a).                             (7)

For C>1 even perfect measurement
fails for all sufficiently large J.

### A direction with uniform spacing

Use θ=π/4. Then b_n is decreasing,
|b_n|≤1/√2, and

    b_n−b_{n+1} ≥ a/√2

by integrating sine on [π/4,3π/4].
Write D₀=t²/2 and suppose D₀≤1. A
lower and upper bound on the real
measurement before error are

    b_n−D₀ max(b_n,0)−t³/6,
    b_n−D₀ min(b_n,0)+t³/6.

In comparing successive counts of
the same sign of b_n, only one
endpoint loses from shrinkage.
Across a change of sign the gap
before the cubic allowances is
at least (1−D₀)a/√2. Hence in
both cases the separation between
the two intervals is at least

    L=(a−t²/2)/√2−t³/3.                                      (8)

Use a<1 for the cross-sign bound.
Any η with 2η<L works, using these
intervals enlarged by η. As t²/2=C²a,
this proves the required lower bound.

### Why no projection does better to first order

At one end of the arc θ to θ+π/2,
the absolute sine is ≤1/√2 and the
absolute cosine ≥1/√2. Choose adjacent
counts p,p+1 approaching this end,
with p an odd prime and p+1 even.
Require δ<p and p+1≤N.

Near the lower end use [Bertrand's
postulate](https://users.renyi.hu/~p_erdos/1932-01.pdf#page=4)
at ⌊N^(3/4)⌋. Near the upper end
choose the largest prime p<N. Then
p/N→1 by the [prime number theorem
in Zagier](https://www.math.toronto.edu/nhoell/newmans_proof.pdf#page=2).
Indeed π(x)∼x/log x puts primes in
((1−s)N,N) for every fixed 0<s<1
for all large N, since the difference
of the counts is asymptotic to
sN/log N. Both choices give enough
room for the whole distortion.

On this pair the steady values have
the same sign and differ by at most

    (1/√2+o(1)) a.

Both have magnitude at least 1/√2−o(1).
The error terms are uniform in θ by
the unit derivative bounds. Keep the
smaller magnitude fixed. On the larger
one use half the x_j equal to r and
half to −r, 0≤r<t. This multiplies
the value by cos r with no change
of direction. The interpolation
ensures attainability. For t=0 simply
keep both steady.

We can thus approach a reduction by
at least

    (1/√2−o(1))(1−cos t) = (1/√2−o(1)) C²a.

If C>1 exact coincidence occurs before
the endpoint by continuity. If C<1
the smallest approachable distance
is at most (1−C²)a/√2+o(a), using
zero if the two ranges overlap.
The midpoint test proves (7).
This is an asymptotic result. We do
not assert the best angle at each
finite size.

## What if we only keep the plain real part?

Set θ=0 in (6). The steady values
at small counts are close together
because cosine has zero derivative
at zero. This time there is also a
difference between tasks.

For y_j=x_j/a, the mean square is
at most

    V_n=δ min(n,δ).

Indeed (δ−y_j)(min(n,δ)+y_j)≥0
and the linear term averages to zero.
Thus mean (n+y_j)²≤n²+V_n. Write

    G(s)=cos(a√s).

Through the range 0≤s≤(N+√7)²
this function is decreasing and
strictly convex. For positive s the
second derivative has sign given by
sin r−r cos r with r=a√s≤π. This
expression starts at zero and has
positive derivative r sin r inside
the interval. The derivative of G
extends continuously at zero.

Take δ≤√7. Jensen's inequality and
(6) give

    G(n²+V_n) ≤ Re R ≤ cos(an)+t³/6.                           (9)

If n+δ≤N use just cos(an) on the
right by concavity in the angle.
For δ>0 the lower inequality is
strict. Equality would require both
a constant squared speed on all
cells and maximal second moment.
Positive speed then forces y_j=0,
inconsistent with V_n>0.

### Guarantee including the limiting values

Compare n to any larger m. For
n≥4 the gap of the unperturbed
bounds before the cubic allowance
is at least

    G(n²+V_n)−G((n+1)²)
        ≥ a²(2n+1−δ²)/π ≥ 2a²/π.

Indeed integrate sin r≥2r/π between
the two angles in [0,π/2]. The
result exceeds t³/6 as a≤π/32 and
δ≤√7. Thus all such pairs are
separated.

For n≤3 compare with m≤4 using
the stronger upper bound cos(am).
At δ≤5/2 we have

    1+V₁ < 4,       4+V₂ ≤ 9,       9+V₃ < 16.

At δ≤√7 for the prime task we have

    1+V₁ < 4,       4+V₂ < 16,      9+V₃ ≤ 16.

The second comparison skips three
since two and three are both prime.
The possible equalities are safe by
strictness in (9). For m≥5 we only
need cos(5a)+t³/6 < cos(4a), which
follows from the same integral bound
at 4a to 5a. Thus both asserted
guarantees hold at every size.

### Sharpness and precision below the limit

For fixed δ strictly below the relevant
limit put

    d₁=3−V₁,       d₂=5−V₂,       d₃=7−V₃.
    d=min(d₁,d₂,d₃) for count,       d=min(d₁,d₃) for label.

The supremum η_* for additive real
error satisfies

    η_* = a² d/4 + o(a²).                                     (10)

Indeed for each fixed n≤5, (9) and
Taylor expansion against the next
steady count give a gap of at least

    a² (2n+1−V_n)/2 + o(a²)

against any higher count, using a
cubic allowance in (9). For the
label test at n=2 use 12−V₂ instead
of 5−V₂, which gives a coefficient
larger than d before division by two.
At n=4,5 the coefficient 2n+1−V_n
is larger than d₃. At n≥6 the
integral bound already gives a gap
at least 6a²/π−t³/6, more than
needed since d≤3. This proves
sufficiency to first order for the
radius in (10).

For necessity, at a minimizing
n in 1,2,3 use a list of y_j with
mean square V_n+o(1). For δ>0 let
v=min(n,δ) and k=⌊Jv/(v+δ)⌋.
Take k entries δ and J−k entries
−kδ/(J−k). Multiply the whole
list by 1−1/J so all inequalities
have slack. The mean is zero, and
the mean square tends to δv. Use
the interpolation above. At δ=0
simply use steady waves.

The gap to a steady n+1 is therefore
a² d/2+o(a²) by Taylor expansion.
In the label case n=1 or 3, so this
pair has opposite labels. This proves
(10). For any δ above 5/2 use the
same construction at n=2 to get
4+V₂>9. Above √7 use n=3 to get
9+V₃>16. In each case the order of
the readings reverses for large
J. Scaling this smooth perturbation
down toward zero gives an exact
collision by continuity.

### Exact precision at the common test speed

One finite value will help compare
instruments. At δ=1 the plain real
part allows additive error exactly

    η ≤ sin²(a)/2                                             (11)

for either task. At n=1 the smallest
approachable reading is cos²(a), by
the chord bound on cos over [0,2a]
at mean angle a. This is a strict
lower bound because the speed must
stay positive. The next count reaches
cos(2a) in steady motion. Their gap
has infimum sin²(a), approached by
balanced step changes tending to ±1.
For m≥3 use cos(3a)+a³/6 < cos(2a)
as in the integral estimate. For
n≥2 compared with higher counts
that estimate gives a gap at least
4a²/π−a³/6 > sin²(a). This proves
(11), including the endpoint.

For complex R the exact condition at
the same δ is

    η ≤ sin(a/2) cos a.                                       (12)

Indeed at β=a/2, t=a, the chord of
sin(x−β) on [−a,a] has slope
cos β sin a/a strictly below the
derivative cos β at a. From β to
a the derivative is at least cos β.
So the curve is strictly below the
chord on [β,a), and by convexity
also on (−a,β). Thus only balanced
endpoints maximize the mean subject
to zero sum. Apply (3).

## What has to be paid for?

Use J samples and conjugation with
J complex products, J−1 additions
and one scale by 1/J. For a real
projection at π/4 take the difference
of the real and imaginary parts and
scale by 1/√2. One can also project
each product before adding and retain
only the real sum. Neither version
needs a stored frequency mask. The
input and products have unit magnitude.
A running partial sum before division
can have magnitude J.

The model charges for resolution
in the **single reported number**.
An error of 2⁻ᵇ means b bits in that
absolute tolerance. For a complex
reading it is a disk. Component
errors each bounded by 2⁻ᵇ/√2
suffice. With a real projection a
single coordinate suffices. For an
angle use radians. Below the limits
by any fixed fraction the number of
bits required in this convention is
log₂ J+O(1) for each coordinate
in the first two rows, or 2 log₂ J+O(1)
in the third. For complex R this
refers to imposing one common disk
error, without optimizing separate
coordinate tolerances.

For example, on unit waves suppose
each position has error at most ρ
laps and all other errors together
contribute at most e to the mean.
Each arrow moves by at most
2π(N+δ)ρ in complex norm. Expanding
the product difference by changing
one unit factor at a time shows that

    4π(N+δ)ρ + e ≤ η

suffices for the complex report or a
unit real projection. This is only a
sufficient budget. The main theorems
use exact sites and error after the
mean. We do not assign that precision
to every operation individually.

Decoding also takes work. Rounding
the direction in units of a suffices
in the first case. For (8) compare
the result to ordered thresholds
between the intervals. For (9)
one can use bounds on each count,
including the improvements at small
counts, and group those with the same
label if necessary. We assume exact
processing and comparison after the
reported error, including any constants
or angle calculation. A table decoder
can cost order N stored endpoints
and a binary search among ordered
intervals takes order log N comparisons.
A count in 1,…,N itself requires
⌈log₂ N⌉ bits for a fixed length
representation. Use ordinary arithmetic
or another N stored bits for a label
lookup if the count is recovered.
The label by itself has only two
possible values. The lower bounds
here show that even for this label
the proposed measurements demand
high resolution.

For comparison a full [channel bank
as in 411](../411-filter/PLAN.md#a-direct-cost-ledger-for-j-samples)
uses JN complex products at δ=1
with N amplitude comparisons, needing
only constant absolute precision at
each channel. A [425 lamp](../425-doubling/)
keeps one final power with a fixed
tolerance and charges for the other
operations and their precision.
These are direct product counts.
They are not physical timing estimates.

## Finite controls before scoring

Use standard Python and integer or
rational enclosures only. No pilots,
random choices or input files.
Take M=4,7,8,10 in order with N=M²,
J=4N. Use all n in 1,…,N.

### Where do the complex answers meet?

In `limits.csv` use three cases
per size in the following order,

| Case | Measurement | β | η in (3) |
| ---: | --- | ---: | ---: |
| 0 | Complex, exact | π/J | 0 |
| 1 | Direction, angular error π/(2J) | π/(2J) | 0 |
| 2 | Complex, error 1/J | π/J | 1/J |

Use 12 rows. Give M, N, J, case,
largest prime p below N and winning k
from (2) at the first crossing
D(aδ,β)=η. Then give δ at the crossing
rounded **down** in billionths. Require
a strict bracket using this floor and
the next integer in those units. Include
resolution and product counts at the
common speed below.

Check all k at both ends. Require the
winning k at the lower end to beat
all others even if those others use
the upper end. By monotonicity this
identifies the unique maximizer at
the crossing itself. Check k<J/2,
δ<p, p+1 even and in range. Check the
inequality (4) that brackets the zero
at the chosen coarse bound 3π/8 or
π/4. Verify the positivity of the
initial margin and that the upper
tick is inside the coarse bound.

At the lower and upper ticks use
the winning pattern and its negative
on p,p+1. Check mean zero, the step
bounds and that there are no opposite
extremes. For cases 0 and 2, compare
the two means rotated into their
common midpoint coordinates. Check
that the first coordinates agree
and that the second half-difference
(second wave minus first, divided
by two) strictly crosses η from
above. For case 1 separately rotate
each into coordinates centered on
its permitted deflection of β toward
the other. Check the first coordinates
are positive and the second coordinates
cross zero in opposite directions
as predicted. Use these sign changes
and continuity to certify the exact
collision between the ticks. For
equalities in the rotated coordinates
use the conjugate identity and check
agreement of enclosures.

Predict for all four sizes, using
the stored δ floors,

* largest speed budget in case 0,
  followed by 2, then 1,
* in all cases δ strictly between
  .50 and .68 times J^(2/3), and
  J/3 < k < 2J/5,
* in case 0 the budget exceeds
  10 turns per lap, and at M=10
  it exceeds 35.

### How many bits at speed error one?

Use δ=1 throughout the remaining
checks. In every row of `limits.csv`
give the least nonnegative b at which
η=2⁻ᵇ fits each of the following three
tests, in order,

1. (12) on complex R,
2. 2η<L from (8) for the π/4 projection,
3. (11) on plain Re R.

Only the middle value uses a sufficient
bound in place of an exact one. Append
J products here and JN for the raw
bank. Check adjacent bit powers.
At t=a, β=π/J check D agrees with
(12) and only J/2 maximizes. Check
that its steps force an opposed pair.

Check the successive intervals from
(6) with θ=π/4 and the slack in (8).
For the plain real part take the bounds

    cos(an)−a²/2 ≤ Re R ≤ cos(an)+a³/6,

using Taylor with mean-zero increments
for the lower bound and (9) for the
upper. Improve the lower bound at n=1
to cos²(a) and the upper bound at
n<N to cos(an). Check successive
intervals in both real designs are
strictly separated after expanding
each by 2⁻ᵇ for its own b.

Predict at every size

* complex and π/4 budgets use the
  same b or the latter needs one
  more bit,
* the plain real part needs at least
  three more bits than the complex mean.
  For 100 counts expect 7,8,13 bits
  in the order listed above.

A pre-score review caught two errors
in the initial bit predictions, four
extra bits and 8,8,13 respectively.
For J=400, (12) exceeds 1/128 and
is below 1/64. For J=64, (11) lies
between 1/256 and 1/128 while (12)
lies between 1/32 and 1/16, leaving
a gap of three bits. These follow
directly from 3.14<π<22/7 and the
bounds x−x³/6≤sin x≤x and
1−x²/2≤cos x≤1 on these angles.
No pilot results entered the change.

### Read the same test waves as before

In `readings.csv` give 458 rows.
Within each size take shape 0 then
shape 1, each on all counts in
increasing order. Use φ=0. Take the
steady wave for shape 0 and the
[smooth pulse of 421](../421-power/PLAN.md#what-will-the-light-show)
for shape 1,

    u_j = W^(n−1)(W−b)/(1−bW),      W=exp(iaj),     b=1/3.

Here b denotes the pulse constant.
Its phase speed runs from n−1/2 to
n+1. Record M, shape, n, the prime
label (one if prime, zero otherwise),
then these quantities rounded to the
nearest billionth, ties upward,

* Re R, Im R, (Re R−Im R)/√2,
* Im Z in (1),
* the smaller signed distance in
  the proof of (3) at β=π/J.

Check the signed distance clears
the complex budget, the real readings
lie within their respective intervals
and all three decisions are correct
even after the stated errors. Require
|R|≤1, with equality on steady waves.
Where a nominal interval endpoint or
unit magnitude is exact on steady
waves use the algebraic equality
and check enclosure agreement.

Predict for every smooth pulse that
Im Z is strictly negative and the
smaller signed distance exceeds 3/J.
Use the stored values for these tests.

### Two calculation routes

Take π/4 from 4 atan(1/5)−atan(1/239)
in the driver and atan(1/2)+atan(1/3)
in the checker, with the first 128
terms and the next term bounding the
error as in [421](../421-power/PLAN.md#independent-replay).
Use integer square root for √2 or
use sin(π/4). Rounding must enclose
both sides. Keep at least 120 bits of
fractional working precision.

The driver bisects on the integer
billionth grid. For the candidates
in (2) use the shifted sines there.
For the witness use the two component
means of the underlying unshifted
steps and rotate them. For the pulse
put q=exp(ia), C=(1−b²)/(1−b^J).
Use the geometric sum

    Z = C²(1−b^(2J))/(1−b²q) + (b²−2C b^J) conjugate(q).

Indeed the coefficients of the pulse
relative to n are C b^l−b 1_{l=J−1}
by 421. The neighbor product average
on this relative wave is the sum of
their squares times q^l by orthogonality.
Use a fixed list of classroom primes
through 100 as before.

The checker uses the saved tick and
the next integer to bracket each root.
Compute the relative mean from cosines
and sines of the two step angles, then
project for the signed distance. For
the witness use each group of repeated
steps directly in the rotated angles.
On the smooth pulse form all J complex
samples for n=1 by the stated fraction
and average the neighbor products
directly. Multiplying this input by
exp(ia(n−1)j) rotates its mean by
exp(ia(n−1)), so one direct average
per size suffices. Remove products of
two integers at least two from the
list 2,…,100 to obtain prime labels.

Use the Taylor polynomial through
degree 48 in the driver on angles
of magnitude at most two after
symmetry reduction. Enlarge by
|x|⁴⁹/49! for midpoint argument x
and by the radius of its enclosure,
including all rounding. In the checker
reduce angles to the first quadrant.
Use the first 24 and 25 terms of
the alternating series for sine and
cosine at the appropriate endpoints,
or interval arithmetic covering the
argument interval. Use exact values
at multiples of π/2.

Check all headers, order, fields,
controls and forecasts. Require
agreement of both bounds on every
stored rounding and a decision on all
strict tests. Retain misses including
ties on strict forecasts. Mark claims
depending on failed controls, undecided
bounds or disagreements unresolved.
Use all checks by default with extra
output under `--details`. Aim for
seconds to a minute per program
on one CPU.
