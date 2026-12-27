# 433 · What if one side of the ring is dim?

An arrow turns a little faster on
the bright half of a ring and a
little slower on the dim half.
The total turn count stays the
same. Can that change alone make
three turns look exactly like four?

Use the [average step of 428](../428-neighbors/).
The trick now is that multiplying
neighboring arrows gives more weight
to steps between **long** arrows.
We predict a sharp limit on the
resulting error in terms of the
energy in the changing lengths.
Even a perfect reading at arbitrarily
many sites can miss the count.

## One measurement

Use the same counts n=1,…,N and
sites s_j=j/J as in 428, where
N=M², J=4N and M≥4 is an integer.
The wave in laps s is

    u(s)=r(s) exp(2πi(ns+φ+f(s))).

Take any starting angle φ. The real
functions r,f are C¹ of period one,
and r>0. The phase still turns
forward, with

    |f′|≤δ,          n+f′>0.

Set the total power to one. Give
the changing length a separate
budget K≥0,

    ∫ r²=1,          ∫ r′²≤K²,                                 (1)

integrating over one lap. Thus K
bounds the root mean square rate
of length change. In the spatial
energy ∫|u′|²/2 the radial part is
∫r′²/2. The remaining part is
2π²∫r²(n+f′)². This test imposes
no wave equation or time evolution.

Report the one complex number

    R = J⁻¹ Σ_j conjugate(u(s_j)) u(s_{j+1})

with additive error of magnitude at
most e/J. Assume exact sites and
otherwise exact arithmetic. Only
the result of this average is
available to the decoder. We want
certainty for every allowed wave
and error, either for the whole
count or only for the prime label.
One is a nonprime.

## Prediction

Write D(K) for the largest possible
power difference between the brightest
and dimmest halves, taken as a supremum.
The halves each have length 1/2 and
need not be connected. At a tie
split the tied part as necessary.
More precisely take the supremum of

    ∫ σ r²

over r satisfying (1) and over σ
equal to +1 on any measurable half
of the lap and −1 elsewhere. We will
show that **one bright interval
and one dip suffice**.

Hold δ,K,e fixed as J increases.
We predict the following for either
task and all sufficiently large J,

    2πδ D(K) + e < π     gives certainty,
    2πδ D(K) + e > π     allows identical reports.             (2)

This leaves equality open. For
e<π and K>0 the supremum of the
tolerable δ thus tends to

    (π−e)/(2πD(K)).

In particular with exact measurements
every fixed positive budget K gives
a **finite** speed limit. At K=0
the length is constant and [428](../428-neighbors/PLAN.md#why-the-two-thirds-power-appears)
gives growth of order J^(2/3).

### The power difference

We predict D(0)=0 and D(K)=1 at
K≥2π. Between them use a positive
parameter y. Find 0<x<π/2 with

    x tan x = y tanh y.                                       (3)

There is exactly one x by strict
increase from zero to infinity.
On −1/2≤s≤1/2 set

    p(s) = cos(4xs)/cos x                   for |s|≤1/4,
           cosh(4y(1/2−|s|))/cosh y         otherwise.

The values meet at one and (3)
matches the derivatives. Thus p is
periodic, positive and C¹, decreasing
from its peak to its minimum on
0≤s≤1/2. The bright half is the
central interval. Let A and B be
the integrals of p² on the bright
and dim halves, C their combined
derivative energy ∫p′². By integration,

    A = [1/cos² x + tan x/x]/4,
    B = [1/cosh² y + tanh y/y]/4,
    C = 4x²[1/cos² x − tan x/x]
          +4y²[tanh y/y − 1/cosh² y].

Our formula is

    K=√(C/(A+B)),      D(K)=(A−B)/(A+B).                     (4)

Use r=p/√(A+B). Each K in (0,2π)
occurs for just one y.

## Why one dip suffices

First let g be a positive periodic
polygon with no horizontal segments.
For every height v between its
minimum and maximum, write H(v)
for the length on which g exceeds v.
Away from vertex heights let b_i
be the absolute slopes at crossings
of level v. There are at least two.
Adding the lengths per unit height,

    −H′(v)=Σ_i 1/b_i,     ∫ g′²=∫ Σ_i b_i dv.

Form an even polygon g* by making
each set above v an interval of
length H(v) centered at zero. Its
two absolute slopes there both
equal 2/(−H′(v)). By Cauchy's
inequality Σ_i b_i≥4/(−H′(v)).
Thus ∫(g*)′²≤∫g′². The distributions
of lengths, and hence total powers,
are identical.

For any real function w with |w|≤1
and mean zero, its integral on a
set of length H is at most both H
and 1−H. The particular sign σ equal
to +1 on |s|≤1/4 and −1 elsewhere
attains this minimum of the two
bounds on each centered interval.
Write g² as the integral of 2v
over positive v below g. Applying
the set bound first at each v gives

    ∫ w g² ≤ ∫ σ (g*)².                                       (5)

This will also cover w=±f′/δ for
positive δ.

### Compare with the proposed profile

Set τ=1/[8(x²+y²)] and λ=(y²−x²)/(x²+y²).
The function p in (3) satisfies

    τ p″+σ p=λ p

within the two regions. For every
continuous piecewise C¹ periodic
function v with finitely many pieces,

    τ ∫ v′² + λ ∫ v² − ∫ σ v²
           = τ ∫ p² |(v/p)′|² ≥ 0.                           (6)

Expand the right side and integrate
by parts. There are no terms from
the joins since p and p′ match.
Equality requires v proportional to p.

Use (6) on g* in (5), then the
derivative inequality. This gives

    ∫ w g² ≤ τ ∫ g′² + λ ∫ g².

It holds also for positive C¹
functions g by uniform polygonal
approximation with slopes converging
uniformly away from the vertices
to the corresponding values of g′.
Indeed on a uniform partition of
mesh h the slopes differ from g′
by at most its variation over one
cell. Perturb vertex heights by less
than h² if needed to break adjacent
ties. This adds at most 2h to the
slope error and preserves positivity
for small h.

Consequently ∫w r²≤λ+τK² for
the waves of (1). At the K in (4)
the proposed r and w=σ give equality.
This proves (4), and also

    |∫ r² f′| ≤ δ D(K).                                       (7)

### Range of the formula

As y increases, x increases and
τ strictly decreases. Two different
parameters give different normalized
profiles by the bright cosine. For
τ₁>τ₂ let their bright minus dim
powers be D₁,D₂. By strictness
in (6) on the other profile,

    τ₂(K₂²−K₁²) < D₂−D₁ < τ₁(K₂²−K₁²).

Thus K and D both increase strictly.
They are continuous. As y→0 both
go to zero by the formulas for
A,B,C. As y→∞, x→π/2 and
1/cos² x=1+(y tanh y/x)² grows
quadratically in y. The other
terms in 4A,4B are bounded by a
constant times 1+y. In C only
4x²/cos² x grows quadratically.
Hence K→2π and D→1. This proves
the asserted range. At and above
2π the same sequence attains the
supremum in the limit, and (7)
is then immediate from (1).
At K=0 use r=1.

## From power to an angle error

The winding is the integral of the
phase speed n+f′. Weight it by the
power instead and the result is

    Im ∫ conjugate(u) u′ /(2π) = n + ∫ r² f′.

Thus (7) gives the largest possible
bias in this weighted reading. It
can be approached even with continuous
speed by rounding the two jumps of
σ over small intervals, with opposite
signs half a lap apart. Use counts
above δ to retain forward motion.

On the actual finite grid set

    a=2π/J,     W_j=r(s_j)r(s_{j+1}),
    v_j=J[f(s_{j+1})−f(s_j)],
    Z=exp(−ian)R=mean W_j exp(iav_j).

The product W_j lies between the
two endpoint powers. Everywhere on
that cell its difference from r²
is at most the integral of |(r²)′|
over the cell. Over the full lap
this derivative has absolute integral
at most 2K by (1). Therefore, writing
S=mean W_j,

    |S−1| ≤ 2K/J,
    |mean W_j v_j − ∫ r² f′| ≤ 2δK/J.                       (8)

For the sector of angles within
a/2 of the steady direction an the
two signed distances to its boundary
lines are

    mean W_j sin(a(1/2 ± v_j)).

As in [428](../428-neighbors/PLAN.md#read-the-direction-or-force-a-collision),
if both exceed e/J then the nearest
steady direction gives the correct
count, even with the report error.
Using |sin z−z|≤|z|³/6, (7) and
(8), both distances times J are
at least

    L = 2π[1/2−δD(K)−(1/2+δ)2K/J]
        − (2π)³(1/2+δ)³(1+2K/J)/(6J²).                      (9)

This proves the first part of (2).
The same calculation gives limits
π±2π∫r² f′ for these scaled distances
at fixed r,f. No smallness of an
was needed.

### Two waves with a common report

Suppose 2πδD(K)+e>π. Choose a
fixed profile r and a continuous
speed correction f′ of mean zero
with π−2π∫r²f′<e by (7) and the
approximation above. For K≥2π use
a large finite y. For δ=0 or K=0
under this hypothesis take f=0.

Choose an odd prime n above δ.
It and n+1 are in range for all
large J. Such primes exist since
one plus the product of any finite
initial list of primes has a prime
divisor outside the list. Give n
the correction f and n+1 the
correction −f with the same r.
In coordinates rotated to their
midway direction the readings are
complex conjugates. Half the second
imaginary part minus half the first,
times J, equals

    J mean W_j sin(a(1/2−v_j)).

For large J this is strictly below e.
If it is nonnegative, both reports
can meet on the real axis. Otherwise
scale f toward zero. At zero the
expression is positive since S>0,
so it vanishes at some intermediate
scale. This makes the complex means
identical even without errors. This
proves (2) for both tasks.

## Normalize each arrow first?

This changes the measurement. With
exact input sites and r>0 replace
each u_j by u_j/|u_j| **before**
multiplication. The weights W_j
then all equal one. The class of
resulting step angles is exactly
the one in [428](../428-neighbors/),
since r=1 is always allowed. Thus
its J^(2/3) speed scale for the
exact complex mean is restored.
For fixed δ and e<π one can also
just use (9) with K=0. Dividing
the final mean by its length leaves
its direction unchanged and cannot
separate the identical means in
the second part of (2).

This normalization needs individual
samples of adequate quality. As a
separate sufficient check, if every
sample has complex error at most ν
and r≥b>ν, each normalized arrow
changes by at most 2ν/b. Indeed
divide both samples by the true
length and then correct the length
of the perturbed one. Each operation
costs at most ν/b in the comparison.
Changing one unit factor at a time
bounds the error on the resulting
mean by 4ν/b. This bound alone makes
no claim of optimal noise tolerance.

For K<π the energy gives b=1−K/π
for free. Cut the lap at a minimum
and put v=r−min r. On [0,1] with
v zero at both ends one has

    ∫ v′²−π² ∫ v² ≥ 0.

Use the expansion as in (6) with
p=sin(πs), integrating first on
[ε,1−ε]. The endpoint terms
v²p′/p tend to zero since v vanishes
at least linearly. Thus by the
triangle inequality 1≤min r+K/π.
At K≥π no positive lower bound is
available. Take

    r=√(2 sin²(πs)+ε²)/√(1+ε²).

The integral of r² is one and
|r′|≤√2 π |cos(πs)|, while the
sample at zero can be arbitrarily
small. Even a tiny perturbation can
then make that normalization undefined.
The effect of allowing a fallback at
zero and the optimal error **before**
normalization are separate questions.

Both designs use J complex products,
J conjugations, J−1 additions and
one scale for the mean. Normalizing
also takes J lengths and divisions.
Raw input lengths are at most 1+K
by (1), using a site of length at
most one and integrating |r′|. Each
product is thus bounded by (1+K)².
We charge the error e/J at the final
mean in (2), with no implementation
error on the intervening operations.
For fixed positive e this convention
uses log₂ J plus a bounded number
of fractional bits per coordinate.

## Finite tests before scoring

Use standard Python, one CPU, exact
integer or rational enclosures, no
pilots or input files. In order take

    8y = 1,2,4,6,8,10,12,14,16,20,24,32,48,64,96,128.

### profiles.csv

Give 16 rows with integer columns

    y8 x20 K12 D12 speed12 min12 max12

Here y8 is the listed integer 8y.
Use x20 for the floor of 10²⁰x.
Bracket x strictly between this
tick and the next by (3). Check
the initial bracket 0<x<3/2.
For all other columns ending in
12 in both tables use units 10⁻¹²
and round to nearest, ties upward,
except where specified. Require the
enclosures to resolve each rounding
strictly inside its bin.

Give K and D from (4), speed for
1/(2D) at e=0, and the minimum
and maximum of r. Check both expressions
for D, from the power difference
and from λ+τK² by (6), with overlapping
enclosures and the same rounding.
Check strict increase of K and D,
0<K<2π, 0<D<1 and min<1<max.
At K<π check min>1−K/π.

### A finite collision test at δ=1

Let m=J/4. Use the exact profile
of (3)–(4) at its K. Put

    A_J = J⁻¹ Σ_{bright cells} W_j,
    B_J = J⁻¹ Σ_{dim cells} W_j,
    S = A_J+B_J,    H = A_J−B_J,    D_J=H/S.

The bright cells are the first m
and last m. The joins at a quarter
and three quarters of a lap are
sampled sites. Give each bright
cell a speed correction v_j=c
and every other cell −c. For
0≤c<1 the mean correction is zero
and these cell means are attainable
at δ=1 by [428's interpolation](../428-neighbors/PLAN.md#which-step-lists-are-possible),
with forward speed at counts 3 and 4.

Take count 3 with those corrections
and count 4 with their negatives.
At c=1, understood by a limit,
the scaled signed half difference
of the two imaginary parts in
midpoint coordinates is

    U = J [ S sin(a/2) cos a − H cos(a/2) sin a ].             (10)

Indeed Z=S cos(ac)+iH sin(ac) at
the smaller count. Thus for e>U
there is a collision at some c<1.
First choose c<1 close enough to
one to retain the strict inequality,
then use the argument after (9).
If U<0 there is even a common
exact complex mean.

### limits.csv

Within each y take M=4,7,10,16 in
order. Give 64 rows of integers

    y8 M J bright12 dim12 bias12 lower12 upper12 norm12 exact noisy

Give A_J,B_J,D_J in the three
columns starting with bright.
Give lower and upper for L from
(9) and U from (10), rounding L
down and U up. In norm give the
exact normalized-arrow threshold
on the scale e, J sin(a/2) cos a
from [428](../428-neighbors/PLAN.md#exact-precision-at-the-common-test-speed).
Include the factor J. Here use
δ=1 throughout.

In exact and noisy give the results
for the **raw** mean with e=0 and
1 respectively. Use 1 if the saved
lower value in original units
exceeds e, −1 if the saved upper
value is strictly below e, and 0
otherwise. Here 0 denotes a gap
between the bounds. Never infer
failure from (9) alone.

Check both inequalities of (8)
strictly at c=1 by using S and
|H−D| for the second comparison.
This latter comparison follows
also directly by integrating the
piecewise constant ±1 over each
cell against r². Require A_J>B_J>0
and L<U. Verify that the normalized
threshold exceeds 1 and that (9)
at K=0 likewise exceeds 1 for all
four sizes. For the mirrored pair
check the rotation signs and agreement
of real parts by identities. Require
strict positivity at c=0.

### Forecasts

Use the saved integers for all
these predictions.

* The first profile whose limiting
  speed budget drops below 1 has
  y=5/4. At y=16 the minimum length
  lies strictly between 0 and 10⁻⁶.
* For J≥400 the raw decision at e=0
  is 1 through y=1. At e=1 it is 1
  through y=3/4. At every size
  predict −1 for e=0 from y=5/4 up
  and for e=1 from y=1 up.
* Predict D_J<D through y=2, then
  D_J>D for y≥5/2 at every size.
  Thus the finite grid can underestimate
  or overestimate the power difference.
* At each y predict the gap between
  the two bounds is strictly smaller
  at each successive size.

### Independent calculations

Use outward enclosures with at least
160 fractional bits of working precision.
Use integer square roots bounding
both sides. For π use [428's two
arctangent routes](../428-neighbors/PLAN.md#two-calculation-routes)
with 128 terms and the next-term
bound. Both programs may refine
the x bracket further.

* In the driver bisect for x using
  x tan x−y tanh y. For circular
  functions at arguments of absolute
  value at most three use Taylor
  through degree 96, enlarging by
  |z|⁹⁷/97! at argument z. Use the
  exponential at nonnegative arguments
  through 32 by Taylor through degree
  192 and twice the next term for the
  tail since the later ratios are below
  1/2. Obtain hyperbolic functions
  by the exponential and reciprocal.
  Use the displayed formulas for
  A,B,C. For the bright sum use

      A_J=[m cos(x/m)+sin(2x)/(2 sin(x/m))]
                  /[J cos² x (A+B)].

  Indeed twice the sum of the m
  successive cosine products on a
  quarter equals m cos(x/m) plus
  the sum of cos((2i+1)x/m) for
  i=0,…,m−1. Multiply by 2 sin(x/m)
  to telescope this last sum. For
  B_J use the same formula with y
  and the hyperbolic functions.
  Compute (10) as displayed.
* In the checker verify the two saved
  tick endpoints using x sin x cosh y
  minus y sinh y cos x. Use 32 and
  33 terms of the alternating series
  for sine and cosine at arguments
  of magnitude at most two. For
  hyperbolic functions use their
  nonnegative series at arguments
  reduced by halving to at most one,
  with the first 32 terms and twice
  the next term as tail bound. Double
  back by addition formulas. Evaluate
  A,B using the integrals before
  division by the squared lengths,
  e.g. A cos² x=1/4+sin(2x)/(8x),
  with double angles by identities.
  Compute C by integration by parts
  as 16(x²A−y²B). Form every successive
  product on each quarter directly.
  Use the mirrored pair in coordinates
  rotated to the midpoint. The second
  imaginary part at c=1 equals
  A_J sin(−a/2)+B_J sin(3a/2).

When using a midpoint argument in
place of an interval include its
uncertainty, for example by the unit
derivative bound on circular functions.
Apply the stated rounding once to
each quantity separately.

Check all headers, order, rows, controls
and predictions by default, with extra
reporting under `--details` in the
checker. Preserve all misses including
ties on strict forecasts. Leave any
conclusion depending on unresolved
rounding, failed controls or disagreement
unresolved. Aim for seconds to a minute
per calculation.
