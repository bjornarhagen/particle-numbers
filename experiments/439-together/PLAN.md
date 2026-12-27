# 439 · Can we trust the bright part of the ring?

The raw average in [433](../433-amplitudes/)
can miss a turn on the dim half of
a wave. Making the arrows the same
length protects against that bias
but introduces a new problem. Three
almost dark arrows can let tiny
errors spoil the answer in [436](../436-noisy/).

What if we keep **both** averages
on the very same readings?

We predict that three dim neighbors
can still hide a turn. Yet with all
the original samples we can allow
almost a third of the ring to be
dark. The useful report will be a
single number from a stretch of
sufficiently bright arrows.

## What we compare

Use [436's setting](../436-noisy/PLAN.md#what-we-measure)
with speed allowance δ=1 throughout.
On one frozen wave sample J=4M²
sites s_j=j/J for integer M≥10.
The true number of turns n is an
integer from 1 through M². Write

    u(s)=r(s) exp(2πi(ns+φ+f(s))),
    ∫r²=1,    ∫r′²≤K²,    r>0,    |f′|≤1,    n+f′>0.

Here r,f are real C¹ of period one,
the integrals cover one lap, φ is
arbitrary and K≥0. The readings are

    v_j=u(s_j)+d_j,       |d_j|≤ν.

Use arbitrary complex errors, even
ones chosen jointly across sites.
Share each v_j between all uses
of this sample. Keep exact sites
and subsequent operations.

* For the **two means**, allow any
  rule based only on R(v),R(w) with

      R(x) = J⁻¹ Σ_j conjugate(x_j) x_{j+1},
      w_j = v_j/|v_j|  when v_j≠0.

  Use cyclic indexing and any unit
  fallback when v_j=0.
* For **all samples**, allow any
  rule based on the list v. We will
  give an explicit rule.

The goal is certainty for every
allowed wave and error, either for
the whole count or just for its
prime label, taking one as a nonprime.
Every failure below uses counts
three and four with no zero readings.

## Predictions

For the two means keep 436's scales

    K_c=π/(1−2/J),   B=max(0,1−K/K_c),
    F=min(B,(B²/J)^(1/3)).

We predict for every J and K above,

    ν≤F/1000             permits certainty,
    ν≥200F, ν>0          permits identical pairs of reports.    (1)

For all samples put

    D=⌈J/3⌉,        L*=1−(D−2)/J,        K*=π/L*,
    G=max(0,1−K/K*),        P=G(G+1/J).

We predict

    ν≤P/32               permits certainty,
    ν≥64P, ν>0           permits identical lists of readings.   (2)

These are sharp orders up to fixed
factors. In particular each cutoff,
K_c or K*, gives the **exact** first
length budget at which no positive
error is universally safe. At 400
sites K_c=200π/199 but K*=100π/67.
For large J these cutoffs approach
π and 3π/2 respectively.

## Reading one bright stretch

First suppose G>0 and ν≤P/32.
Use turns as angle units in this
section. Set T=G/4.

1. Keep sites with measured length
   at least T. Take the longest
   consecutive run, allowing a run
   across the cyclic join. In a tie
   take the smallest starting index.
2. Add the principal changes of angle
   from site to site **within** this
   run, each in (−1/2,1/2]. If all
   sites qualify, start at zero and
   include the return step too.
3. Divide this sum by the length l
   of the observed arc in laps, the
   number of steps used divided by J.
   Round to the nearest integer.

### How many steps are missing?

At each discarded site r<T+ν<G/3.
If any such sites exist, cut the
ring at all of them. Let h be the
largest interval in grid cells.
As in [436, (4)](../436-noisy/PLAN.md#at-most-two-exceptional-sites),
the sine inequality on each interval
applied to (r−G/3)₊ gives

    1=‖r‖₂ ≤ G/3+(h/J) K/π.

In particular K>0, hence 0<G<1.
Using L*>2/3,

    h/J ≥ L* (1−G/3)/(1−G) > L* + 4G/9.

This arc contains h−1 consecutive
bright sites. We can use h−2 steps.
Put d=1−l=(J−h+2)/J for the
unobserved length. Then

    d < D/J − 4G/9.

In particular Jd≤D−1 by integrality.
Thus 1−3d≥1/J. Also 3D≤J+2 gives
1−3d≥4G/3−2/J. Taking three quarters
of the first bound and one quarter
of the second gives

    1−3d ≥ (G+1/J)/4.                                        (3)

This also holds when d=0. The term
1/J matters arbitrarily near K*.

### Why the observed angles suffice

At a retained site the angle error
in turns has magnitude at most
ν/(4T). Indeed the distance from
the measured point to the true
ray is at most ν<T. Thus the angle
is acute or zero, with sine of its
magnitude at most ν/T. Use concavity
of sine on a quarter turn.

True forward changes per step are
at most 1/4+1/J. With both endpoint
errors added in magnitude we have

    1/4+1/J + ν/(2T) ≤ 1/4+1/J+(G+1/J)/16 < 1/2.

The principal changes therefore
recover the actual changes plus
the differences of site errors.
Only the two end errors can remain
in their sum. The speed correction
f′ integrated over the observed
arc equals its negative integral
over the missing arc. Its size is
at most d. Thus the measured sum
differs from nl by at most

    d+ν/(2T) ≤ d+(G+1/J)/16 < (1−d)/2

by (3). This proves the rounding
rule. When G=0 the sufficient claim
in (2) uses only ν=0. In this case
use every site, giving the exact
count by summing principal changes.

## Identical original readings

For G>1/8 the condition ν≥64P
implies ν>1. Use steady counts
with r=1 and take a common positive
reading smaller than ν−1 at every
site. Now suppose 0≤G≤1/8.

### Hide one turn between two sites

Take d=D/J. In the gap [0,d]
the two waves must turn at rates
differing by at most three. A gap
of d≥1/3 suffices for a full turn
of difference. First consider angles
in turns

    3.5s − A(s)/2,        3.5s + A(s)/2,
    A(s)=min(s/d,1),        0≤s≤1.                             (4)

These have counts three and four.
Within the gap the rates are
3.5∓1/(2d), within one of the
respective counts. Elsewhere both
rates are 3.5. Outside the gap,
including its endpoints, the two
angles agree modulo one. We will
smooth the corners below.

Choose a short flat dip as in
[436, (7)](../436-noisy/PLAN.md#one-flat-dip).
Write

    W=L*/(1−G),   p=(W−L*)/2,   b=1/J+p.

Since 2/3<L*≤2/3+2/J and G≤1/8,
we have W<1 and 0≤p≤G/2.
Use V=0 on [b,d−b] and a sine
arch of length W on the rest.
Precisely, let x be distance along
this remaining arc from d−b. Put

    V=√(2/W) sin(πx/W),      r=√(ε²+V²)/√(1+ε²)              (5)

with ε>0, using the same r formula
where V=0. Indeed d−2b=1−W.
The joins give a positive C¹ length
since V² has matching derivatives.
We have ∫r²=1 and
‖r′‖₂≤π/W≤K. At G=0 the flat
dip contains exactly D−1 sites,
from 1/J through (D−1)/J. Its
length is just (D−2)/J. The two
extra cells reaching the bright
endpoints explain K*.

### Why a small extra cost is enough

For an interior site of the gap
let y=min(s,d−s)≥1/J. The sine
arch has slope magnitude bounded
by √(2/W)π/W<9. Therefore

    r≤ε+9(b−y)₊.

The two points in (4) with length
r have half separation r sin(πy/d).
This is bounded by

    ε+10y·9(b−y)₊ ≤ ε+45G(1/J+G/2),                          (6)

using π/d<10. Within the small
part of the arch sampled inside
the gap, both the length and the
angle difference are small. Their
product gives the quadratic scale
when G≫1/J.

Choose ε=min(1,ν/8) and extend
A by A(s+1)=A(s)+1. Replace A
by its moving average over a
centered interval of radius ε/20.
This gives C¹ angles with unchanged
counts. The new derivative of A
is a difference quotient between
zero and 1/d, so both speeds remain
admissible, even when d=1/3 exactly.
Subtracting the steady terms yields
periodic C¹ corrections.

The change of A is at most 3ε/20.
With r≤2 the complex displacement
of each true arrow is at most
6πε/20<ε. The new half separation
at every site is at most 2ε+45P.
Under the second hypothesis of (2)
this is strictly below ν. Thus
the midpoint of each pair gives
an allowed common reading. If a
midpoint vanishes, move it slightly
to a nonzero point using the strict
slack. This proves (2), including
arbitrarily small positive errors
at G=0.

## Why keeping both averages can fail

The lower guarantee of (1) follows
from [436, (2)](../436-noisy/PLAN.md#predictions)
using just the normalized average.
For the collision, two effects must
work on the **same** samples.

* Change speed on the bright half
  to bring the raw means together.
  This has little effect on the
  normalized means since we slow
  down by the same amount elsewhere.
* Turn a few short arrows to bring
  the normalized means together.
  They carry little weight in the
  raw average.

We show the two adjustments can
be balanced exactly. The bright
stretch rule still works at K=K_c
for small positive error. It uses
the order of the bright sites and
the length of the unobserved arc.
Both data are lost on averaging.

### Two lists of rotations

Work now in radians. Put a=2π/J.
At each site rotate the true arrow
by zβ_j on three and −zβ_j on four,
where 0≤z≤1. This costs at most
r(s_j) min(2,|β_j|) in absolute
sample error. Put

    x_j=z(β_{j+1}−β_j).

Use one of the following lists.
Unspecified β_j are zero. All site
indices can be read modulo J.

* For a **triple**, take
  (β₀,β₁,β₂)=(π/2,π,3π/2).
  At z=1 the four incident cells
  all have sin x_j=1.
* For **groups** take m≥5,
  3m<J and u=(5/m)^(1/3).
  Starting at site −⌊3m/2⌋
  repeat 0,u,−u a total of m times.
  Each group gives three changes
  zu,−2zu,zu.

At z=1 both lists give

    Σ sin x_j > 3.8.                                         (7)

For groups this sum equals
2m sin u (1−cos u). Use u≤1,
sin u≥5u/6, 1−cos u≥11u²/24 and
mu³=5.

### A constant length suffices at small K

For K<.995π we have B>1/200,
JB>2, F=(B²/J)^(1/3). Use steady
speeds, r=1, groups with m=⌊J/6⌋.
The errors cost at most
u≤(60/J)^(1/3)<200F.
Both means now give the same answer
on each wave. In coordinates rotated
to 3.5a the two waves' sums are
complex conjugates. At z=0 the
imaginary part on three is negative.
At z=1 it is at least

    3.8 cos(a/2) − J sin(a/2) > 0

by (7). Continuity gives the desired
identical reports at some z.

### A deep dip for K≥.995π

In each case below put

    h=c₀+√(ε²+V²),    H=‖h‖₂,    r=h/H,

with a unit-power sine arch V
as in (5), length W, centered at
the peak s=s₀, zero off its arc.
The bright half |s−s₀|≤1/4 uses
circular distance. Its edges lie
at sampled sites. We take the
bright cells to be the J/2 steps
on this half.

* For .995π≤K<π put
  g=1−K/π, W=1, s₀=1/2,
  c₀=4g and ε=B. Then
  2/J<B≤.01. Use groups with
  m=max(5,⌊BJ/6⌋).
* For K≥π put W=1−2/J,
  s₀=1/2+1/J and c₀=4B in either
  case. Use ε=B if B>0. If B=0 use
  ε=min(.005,ν/2). Use the triple
  on the three sites in [0,2/J].

In both cases W≥.995, c₀≤.02
and ε≤.01. Thus H≤1.03 by the
triangle inequality. As in [436](../436-noisy/PLAN.md#one-flat-dip),
∫V>1/2 gives H≥1+c₀/2 and hence

    ‖r′‖₂≤π/(WH)≤K.

Indeed c₀=4g or 4B uses
1+2x≥1/(1−x) for 0≤x≤1/2.
The positive lengths are C¹.

For groups every site on an affected
cell is at distance at most ⌈3m/2⌉/J
from zero. This is at most 8/J≤.02
if m=5 and at most 2m/J≤B/3 otherwise.
All such cells are dim. From
√2 sin(πs)≤4.5s for s≥0 we get

    r(s_j)≤4g+B+9m/J≤28B

using BJ>2 when m=5. Also
r(s_j)≤.02+.01+4.5·.02=.12.
Since m≥BJ/12 the sample errors
are bounded by 28Bu≤28·60^(1/3) F
which is below 200F.

For the triple all four affected
cells are dim. The rotations on
the plateau cost at most 10B≤200F
for B>0 since JB≤2, and at most
2ε≤ν at B=0. The three lengths
are at most .025. One site farther
out on either side they are still
below .12 using the slope bound
9 for V and J≥400.

Consequently, in both cases, writing
W_j=r(s_j)r(s_{j+1}), we have

    W_j≤.015 on all affected cells,
    number of affected cells ≤.04J.                            (8)

### Control the raw weights

Write σ_j=1 on bright cells and −1
on dim cells, with σ(s) defined the
same way between cell boundaries.
For

    S=mean W_j,     E=mean σ_j W_j

we have

    .984<S<1.016,           E>.58.                            (9)

Indeed (8) of [433](../433-amplitudes/PLAN.md#from-power-to-an-angle-error)
or its cellwise argument bounds
|S−1| and |E−∫σr²| by 2K_c/J<.016.
Here the actual derivative norm is
at most K_c even at larger K.

The constant terms of h² cancel
in the signed integral. The term
2c₀√(ε²+V²) has nonnegative signed
integral, since it is largest on
the bright half. Integrating the
squared cosine about the peak gives

    ∫σ V² = 1/W − 1 + (2/π) sin(π/(2W)) > .635.

For example π/(2W) is within .01
of π/2. Thus ∫σr²>.635/1.03²,
giving (9).

We also need a cancellation estimate
for the affected cells, uniform in z.
Write

    I=Σ W_j sin x_j,       C=Σ W_j (1−cos x_j).

Then

    |I|<.16,           0≤C≤2·.015·.04J.                       (10)

For the triple this follows directly.
For groups, sum W_j x_j by parts.
The weights on these cells decrease
to a minimum then increase, by
symmetry of r about zero and
monotonicity on either side.
At a site with β_j nonzero both
incident cells are in this segment.
Thus

    |Σ W_j x_j| = |z Σ β_j (W_{j−1}−W_j)| ≤ 2·.015 u.

Replacing x_j by its sine costs
at most .015·10mu³/6 by the three
changes in each group. This proves
(10). A bound adding absolute
values of all the linear changes
would grow with m.

### Match two reports with the same waves

Choose a speed adjustment 0≤c≤.98.
For counts three and four respectively
give cell j mean speed

    3+σ_j c,            4−σ_j c.

Half the cells are bright. Thus
these prescriptions have the right
total and admit continuous speeds
within the budgets by [428](../428-neighbors/PLAN.md#which-step-lists-are-possible).
Use the same rotations as above
on the two resulting sampled waves.

Multiply each mean by J and rotate
to the midpoint direction 3.5a.
For each instrument the two answers
are conjugates since the changes
in the steps have opposite signs
and the products of lengths agree.
We must make the two imaginary
parts on three vanish simultaneously.

The raw imaginary part is

    A(c,z)=Σ W_j sin(a(σ_j c−1/2)+x_j).

Put d₀=a(c+1/2). All affected
cells are dim, so

    A(c,z)=A(c,0)+I cos d₀+C sin d₀,
    A(c,0)=J[E cos(a/2) sin(ac) − S sin(a/2) cos(ac)].

Since 0<d₀<.024, every cosine here
exceeds .999 and sin x≥.999x on
[0,.024]. Equations (9)–(10) give

    A(0,0)<−3,
    A(.98,0) ≥ 2π[.58·.999²·.98−1.016/2] > .36,
    |A(c,z)−A(c,0)| ≤ .16 + 1.5a C < .18.

Also ∂A(c,0)/∂c≥2π·.58·.999²>3.6.
The correction to this derivative
has size at most a(.16+C)<.02.
So for every z there is a unique
c(z) inside (0,.98) solving A=0.
It depends continuously on z by
strict increase and continuity.

For the normalized imaginary part
the same formulas hold with each
W_j replaced by one. The result
along this curve is

    −J sin(a/2) cos(ac)
        + cos d₀ Σ sin x_j + sin d₀ Σ (1−cos x_j).

At z=0 it is negative. At z=1 it
is at least −π+.999·3.8>0 by (7).
Thus at some intermediate z it is
zero while the raw values still
match. This proves (1). Only the
finite lists of cell means and
rotations enter the continuity
argument. Smooth interpolation of
the chosen cell means is needed
only at the solution.

## What extra work is needed?

For two averages we may form J
raw products, then divide them by
the products of the two lengths
where positive. At edges touching
zeros use the fallback directions
in the normalized products. Both
averages together use O(J) work,
J input samples and two complex
output numbers.

The bright stretch rule uses J
length checks and at most two
passes through the cyclic pattern
to find the longest run. It uses
at most J principal angle differences,
one sum and one rescaling. One
real output suffices before rounding,
including the length calculation
inside the instrument. An additional
error of 1/64 in that output is
safe if G≥1/4. Indeed (3) and the
last estimate of the rounding proof
give a count margin of at least
(G+1/J)/16 when G>0. For fixed
K<3π/2, constant output precision
suffices for all large J. We make
no estimate of the implementation
error in individual angle operations.

## Finite checks before scoring

Use standard Python, one CPU, exact
integer or rational enclosures and
no input tables or pilots. In both
tables use J=400,576,1024,1600,2304,4096
in this order. This includes the
case where three divides J and a
case with two cells of slack in
3D−J. Use integer fields throughout.

### means.csv

At each size take K=K_c and use
the triple with ε=10^(−b) for b=3,9
in order. Here c₀=0 and H²=1+ε².
Require 2ε<P/32 with P evaluated
at this K. Thus the original
readings always allow the count at
that error allowance, even though
their two means can agree.

Give 12 rows with columns

    J b S18 E18 c018 z64 c18

Give S and E of (9) rounded to
nearest in units of 10⁻¹⁸, requiring
strict resolution inside each bin.
Verify positivity of all lengths,
the two bounds in (8), both strict
tests (9) and equality of the two
outer weights W_{−1},W₂ as well
as the two inner weights W₀,W₁
by the arch symmetry.

We bracket a z solving both
equations. No unique angle is assumed.
For given z write the raw and
normalized imaginary parts respectively
as

    A(c,z)=X sin(ac)+Y cos(ac),
    U(c,z)=X′ sin(ac)+Y′ cos(ac).

The primes here name the second
instrument. The argument after
(10) gives X>0 and Y<0. At c(z)
we have tan(ac(z))=−Y/X, so the
normalized sign there is the sign of

    X Y′−Y X′.                                                (11)

Use bisection starting at z=0 and
one. Require (11) strictly negative
on the left and positive on the
right at every stage. After 64
halvings give the left endpoint
z_L in units of 2⁻⁶⁴. Give c(0)
and c(z_L) in c018 and c18, rounded
down in units of 10⁻¹⁸. Require
their roots strictly between that
tick and the next, by the signs of A.

At any simultaneous solution inside
this z interval, the corresponding
speed adjustment lies strictly
between ticks c18−1 and c18+2.
Indeed ∂A/∂z has magnitude at most
.015·3π by (8), since the three
π/2 and one −3π/2 increments are
scaled by z. The lower bound on
∂A/∂c above gives |dc/dz|<.05.

We predict on all twelve rows
that z lies strictly between .72
and .75, c between .77 and .79,
and c<c(0). For each b we predict
strict increase of both c and z
with J. Test using the full brackets.

### arcs.csv

For each J use k=0,…,6 in order.
Take K/K* from the following list,

    0,  K_c/K*,  7/8,  1−1/J,  1−1/J²,  1,  1+1/J.

Give 42 rows with fields

    J k D kn kd safe24 lost peak half24 opposite

Use kn/kd for **K/π** reduced, with
positive denominator. Give P/32
rounded down in units of 10⁻²⁴.
Give lost for the largest number of
missing cells allowed by the following
test at the exact sufficient radius.
Require (3) for that number when G>0.

* Take lost=0 if G=0 or K=0.
* Otherwise put ν=P/32 and T=G/4.
  With any discarded sites we have
  1<T+ν+(h/J)K/π. This uses the
  strict threshold at every discarded
  site and finiteness of the grid
  in the earlier cut argument. Use
  lost=J−h+2 for the smallest integer
  h with 1≤h≤J giving this strict
  inequality. Use zero if none exists.

For k=0,1 put peak=−1, half24=0,
opposite=0. At k≥2 test the full
sample collision with (4)–(5), using
ε=2⁻⁶⁰ and the smoothing radius
η=ε/20. Take ν=max(64P,8ε).
We use the same construction with
this small fixed ε for all these
tests, since ε≤min(1,ν/8) suffices.
Require b≤d/2 and check W≥2/3,
π/W≤K and η<1/J.

For each site compute half the
separation of the **smoothed** pair.
Writing A_η for the moving average,
it equals r(s_j) sin(π A_η(s_j)).
Give the maximum rounded upward
in units of 10⁻²⁴ in half24 and
its smallest attaining index in
peak. Require strict resolution of
the rounding and of all comparisons
with the maximum except ties from
the symmetry j↔D−j on [0,D].
Check (6) with the smoothing
allowance by requiring the maximum
to be at most 2ε+45P.

Give opposite for the number of
indices at which the common midpoint
vanishes. At any such index one
can move the midpoint to the real
point ε/8 instead. Require the
maximum plus ε/8 strictly below ν,
so both waves permit the identical
nonzero list.

We predict all these patterns.

* At k=1 the lost bound is strictly
  below J/10. At k=3,4 it equals D−1.
* With k≥2 there is exactly one
  opposite site. In fact J is 0
  or 4 modulo 12, so D is even.
  At k=3,4 predict peak=1. At
  k=5,6 predict peak=D/2.
* The measured maximum divided by
  P lies strictly between 2 and 4
  at k=2, 11 and 14 at k=3, and
  24 and 27 at k=4. Use the whole
  tick enclosure. These ratios
  concern this construction alone.

### Two independent routes

Use exact fractions for site positions,
budgets divided by π, threshold
counts and smoothing. Enclose all
other arithmetic outward with at
least 240 fractional bits. Use
[428's two arctangent routes](../428-neighbors/PLAN.md#two-calculation-routes)
with 128 terms and the next term
bound. Enclose every square root
by integer square comparisons. Use
the circular bounds in [436](../436-noisy/PLAN.md#two-calculation-routes)
with the same division of methods.
For speed one may use midpoint
arguments plus a radius using the
unit derivative bound, or exact
angle symmetries.

* The driver takes direct sines
  on the supporting arc, then forms
  every neighbor product for S,E.
  For the raw pair take

      X=J E cos(a/2)−I sin(a/2)+C cos(a/2),
      Y=−J S sin(a/2)+I cos(a/2)+C sin(a/2).

  Use the normalized substitutions
  for the other pair. Compute I,C
  from the four rotations, bisect
  by (11), then bisect for both c
  ticks. Require X>0>Y and A(.98,z)>0
  at every z used. For lost use
  the exact floor for the h cutoff.
  At sample sites compute A_η by
  noting only indices 0 and D can
  change. Integration of the two
  linear pieces gives η/(4d) at
  zero and 1−η/(4d) at D.
* The checker uses the power
  1+cos(2πx/W) divided by W,
  where x is signed distance from
  the peak inside the arch.
  Sum bright and dim weights
  separately, using reflection to
  check the sums. For the means use
  the addition formula on each edge
  in midpoint coordinates. With
  ψ=x_j−a/2 each edge contributes
  W_j σ_j cos ψ to X and W_j sin ψ
  to Y. The normalized weights are
  one. Group unaltered edges and
  check conjugacy on the four changed
  edges by reversing the angles.
  Repeat the 64 sign decisions by
  checking the corresponding dyadic
  endpoints using Y′−X′ Y/X, with
  X>0>Y and positive A at .98.
  Verify both adjacent ticks of
  each c root. For lost enumerate
  the h choices. For A_η split
  each smoothing interval at each
  corner and use the trapezoid
  formula on its linear parts.
  Use r²[1−cos(2π A_η)]/2 for
  the squared half separation to
  check peak and half24.

Check both tables including headers,
order, all controls and all forecasts
by default. Give extra reporting
under `--details` in the checker.
Keep all misses including ties on
strict predictions. Leave claims
depending on unresolved rounding,
failed controls or disagreements
unresolved. Aim for seconds to a
minute on one CPU.
