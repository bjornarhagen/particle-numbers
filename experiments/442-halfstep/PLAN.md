# 442 · Why does half a turn matter?

On a 400-site ring, suppose two
neighboring arrows are bright
enough to read very accurately.
Can those two arrows alone tell
three turns from four?

With a speed error below half a
turn per lap, yes. The possible
angle changes in that cell are
disjoint. At **exactly half**,
both waves can turn at speed 3.5
there. They could even keep that
speed on half the ring.

We predict a sharp change in how
dim a wave can get before arbitrarily
small sample errors defeat **every**
decision rule. We will also bound
the required accuracy as the speed
allowance approaches half from below.

## Model and predictions

Keep the original samples from
[439](../439-together/PLAN.md#what-we-compare)
and change the bound on speed.
Use J=4M² sites s_j=j/J with
integer M≥10. The true count n
is an integer from 1 through M².
Observe all J complex readings
on one frozen wave,

    v_j=u(s_j)+d_j,         |d_j|≤ν,
    u(s)=r(s) exp(2πi(ns+φ+f(s))),
    ∫r²=1,   ∫r′²≤K²,    r>0,    |f′|≤δ,   0≤δ≤1/2.

Here K≥0, r and f are real C¹ of
period one, φ is arbitrary, and
the integrals cover one lap. The
turning stays forward automatically.
The sample errors are arbitrary,
including joint choices across
sites. Assume exact positions and
processing. We ask for certainty
on every allowed input. The task
is either to give n or to decide
whether n is prime. One is a
nonprime.

Write t₊=max(0,t). Use the scales

    χ=1−2δ,                L=1/2+2/J,
    A=(1−2K/(πJ))₊,        B=(1−LK/π)₊,
    U=χ A/√(1+K),          V=B(B+1/J),          R=max(U,V).

For both tasks we predict

    ν≤R/128              permits certainty,
    ν≥64R, ν>0           permits identical readings.           (1)

The bounds have universal constants.
We make no claim that these particular
constants are optimal. All failure
examples use three and four turns.
Thus at every fixed J the first
K with no positive universal error
allowance is

| Speed allowance | First such K | At 400 sites |
| --- | --- | --- |
| 0≤δ<1/2 | πJ/2 | 200π |
| δ=1/2 | π/L | 200π/101 |

The two cutoffs differ by a factor
of **101** at that size. At zero
sample error both tasks still work
for all K. In that case every site
has a direction and the true change
across a cell lies strictly between
zero and half a turn. Add the
principal changes around the ring
to get the count exactly.

### Why the allowance does not fall all at once

At fixed K and J the scale R is
continuous in δ. If π/L≤K<πJ/2
it tends to zero in proportion to
χ. Below π/L the other term V
remains positive. Near the lower
cutoff the transition between the
two estimates is at

    χ=B(B+1/J) √(1+K)/A.

This compares the two powers in
(1). It does not specify an exact
change of optimal rule.

## A long stretch works even at half

Measure angles in turns. Write
dist(t,ℤ) for distance to the
nearest integer. At a nonzero
sample with |v_j|>ν the angular
error has magnitude at most
ν/(4|v_j|). Indeed the distance
from v_j to the true ray is at most
ν, so the angle is acute or zero.
Use concavity of sine on a quarter
turn as in [439](../439-together/PLAN.md#why-the-observed-angles-suffice).

Suppose B>0 and ν≤V/128. Keep
sites with |v_j|≥T=B/4. Take the
longest consecutive run on the
ring, breaking ties by the smallest
starting index. If every site
qualifies, include the return step.
Use the sum of the principal angle
changes along the run, each in
(−1/2,1/2], divided by the fraction
of the lap covered.

If any sites were discarded their
true lengths are below T+ν<B/3.
Cut the ring at those sites and
let h be the longest resulting
interval in cells. The [sine bound
of 436](../436-noisy/PLAN.md#at-most-two-exceptional-sites)
applied to (r−B/3)₊ on these
intervals gives

    1≤B/3+(h/J)K/π,        h/J≥L(1−B/3)/(1−B)>L+B/3.

Indeed the first inequality forces
K>0 and B<1 here. This interval
contains h−1 bright sites giving
h−2 measured steps. The unobserved
fraction d=(J−h+2)/J is below
1/2−B/3, and at most 1/2−1/J
by integrality. Hence

    1−2d ≥ B/3+1/J.                                          (2)

This also holds for d=0. The two
end errors total at most ν/(2T)
≤(B+1/J)/64. Even adding this to
1/4+1/(2J), the largest true
change, gives less than half a
turn. Thus we unwrap each step
correctly. On summing, interior
angle errors cancel. The integrated
speed correction has magnitude at
most δd since its full-lap integral
is zero. The sum therefore differs
from n(1−d) by at most

    d/2+(B+1/J)/64 < (1−d)/2

by (2). Round after division to
obtain n.

## Many pairs of readings below half

Now suppose χ>0, A>0 and ν≤U/128.
There may be no long bright run.
We give a rule comparing pairs of
arrows. For a measured direction y_j
in turns, assign uncertainty

    e_j=1/2           if |v_j|≤ν,
    e_j=ν/(2|v_j|)    otherwise.

Use y_j=0 if v_j=0. The uncertainty
covers the actual angular error
modulo one by the preceding bound.
We also have r(s_j) e_j≤ν in both
cases since r(s_j)≤|v_j|+ν.

For every pair of distinct sites take
t to be their signed separation in
laps in (−1/2,1/2]. Accept a candidate
integer n′ in range only if for every
pair i,j, with t from i to j,

    dist(y_j−y_i−n′ t,ℤ) ≤ δ|t|+e_i+e_j.                     (3)

The true n passes by integrating f′
along the short interval. We show
no other candidate can pass.

### What a tie would force

If n and n′ both pass put k=|n′−n|>0.
For 0<|t|≤1/(2k), subtract the
two tests modulo one. Then

    χ k |t| ≤ (k−2δ)|t| ≤ 2(e_i+e_j)
                          ≤ 4ν / min(r(s_i),r(s_j)).         (4)

Here k|t|≤1/2 makes it its own
distance to an integer.

For the proof order the sites by
decreasing **true** length, breaking
ties by index. Take the first site
as a center. For each following site,
if a previous center lies within
1/(2k) lap, assign it to the first
such center. Otherwise add it as
a new center. These choices need
no implementation in the rule (3).

The centers are separated by more
than 1/(2k) lap, so there are at
most 2k. Each assigned site is no
longer than its center. In particular
if j is assigned q cells away,
(4) forces

    r(s_j) ≤ H/q,           H=4νJ/(χ k).                       (5)

### Leave gaps around those centers

Set

    p=⌊min(J/[16(1+K)], J/(8k))⌋.

Remove each center and all sites
within p cells on either side.
These blocks are disjoint and at
least one site remains between any
two of them. Indeed the center
separations in cells exceed J/(2k),
which exceeds two since k<J/4,
and is at least 4p. With a single
center the same conclusion about
the remaining sites is immediate.

Interpolate r linearly on the ring
between the remaining samples. Call
the interpolant a. On each interval
the derivative of a is the mean of
r′, so the derivatives of a and
r−a are orthogonal. Thus ‖(r−a)′‖₂≤K.
Each interval has length at most
(2p+2)/J. The sine inequality on
each interval, using the zero ends
of r−a, gives

    1 ≤ ‖a‖₂ + (2p+2)K/(πJ).                                 (6)

For p=0 this requires ‖a‖₂≥A.
For p≥1 use 2p+2≤4p≤J/[4(1+K)].
Thus in either case

    ‖a‖₂ > A/2.

We now bound this same norm from
above. By (5) each remaining site
has length at most H/(p+1).
At each distance q≥p+1 at most
two sites per center can be assigned.
Their squared lengths sum over all
remaining sites to at most

    4k H² Σ_{q≥p+1} q⁻² ≤ 8k H²/(p+1).

Use the first term plus the integral
from p+1 for the final inequality.
On an interval of linear interpolation
the integral of a² is at most the
length times the average of the
two squared endpoint values.
Charging 1/J of length per interval
first counts each squared value
with weight 1/J. There are at most
2k longer intervals with extra
length (2p+1)/J each. Hence

    ‖a‖₂² ≤ 8k H²/[J(p+1)] + 2k(2p+1) H²/[J(p+1)²]
           ≤ 12k H²/[J(p+1)].

By the definition of p,

    J/[k(p+1)] ≤ max(16(1+K)/k, 8) ≤ 16(1+K).

Substitute H. We get

    ‖a‖₂² ≤ 3072 ν² (1+K)/χ² ≤ (3072/128²) A² < A²/4.          (7)

This contradicts (6). Thus (3)
selects the true count uniquely.
Use whichever rule gives the larger
allowance U or V, breaking a tie
arbitrarily. This proves the first
part of (1).

## Hide the difference near the dim side

We now construct identical readings
under the second condition of (1).
If B>1/8 then ν>1. Use two steady
waves with length one and give
both a common reading strictly
between zero and ν−1 at every site.
In the rest take B≤1/8, so K>0.

### A bright arch with a dark gap

Write x for distance to zero in
laps, taking 0≤x≤1/2. Put

    W=max(2/J,π/K),
    h(s)=√(2/W) cos(πx/W)      for x≤W/2,      zero otherwise,
    r=√(ε²+h²)/√(1+ε²),       ε=min(1,ν/16).                 (8)

Here

    W≤L/(1−B)≤.58,      A=1−2/(JW).

The arch h has unit squared integral.
As in [439](../439-together/PLAN.md#hide-one-turn-between-two-sites),
h² has matching first derivatives
at the joins, so r is positive
and C¹. It has unit power and
‖r′‖₂≤π/W≤K.

### A relative angle with two rates

Take a continuous lift F of degree
one by putting F(0)=0 and giving
it rates

    χ       on the central half x<1/4,
    2−χ     on the opposite half x>1/4.

Extend it by F(s+1)=F(s)+1. For
both waves use the length r. Start
with the angles in turns

    3.5s − F(s)/2,         3.5s + F(s)/2.                      (9)

They have counts three and four.
Each speed differs from its count
by at most (1−χ)/2=δ except at
the corners, to be smoothed below.
The two directions are closest at
the peak and opposite halfway round.
For all s,

    dist(F(s),ℤ)=χ x + 2(1−χ)(x−1/4)₊.

At a site half the complex distance
of the two true samples is
r sin(π dist(F,ℤ)). It is bounded by

    ε + π χ h x + 2π h (x−1/4)₊.                              (10)

The two terms after ε will give
precisely the two scales in (1).

### A grid cell on either side of the peak

For a sample inside the arch with
x>0 we have x≥1/J. Thus

    h x ≤ √(2/W) [π(W/2−x)/W] (W/2)
        ≤ (π√2/4) √W A.

If A>0 then KW=π, hence
W(1+K)=W+π<4. Thus at every site

    πχ h x ≤ 8U.                                               (11)

When A=0, only the peak itself
has positive h among the samples,
and the left side is zero.

### The first site past a quarter lap

For a positive contribution from the
last term of (10) we need

    1/4+1/J ≤ x < W/2,

since J is divisible by four.
Thus W>L, B>0 and

    W=L/(1−B),       (W−L)/2=WB/2 ≤ B/2.

Because W>1/2 the arch slope has
magnitude at most 4π<13. We get

    h ≤ 13(W/2−x) ≤ 13 B/2,
    x−1/4 ≤ 1/J+B/2.

Consequently at all sites

    2π h (x−1/4)₊ ≤ 41V.                                     (12)

This term vanishes at B=0 even
with W=L. That endpoint uses the
positions of the samples on both
sides of the gap.

### Smooth angles and identical observations

Replace F by its centered moving
average on radius η=ε/(16J).
The new derivative is a continuous
difference quotient between χ and
2−χ. Thus (9) now gives C¹ angles
with the same counts and admissible
speeds. Subtracting the steady parts
gives periodic C¹ corrections. The
change in F is at most 2η. Since
r≤√J by (8), each true sample
moves by at most 2πη√J<ε.

Using (10)–(12) the smoothed
arrows at every site have half
separation at most

    2ε+8U+41V ≤ ν/8+49R < ν.

Use their midpoint for the common
reading. If a midpoint vanishes,
move it slightly using the strict
margin so all readings are nonzero.
This proves the second part of (1).

## Work and interpretation

Use J complex samples with absolute
error measured at each sample.
As in [439](../439-together/PLAN.md#what-extra-work-is-needed),
the long-stretch rule uses O(J)
work. For the pair test, form the
angles and uncertainty bounds once.
The direct version tries at most
J/4 counts on J(J−1)/2 pairs. This
is at most 7,980,000 tests on 400
sites. All pairs can reuse the same
directions. A stored list or ordinary
arithmetic can provide the label
from the count. We grant exact
processing and know K,δ,ν. We do
not claim a minimum cost in operations.

When δ stays strictly below half
by a fixed margin, U alone gives
the order of R, since V>0 requires
K<2π and then A is bounded below.
For K proportional to J with fixed
0<K/J<π/2 and fixed δ<1/2 the
scale is J^(−1/2). At K=πJ/2−a
with fixed a>0 it is J^(−3/2).
These estimates include
the changing height of a wave
concentrating its power near one
site. They concern uniformly bounded
absolute errors, even where the
true arrows grow with J.

## What to check

Use J=400,1600,6400 in that order.
Use these eleven settings indexed
by b from zero through ten.

| b | K/π |
| --- | --- |
| 0,1 | 0,1 |
| 2,3,4,5 | (7/8)/L, (1−1/J)/L, (1−1/J²)/L, 1/L |
| 6 | J/8 |
| 7,8 | J/2−1, J/2−1/J |
| 9,10 | J/2, J/2+1 |

### Cutoffs and the interpolation proof

Save 33 rows of `cutoffs.csv` by J,b.
Use columns

    J b kn kd Apos Bpos lost pmax zero tests

Give the reduced numerator and
positive denominator of K/π, then
two 0 or 1 flags for A>0, B>0.
Check both first zeros against
the cutoffs in (1) and check the
ratio of the cutoffs is 1+J/4.

For B>0 give lost as the largest
possible J−h+2 with 1≤h≤J
satisfying 1≤B/3+(h/J)K/π.
Give zero if none and −1 if B=0.
Check (2) with d=lost/J whenever
B>0.

For every k=1,…,J/4−1 compute p
in the proof and require

    ⌊J/(2k)⌋+1 ≥ 2p+2,
    J/[k(p+1)] ≤ 16(1+K),
    Σ_{q=p+1,…,⌊J/(2k)⌋} q⁻² ≤ 2/(p+1).

When A>0 also require
1−(2p+2)K/(πJ)>A/2. Give
pmax for the largest p and zero
for the number of k with p=0.
Give tests for the full number of
comparisons in (3) counting every
unordered pair for every candidate.

We predict lost=J/2−1 at b=3,4,
and lost<J/5 at b=1. We predict
zero=J/8−1 through b=5 and
zero=J/4−1 from b=6 on.

### The approach from below

Save 189 rows of `approach.csv`
ordered by J, then b=2,…,10, then
i=0,…,6 for the following χ.

    1, 1/J, 6/J², 4/J², 1/J², 1/J³, 0

Use columns

    J b i winner safe30 first peak half30 opposite

Give winner as U or V for strict
dominance, E for equality. Give
safe30 as the floor of 10³⁰ R/128.
Use (8)–(9) with ε=2⁻⁷² and the
same smoothing radius η=ε/(16J).
Take ν=max(64R,16ε) for the
collision. This smaller ε in (8)
is allowed since all we need is
0<ε≤min(1,ν/16). Check this,
W≤.58, 1/W≤K/π and η<1/J.

For each j take half the distance
of the two actual smoothed samples.
Give the first index of the maximum
under peak, and its ceiling in units
of 10⁻³⁰ under half30. Require
strict resolution of comparisons
with the maximum except for the
tie from reflection about zero.
Require the maximum strictly below
2ε+8U+41V and that maximum plus
ε/8 strictly below ν. Give opposite
for the number of sites with zero
midpoint. At each such site use
the common reading ε/8 to keep
every reading nonzero.

For **first** use a separate test
at a much smaller declared error,
ν=U/128, with readings equal
to the exact smoothed three-turn
samples. If U=0 give −1. Otherwise
give the first h=1,…,J/4−1 such
that the pair 0,h in (3) rejects
four turns. Give zero if none.
The chosen sites are strictly
inside the part turning at speed
3.5−χ/2. Require the pair to
accept three turns and resolve the
four-turn test through the first
rejection, including prior failures.
This measures a particular sequence
of pairs and tests one rival count.

We predict all of the following.

* At b=3, U wins through i=2,
  then V wins. At b=4, U wins
  through i=4, then V wins.
* For U>0 the test first rejects
  at h=1 when b≥6. At b≤5
  predict h=1,3 and either 10
  or 11 at the three sizes
  respectively.
* Every row has exactly one
  opposite site. If b≥5 and
  U=0 predict peak=J/2.
* At χ=0 and b=3,4 predict
  peak=J/4+1 and maximum divided
  by V strictly between 9 and 11,
  and 18 and 21 respectively.
* At χ=1 and b=6,7,8 predict
  peak=2,1,1 respectively. Predict
  the maxima times J^(1/2),
  J^(3/2), J^(5/2) respectively
  strictly inside (2,2.5), (9,11),
  (9,11). These claims refer to
  the examples. Use the entire
  tick enclosure for each comparison.

### Two calculation routes

Keep fractions exact for the inputs,
A,B,V, angular offsets in turns and
other rational thresholds. Use
outward bounds with at least 240
fractional bits for other arithmetic,
with integer square comparisons for
roots. Bound π and circular functions
as in [439](../439-together/PLAN.md#two-independent-routes),
including 128 arctangent terms and
the next term bounds. One can reuse
common angles, lengths and squared
values, and use reflection symmetry.
Resolve all roundings strictly
or by exact rational equalities.

* The driver uses direct ceilings
  and floors for h and p, and
  prefix sums of inverse squares
  for the finite tails. Use (8)
  and a direct sine for the half
  distance. By the spacing, the
  angle distance after smoothing
  only changes at x=1/4 on this
  grid. Integrating the two
  slopes there gives
  χ/4+(1−χ)η/2. For first,
  compare both candidate angle
  changes directly by (3).
* The checker scans h, uses
  integer inequalities for p,
  sums each finite tail directly
  and counts site pairs grouped
  by circular distance. Inside
  the arch use h²=(1+cos(2πx/W))/W.
  Integrate F for the moving average
  by splitting at corners and using
  the trapezoid formula on each
  linear piece. If that average
  is z, use r²[1−cos(2πz)]/2 to
  check the squared half distance.
  For first use that the true
  three-turn discrepancy equals
  δh/J and rejection of four
  is equivalent to
  χh/J>e_0+e_h.

Check both tables, headers, order,
all controls and all forecasts by
default with extra reporting under
`--details` in the checker.
Keep all misses including ties on
strict predictions. Leave unresolved
any claim depending on a failed
control, disagreement or unresolved
rounding. Aim for seconds to a
minute per pass on one CPU.
