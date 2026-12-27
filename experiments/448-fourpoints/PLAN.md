# 448 · Can four directions do it? Try three.

[445](../445-sparse/) cut the
direction list down to logarithmic
size using the measured lengths.
When a wave can be very dim in most
places the allowed absolute error
can be tiny. Does that precision
let us settle the count in just
two comparisons?

We predict yes, and that both
comparisons can share one site.
On some grids **three directions
are necessary and sufficient**
even to tell if the count is prime.

## Read lengths first

Keep [445's model](../445-sparse/PLAN.md#measurements-and-predictions)
with integer M≥10, N=M², J=4N.
The frozen wave has integer count
1≤n≤N, arbitrary starting angle
φ in turns and

    u(s)=r(s) exp(2πi(ns+φ+f(s))),
    r>0,      ∫r²=1,      ∫r′²≤K²,       |f′|≤δ<1/2.

Take r,f real C¹ of period one,
K,δ≥0 and integrals over one lap.
At each of J equally spaced sites
we have one perturbed arrow

    v_j=u(j/J)+d_j,       |d_j|≤ν.

Read all J lengths w_j=|v_j|.
Then select a list of sites and
read their directions y_j in turns
modulo one. At zero take direction
zero. Use the same v_j throughout.
The errors are arbitrary and may
act together. Take exact positions,
known K,δ,ν and exact processing.
Require certainty on every input.

Write

    A=max(0,1−2K/(πJ)),        χ=1−2δ.

For recovering n or just deciding
if it is prime, counting one as a
nonprime, predict that three
directions always suffice when

    ν ≤ χA/(8√J).                                             (1)

This includes [445's full error
allowance](../445-sparse/PLAN.md#measurements-and-predictions)
whenever K≥max(π/L,J/256−1) for
L=1/2+2/J. Indeed V there vanishes
and 128√(1+K)≥8√J. In particular
at K=πJ/8, δ=0 and ν=3/(32√J)
we predict the minimum is **three**
for both tasks as soon as M≥34.
That starts at J=4,624. Keep the
J length calls separate. Even in
this example a location list fixed
before seeing any lengths can cost
more than J/8 directions by
[445's gap](../445-sparse/PLAN.md#what-if-direction-positions-are-fixed-first).
The lower bound there uses a
smaller positive ν, so it transfers.

## Start with a short comparison

For i,j separated by q steps on
the shorter arc put t=q/J. Read
the angle change y along that arc,
from the lower index if the two
arcs tie. Write dist(x,ℤ) for
distance to the nearest integer.
When both measured lengths are at
least w>ν, keep only counts n′ with

    dist(y−n′ t,ℤ) ≤ τ,        τ=δt+ν/(2w).                   (2)

The true count passes by [445,
(5)](../445-sparse/PLAN.md#how-to-use-the-pair).
Each endpoint contributes at most
ν/(4w) angular error. If the input
range is an integer interval of
width W with Wt≤1/2 and 2τ<1/2,
the surviving integers form an
interval of width at most

    2τ/t=2δ+νJ/(q w).                                        (3)

Indeed the predicted arc enlarged
by τ at both ends has length
less than one. Use the unique
integer lift into that arc and
round the two bounds inward.

### Give each site a usable length

For site i look at the four sites
one or two steps away. Take the
brightest, denoted p(i), breaking
ties by lowest index. Put

    a_i=min(w_i,w_{p(i)}),       D=νJ/χ.

If a_i>D anywhere, take the
largest such a_i, again preferring
the lowest index. Use just i and
p(i) in (2) with w=a_i. The full
interval has width N−1. Since
q≤2 it fits within half a turn.
We have 2τ<t and (3) is below one.
This gives n. At ν=0 every site
qualifies, since all lengths are
positive.

Now suppose all a_i≤D. We have
ν>0 and A>0. We will show how
to find two sites i,j with a_i≥a_j
and distance q satisfying

    q a_j>D,        q≤J a_i/(2D).                             (4)

Use i,p(i),j. Choose all of them
from the lengths before reading
any direction.

1. Take the short pair i,p(i)
   with w=a_i. By (4), q≥2 and
   ν/a_i≤χ/(2q)≤1/4. Therefore
   2τ≤2/J+1/4<1/2 for this short
   pair, so (3) applies. Its
   surviving width is at most

       1−χ+χD/a_i ≤ D/a_i

   since D/a_i≥1.
2. Take i,j with w=a_j. Now
   ν/a_j<χ q/J, giving w>ν and
   2τ<t≤1/2. The surviving
   interval from the first pair
   spans at most (D/a_i)t≤1/2
   turn here. By (3) this step
   leaves only n.

### The usable lengths cannot all be small

Put S=Σ a_i². We first show

    S ≥ (J/2)(A−ν)².                                          (5)

Temporarily drop the sites where
w_i>a_i. These are strict local
maxima with at least three steps
between any two of them. Across
the remaining sites linearly
interpolate the true lengths, and
separately interpolate the measured
lengths, with cyclic closing intervals.
Each segment spans at most 2/J lap.
By the [sine estimate in 442,
(6)](../442-halfstep/PLAN.md#leave-gaps-around-those-centers)
the true interpolant has L² norm
at least 1−2K/(πJ)=A. The two
interpolants differ pointwise by
at most ν. Thus the measured one
has norm at least A−ν>0.

The integral of the square of a
linear function on an interval
is at most its length times the
mean of the two squared endpoint
values. Each retained value w_i
equals a_i. Hence the squared
norm is at most 2S/J, proving (5).

### Find the second site in linear work

Use the [sparse list of 445](../445-sparse/PLAN.md#a-short-list-from-the-measured-lengths)
on a_i. At block sizes c=1,2,4,…
through J/64, use consecutive
blocks starting at site zero with
the last shortened as needed.
Select the largest a_i per block,
lowest index in a tie. Pair each
selected site with the selected
site in each of the next 33 blocks
around the ring. Orient the indices
for testing (4) with larger a first,
lower index first if equal. Keep
the first passing pair, using sizes,
starting blocks and block offsets
in increasing order. Orient angular
comparisons separately as in (2).

Suppose no listed pair passes.
Sort the positive a_i from largest
down for this argument only.
Assign each site to the first
earlier center i within

    R_i=J a_i/(4D)

steps. Otherwise make it a new
center. Distances between centers
exceed the larger of their two
radii. Hence the arcs of radius
R_i/2 about the centers are
disjoint, giving

    Σ_{centers} R_i ≤ J,       Σ_{centers} a_i ≤ 4D.          (6)

Take a site j assigned at distance
q≤R_i≤J/4. By [445, (7)](../445-sparse/PLAN.md#a-short-list-from-the-measured-lengths),
the list contains a pair at distance
q′ between 7q/8 and 9q/8 where
one usable length is at least a_i
and the other at least a_j. In
particular the larger is at least
a_i and the smaller at least a_j.
Since q′≤9R_i/8<2R_i this pair
already passes the second part of
(4). Thus q′a_j≤D, giving

    a_j ≤ min(a_i, 8D/(7q)).

At most two sites can occur at
each distance from the center.
For its assigned sites, the
contribution to S is at most

    2 Σ_{q≥1} min(a_i²,(8D/(7q))²) ≤ 32Da_i/7.

Indeed for a decreasing summand
the integral from zero bounds the
sum. Split the integral at
8D/(7a_i). Add the center itself
with a_i²≤Da_i. By (6) we obtain

    S ≤ 156D²/7 ≤ (156/448) J A².

This contradicts (5) since
ν≤A/160 by (1) and J≥400.
So the required pair is listed.

The method calculates every a_i
in constant work per site and
visits fewer than 67J listed pairs,
forming the maxima by merges as in
445. It uses O(J) operations and
storage including the J length
calls. We count arithmetic, integer
parts and comparisons at unit cost.
Deciding the label can use a stored
list after recovering n. The proof
uses a sorting argument but the
selection procedure uses only the
blocks.

## Where two directions fail

Take the subclass with r=1 and
f=0, allowing any positive ν.
In [415](../415-lifts/PLAN.md#exactly-two-sites)
errors were in the measured angles.
Here they are in the original
complex samples, and the decoder
may use even the full function of
measured lengths. Allow two kinds
of direction access, on the J sites
or anywhere around the lap, with
one perturbed arrow per position
throughout. We predict that two
directions suffice for deterministic
rules exactly when

    ν < sin(π/(2P)),                                         (7)

with P as follows.

| Positions | Count | Prime label |
| --- | ---: | ---: |
| Any | N | N−1 |
| The J sites | N | N |

Both fixed choices and adaptive
choices have this same cutoff.
One direction alone cannot do it
since any count permits any one
direction by varying φ.

### Spacing and possible shifts

Use spacing 1/P for sufficiency.
For P=N this is four grid steps.
Below (7) the displacement of a
unit arrow gives an angular error
strictly below 1/(4P) turns. Indeed
the perturbed arrow is in the
forward half-plane, and distance
from the true tip to its measured
ray is the sine of the unsigned
error in radians. The difference
of two measurements therefore
recovers n/P modulo one by rounding
in units of 1/P. At P=N−1 the
only coincident values are at
1 and N, both nonprime.

For the count any shift k between
1 and N−1 changes some answer.
For the prime label the possible
shifts between opposite answers
are exactly 1,…,N−2. At an even
shift compare 2 with 2+k. At an
odd shift through N−3 compare
3 with 3+k. If N−2 is odd compare
2 with the square N.

For any separation t in laps,
some allowed shift has

    dist(k t,ℤ) ≤ 1/P.                                        (8)

For unrestricted positions consider
0,t,…,(P−1)t around the unit
circle. A gap is at most 1/P,
including the closing gap or a
zero gap. A positive index
difference gives (8). This also
works for the grid count. For the
grid label apply the same argument
with N−1. The distance obtained
is a multiple of 1/J. Since
J/(N−1)<5, the distance is at
most 4/J=1/N. Thus the four-step
spacing achieves the same threshold
for both grid tasks.

### Even the second position can depend on the first answer

Let γ=1/(4P) turns and
c=cos(2πγ). At ν≥sin(2πγ)
give the decoder the constant
length c everywhere. Any direction
within γ turns of the true one
can be reported at length c, since
the squared error is at most
1+c²−2c cos(2πγ)=sin²(2πγ).

Fix a deterministic procedure. Its
first position s is now determined.
Give direction **zero** there.
This fixes the second position s+t.
Use (8), writing kt as an integer
plus e with |e|≤1/P. Choose n,n+k
requiring different decisions. Set
their true starting phases respectively
to

    φ=e/4−ns,         φ′=−e/4−(n+k)s.

Both allow the first report. The
second true directions modulo one
are nt+e/4 and nt+3e/4. Give
**nt+e/2** there, again with
errors at most γ. If the position
repeats, e=0 and the answer is
the same. At every other position
use the true direction with length
c. We have two valid inputs, each
with a fixed phase, identical
lengths and identical answers to
both calls. Earlier stopping can
only give less information. This
proves necessity including equality.

On the J sites the argument also
rules out any randomized procedure
with probability-one certainty
and the same worst-case cap. Only
finitely many pairs of positions
can occur. Include both inputs for
each such pair in a finite family.
A random seed correct on all of
them would contradict the argument.

### A finite family even with arbitrary positions

If ν>sin(2πγ), choose an integer
H so large that

    2π(N+1)/H < ν−sin(2πγ).

Use all steady counts with starting
phases in multiples of 1/H modulo
one. Keep length c everywhere and
allow all valid reports that are
constant on the H equal half-open
position cells and use directions
in multiples of 1/H. This is a
finite family.

Follow the previous argument. Round
the two starting phases to the
nearest grid values. Give direction
zero throughout the first position's
cell. If the second is in a different
cell, round the second common report
to the nearest direction and use
it throughout that cell. At every
remaining cell use the nearest
direction to the true one at its
start, separately for each wave.
All reports stay valid. Moving
within one cell changes the true
arrow by at most 2πN/H, rounding
a phase by at most π/H and rounding
a reported arrow by at most π/H.
If both positions share a cell,
the first response works throughout
it by the same margin.

Thus for arbitrary positions the
same randomized impossibility
holds at **strictly** larger ν.

### Arbitrary randomized positions at equality

At equality take procedures jointly
measurable in the seed and returned
data. In particular assume measurable
choices and decisions on the
following input distribution. Keep
the constant length c above. Draw
independently

* n uniformly from the N counts,
* φ uniformly on the circle,
* an integer H≥1 with probability
  2⁻ᴴ for each H.

Split the circle into H equal
half-open cells. Add one angle
error per cell, independently with
probability 1/4 each on −γ and
+γ, and with probability 1/2
uniform on [−γ,γ]. Use the same
error for all visits inside that
cell. Every input is admissible
since c was chosen for γ.

Fix the seed. The first position
is fixed because the entire length
function is fixed. The first
reported direction y is uniform
and independent of the count, H
and all cell errors by the uniform
phase. Given y the second position
is determined. A repeated position
adds nothing. For any two distinct
positions some H with positive
probability puts them in different
cells. Condition also on such H.
The reported difference at count
n is nt plus the difference of
two independent errors modulo one.
It has density positive throughout
nt+(−2γ,2γ) and atoms at nt±2γ.

Choose counts by (8). When the
gap is below 1/P=4γ their densities
overlap on an open arc. At equality
they share an atom. In either case
the conditional error probability
is positive, even if H were given
to the decision rule at this point.

Integrate over H and y. Every
deterministic seed makes errors
with positive probability. By
joint measurability we can integrate
this positive probability over the
independent seed and reverse the
order of integration. Some fixed
valid input then has positive error
probability over the seed. Thus
(7) includes equality failure also
for these randomized procedures.

### When exactly three are needed

Now take K=πJ/8 and δ=0 for the
full length class. At M≥34 we have

    ν=3/(32√J)=3/(64M)
       > π/[2(M²−1)] > sin(π/[2(N−1)]).

Indeed 3(M−1/M)>32π from M=34
onward using π<22/7. Therefore
even two adaptive directions at
arbitrary positions can fail on
the steady unit subclass. By (1)
three suffice on the whole class
using the grid, even with all
direction choices fixed by lengths.

## Which grid spacings are best?

In the steady unit class take the
shorter spacing d in whole cells
between two sites. For each task
the margin is set by the smallest
distance from kd to a multiple
of J over the allowed shifts k.
Count all distances here in grid
steps. A spacing is best precisely
when this minimum is four. Indeed
for any such minimum g the angular
argument above replaces 1/P by
g/J for that spacing, and no g>4
is possible.

Count maximizers are label
maximizers since fewer shifts need
checking. We predict no extra
maximizers for odd M and exactly
two for even M,

    d=N+1,    2N−2.                                           (9)

To see this, an extra spacing must
have (N−1)d within three steps
of a multiple of J. It cannot be
exactly on a multiple. Otherwise
the order of d modulo J would
have to be N−1, since a smaller
order would spoil the label. But
N−1 does not divide 4N. For odd
M, N≡1 modulo four, so the
distance must be a multiple of
four. This excludes all extras.

For even M, N is divisible by four.
Then (N+1)(N−1)≡−1 modulo 4N.
Applying this identity at distances
1,2,3 and taking the shorter arc
leaves respectively the two choices
in (9) and N−3.

* For d=N+1 the identity implies
  that a distance of 1,2,3 requires
  k congruent to ±(N−1), ±2(N−1)
  or ±3(N−1) respectively. The
  shortest representatives have
  magnitudes N−1, 2N−2 and N+3.
  Zero distance requires k a
  multiple of J.
* For d=2N−2 we get −2k for
  even k and 2N−2k for odd k,
  modulo J. All distances through
  k=N−2 are at least four.
* For d=N−3, if N is not divisible
  by three it is 4 modulo 12 since
  it is an even square. Then
  k=(N−1)/3 gives distance one
  using (N−3)(N−1)=N(N−4)+3.
  Otherwise N is divisible by 12
  and gcd(N−3,4N)=3. The multiples
  of N−3 then visit every multiple
  of three modulo 4N, including
  ±3 at opposite indices in the
  period 4N/3. One such index is
  at most 2N/3≤N−2.

Thus exactly the two choices in
(9) keep every label distance at
least four while losing the count
margin.

## Finite checks

Use two standalone standard Python
programs with exact rational
arithmetic, one CPU and no pilots
or external inputs. Take M in
increasing order

    10, 11, 20, 32, 33, 34, 40.

### The two-direction thresholds

Save seven rows of `costs.csv`
with columns

    M J count_gap label_gap count_best label_best extra d1 d2 grid any

Scan **every** shorter grid spacing
d from 1 through J/2. Use shifts
1 through N−1 for the count and
1 through N−2 for the label.
Give each best minimum gap in
steps and the number of spacings
achieving it. Give the number
of extra label maximizers and
the first two such spacings in
order, zero for absent entries.
Check the counts at spacing four
and the shift arguments in (8),
including the pair of directions
obtained by splitting each signed
minimum gap into quarters. For
the latter use first position
1/J, second (1+d)/J, taking the
smaller k in a tie and e in
[−1/2,1/2). Check both true
starting phases, the two common
answers and the margins in turns.

Use grid and any for the two
0 or 1 flags that two steady unit
directions suffice for the label
at ν=3/(64M), on the grid and
at unrestricted positions. Compare
ν to the two sines in (7) by

    x−x³/6 ≤ sin x ≤ x

for x in [0,1], and use
3.14<π<22/7 as in [445](../445-sparse/PLAN.md#explicit-shapes-and-measurements).
Require strict resolution. Predict
both distances four and (9) on
all grids. At M=10 predict 20
best count spacings and 22 best
label spacings. Predict both flags
one through M=33 then zero.

### Arches, flat waves and a misleading peak

At the same sizes test the five
cases below for **every** count.
Add M=177 only for b=0 and counts
1,2,3,⌊N/2⌋,N. This last check
reaches a second block size.

| b | H(s) | K/π | χ |
| ---: | --- | ---: | ---: |
| 0 | constant 1 | J/8 | 1 |
| 1 | G(1/13,1/2) | J/8 | 1/2 |
| 2 | G(1−1/J,5/J) | J/8 | 1/2 |
| 3 | G(0,9/(8J)) | 63J/128 | 1/2 |
| 4 | G(1/2,1/4)+2G(0,3/J) | J/8 | 1/J |

Here G(z,R)=(1−(x/R)²)₊² for
distance x to z in laps. The two
arches in the last row have disjoint
interiors. The sharper, taller peak
is centered at site zero.

As in [445](../445-sparse/PLAN.md#explicit-shapes-and-measurements)
take

    ε=J⁻⁵,       C²=∫(H+ε)²,       r=(H+ε)/C,
    ∫G=16R/15,   ∫G²=256R/315,    ∫(G′)²=256/(105R).

Check all three integrals, including
the combined contributions with
their correct weights. Require
∫(H′)²≤K² C² and C≥1/(3M).
Use φ=1/7 and f=δP with
P(s)=s−2s² on the first half
and P(s+1/2)=−P(s) there.

Take ν at equality in (1), a
rational number at each setting.
For each measured length take H/C
at that site and add (−1)^j ν/(32M)
turns to the true direction there,
with the zero fallback. Use H≤2
and check

    ε + 2π·2ν/(32M) < ν C.

This last inequality controls the
sum of radial and angular errors
before division by C.

Save 36 rows of `arcs.csv` in
increasing M,b order with fields

    M J b positive best partners i p j q visits calls first worst n

* Give positive for the number of
  positive measured lengths and best
  for the smallest site maximizing
  a_i. As a control check (5) by
  its exact sum.
* If a_best>D give partners=−1,
  use i=best, p=p(i), j=−1, q=0
  and visits=0. Otherwise give
  partners for the number of all
  other sites satisfying (4) with
  i=best, allowing equal a_j.
  Count **all** partners, separate
  from the sparse selection. Then
  give the first passing i,j in
  the prescribed order with its
  p=p(i), spacing q of i,j and
  number of listed pair visits up
  to and including that pair.
* Give calls for the number of
  distinct direction sites selected.
  Require positive lengths on those
  sites, at most three calls and
  fewer than 67J visits. Process
  every selected comparison, even
  if the first one decides. In
  (2) use w=a_i first, a_j second.
  Check the turn and angular margins,
  unique lift and integer interval
  after each comparison. Require
  the true count throughout and
  a singleton at the end.
* Give first for the sum of the
  surviving interval sizes after
  comparison one, worst for their
  maximum, n for the least true
  count attaining it. Include just
  the five prescribed counts as
  inputs at M=177 but retain the
  whole 1,…,N range in the decoder.
  Require 27,455 input trials in all.

### Further forecasts

* At b=0 predict worst equal to
  1,3,3,6,7,7,7,33 in grid order.
  At M=177 predict q=34 and
  visits>33J.
* At b=2,3 predict two calls.
  At b=1 predict three calls and
  the same at b=0 even at M=10.
* At b=4 predict best=0. At
  M=10,11 predict partners=−1.
  At M=20,32,33,34 predict a
  positive number of partners,
  at M=40 none. In that last
  case predict three calls with
  both comparisons on the broader
  arch, so every selected site
  is strictly between J/4 and
  3J/4.

### Independent calculations

Use exact products with C cleared,
checking signs before squaring.
Use the known true parameters and
directions to verify the answers.
The decoders can access the measured
lengths and selected directions
only. Both programs may group
identical comparisons and use
integer units for speed.

* The driver takes the signed
  residues of kd modulo J to
  find the two gaps. Integrate
  each arch by polynomial expansion.
  Compute the block maxima by
  merging and test pairs in order.
  At each comparison lift the
  observed change nearest to the
  center of the current count arc
  and round both interval endpoints
  with the square root as in 445.
* The checker sorts the points
  0,d,2d,… through the last
  allowed shift for each task.
  Check adjacent and closing gaps
  including ties. For repeated
  points use increasing shift order.
  Use the I_k recurrence of [445](../445-sparse/PLAN.md#independent-calculations)
  for the three integrals. Build
  blocks directly and independently
  verify no earlier pair would pass.
  Check (2) by modular distances
  for each surviving integer,
  including all N candidates at
  comparison one. Verify that
  they form the asserted intervals.

In both routes check each lift
against the true change plus the
signed measurement errors. Check
all headers, rows, order, controls
and forecasts by default, with
extra reporting in the checker
under `--details`. Keep all misses,
including ties on strict predictions.
If a control fails or the methods
disagree leave the affected claims
open. Aim for seconds to a minute
per pass.
