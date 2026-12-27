# 447 · What if the sampling sites move?

[444](../444-sines/) used exactly
equal spacing. A step ending at a
misplaced site borrows angle from
the next one. The total is unchanged.
Does this cancellation preserve
the three-average rule?

We predict logarithmic growth in
the number of averages while every
site stays within a fixed fraction
**less than half** a cell of its
nominal position. At half a cell
the count cost jumps to half as
many exact averages as sites.
Beyond that even all the averages
can agree on two different counts.
The sites can stay strictly in
order throughout.

## Instrument and geometry

Use the unit wave from [444](../444-sines/PLAN.md#same-instrument-at-every-size)
on a ring with J=4N, N=M² and
M an integer at least four. The
integer count n lies between 1
and N. The field and its speed
in turns per lap are

    u(s)=exp(2πi(ns+φ+f(s))),        0<n+f′,       |f′|≤J/4,

with arbitrary start φ and real
C¹ periodic f of period one.

Use sites

    s_j=(j+ε_j)/J,        |ε_j|≤b,       ε_{j+J}=ε_j,
    l_j=J(s_{j+1}−s_j)=1+ε_{j+1}−ε_j > 0.

Use the periodic extension to
take the last step. These are real
lifts with s_J=s₀+1. A shift b
is measured in **cell widths**.
For example on 400 sites, b=.01
means 1/40,000 lap. The observer
knows the bound b. Each offset is
unknown. Even in our failures the
two waves may use the same layout.

Let a=2π/J. In radians the step
angles satisfy

    0<θ_j≤c_n l_j,       c_n=a(n+J/4),       Σ θ_j=2πn.        (1)

This follows by integrating on each
cell. Conversely every list with the
correct sum and strict bounds on
each step is possible. The required
mean speed on cell j is Jθ_j/(2π l_j),
strictly between zero and n+J/4.
Use speed n at every site. On each
cell use two short linear ramps
and one constant level between them,
choosing that level for the exact
mean. It tends to the required mean
as the ramps shrink, so it lies in
the open interval for sufficiently
short ramps. Integrating the speed
minus n gives f. This is [428's
construction](../428-neighbors/PLAN.md#which-step-lists-are-possible)
with variable cell lengths.

For l=1,…,d report

    R_l = J⁻¹ Σ_j exp(i l θ_j) + error_l,
    |error_l|≤η_J.

The same J steps and sites enter
each average, with **equal weights**.
Allow arbitrary joint errors on the
reports and exact further processing.
No individual angles or lengths
of cells are given to the rule.
Use either task of [438](../438-bandwidth/),
recovering n or just deciding
whether it is prime, with one a
nonprime. Require certainty on all
allowed inputs. Write D_J for the
least d for a given task or infinity
when no finite number suffices.

### What can an unknown layout produce?

If each wave may have its **own**
unknown layout, the exact set of
reports is especially simple. It
comes from all lists of the right
sum with

    0<θ_j≤(1+2b)c_n,

plus the stated errors. Indeed
these bounds are necessary. To
show sufficiency we can reorder
the angles since only their
averages after taking powers are
seen.

Write t_j=θ_j/c_n. Their mean is
n/(n+J/4)≤1/2. Call the k entries
at least one high, with excesses
y_i=t_i−1 in [0,2b]. We have
k≤J/2. Each remaining entry has
a deficit 1−t_j strictly between
zero and one. Their total is

    J−Σ t_j + Σ y_i ≥ J/2+Σ y_i ≥ k+Σ y_i.

For each y_i>0 take unused deficits
until their sum first exceeds y_i.
This costs less than y_i+1, so
there is always enough left to
continue. Start at offset −b,
expand the high cell by y_i, then
contract its assigned cells by
amounts proportional to their
deficits, totaling y_i. Each
contraction is strictly smaller
than that cell's deficit, so every
length is positive and every low
angle fits with strict room. We
return to −b without exceeding b.
Use unchanged lengths for y_i=0
and all remaining low cells. This
also works for k=0.

Use the maximum speed n+J/4 on
each high cell. Use this same
speed at all other joins, with
short ramps to interior levels
on every low cell as above.
This realizes even equality in
the enlarged bound. The argument
permits different layouts for
different candidate counts. The
collisions below give the stronger
result of a **common** layout.

## Less than half a cell

Fix 0≤b<1/2 and put

    B=π(1+2b)/2,      ρ=cot²(B/4)>1.

For either task we predict

    D_J = [log J − (1/2) log log J]/log ρ + O(1)                (2)

with natural logarithms for exact
reports, and also when

    limsup J η_J log log J < π.

For η_J=o(1/J) predict the leading
equivalent log J/log ρ. At any
fixed positive relative increase
over that leading term, a small
enough constant times 1/J suffices.
Constants can depend on b. We make
no uniform assertion about b varying
with J.

### The larger arc

By (1), all angles are in (0,2B].
Apply [438's angle estimate](../438-bandwidth/PLAN.md#a-sufficient-number-of-reports)
with known center B and half-width
B. Its error bound

    O(1/(√d ρ^d)) + η_J(log d + O(1))

uses only this arc and the report
errors. The required mean is still
an. Taking d the ceiling of the
main term in (2) plus a sufficiently
large constant makes the error
strictly below π/J for large J,
giving n by rounding. With fixed
relative extra cost use [the
averaged coefficients](../438-bandwidth/PLAN.md#accepting-larger-errors)
on a slightly wider arc still
narrower than a circle. There the
first term becomes o(1/J) and
the absolute weight sum is bounded.
This gives the remaining upper
bounds.

### How repeated contractions can pay for long cells

For the converse we need exact
agreement. Use [438's construction](../438-bandwidth/PLAN.md#place-the-two-counts-on-the-allowed-arc)
for the same B, which lies in
[π/2,π). Here are the features
of that proof we use.

* Choose d the floor of the main
  term in (2) minus a sufficiently
  large fixed integer. Put k=d+1,
  m=⌊J/(8k)⌋, q=2km/J≤1/4. For
  the smaller arc B−1/log J the
  [moving angles in (8)–(9)](../438-bandwidth/PLAN.md#move-steps-without-changing-their-reports)
  apply, since the change in
  d log ρ is bounded as in 438.

* As there take a prime p with
  N−N^(3/4)<p<N. [Thorner and
  Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1)
  gives this for large N with
  x=N, h=N^(3/4), modulus two,
  odd class and ε=1/12. There
  is no nontrivial character and
  the exponent 7/12+1/12 is
  below 3/4. The relative error
  tends to zero. Count p+1 is
  even. Put h₀=a(p+1/2).
* For each of k angles, use m
  copies of each of two steps.
  The paired offsets from B are
  −u_i(π),u_i(0) for p, with
  opposite offsets for p+1. Their
  magnitudes are below B−1/log J.
  Fill the rest of each list
  with h_f=(h₀−qB)/(1−q).
  Thus h_f≤h₀≤π/2 and h_f>0 for
  large J. The offset sums are
  −π and π, giving the two
  required means. The sine sums
  of the offsets vanish at each
  of the first d harmonics by (8)
  there. With the identical fillers
  all reported means agree exactly.

Use one layout for both waves.
Place **each** of the 2km paired
steps in a long cell of length
1+2b and two common fillers just
after it in cells of length 1−b.
All lengths here and below use
units of one nominal cell. The
three steps in site offsets are

    −b → b → 0 → −b.                                           (3)

There are enough fillers since
q≤1/4. Take every remaining cell
at length one with offset −b.

The smaller cap c_p equals
π−O(J^(−1/4)). Thus for large J
each long cell admits the paired
step strictly since

    2B−1/log J < c_p (1+2b),

and each contracted cell admits
its filler since π/2<c_p(1−b)
at fixed b<1/2. Both waves meet
(1) strictly. This proves the
lower bounds, even if the common
layout becomes known when decoding.

## Exactly half a cell

At b=1/2 put p equal to the last
prime below N and G=N−p. For
**exact** reports we predict

    D_J=J/2          for the count,
    D_J=⌈(J−G)/2⌉    for the prime label.                       (4)

Indeed in laps x_j=θ_j/(2π) we
now have

    0 < x_j ≤ (1/2−(N−n)/J) l_j ≤ 1−2(N−n)/J.

These steps satisfy the requirements
of [441's upper proofs](../441-seam/PLAN.md#why-enough-reports-force-the-label)
for both tasks, including its more
permissive bound 1−(N−n)/J. Here
as there the direction at one full
turn is allowed, while a zero step
is excluded. This proves sufficiency.
It also gives a finite decision rule
with exact arithmetic by the
[feasibility tests there](../441-seam/PLAN.md#costs-even-with-exact-readings).

### Match all the earlier reports

For necessity take g=1 for the count
or G for the label. By [441](../441-seam/PLAN.md#instrument-and-claim),
0<g<J/8 for every M≥4. Use its
[exact match](../441-seam/PLAN.md#an-exact-collision-across-the-end-of-the-lap)
between N−g and N with **one fewer
report** than in (4). Put K=J−g.

We need to place all the steps
on one layout. Recall that 441
uses g steps of ε laps at N−g
and g of 1−ε at N, with a small
positive ε below 1/(8K). The
remaining K steps on each wave
are within 1/(8K) of

    t_i=(N−g)/K + [i−(K−1)/2]/(4K),       i=0,…,K−1.

This includes both the initial
shift and the subsequent corrections
in that proof.

Use (3) with b=1/2 for each of the
g special steps. Cells of length
two admit the special steps strictly
since 1−ε<1 and ε<1−2g/J.
Use indices i<2g for the shortened
cells of length 1/2. They exist
since 3g<J. Even at i=2g−1,

    t_i+1/(8K)=(J−2g)/(4K)−1/8 < 1/8.

Both shortened cells in each group
allow at least 1/4−g/(2J)>3/16.
Use length one for the remaining
steps. We have

    t_{K−1}+1/(8K)=(N−g)/K+1/8 < 3/8 < 1/2−g/J.

All steps are positive by 441.
Thus every cell has strict room.
The interpolation for (1) proves
necessity without relaxing the
location or speed constraints.

### Any positive report error

For η_J>0 we predict D_J infinite
for both tasks at b=1/2. Let
g=N−2. Use (3) for each of g
special steps and unit lengths
elsewhere, since 3g<J. Compare
counts 2 and N in laps with
small σ>0.

| Count | g cells of length two | J−g other cells |
| ---: | ---: | ---: |
| 2 | σ | (2−gσ)/(J−g) |
| N | 1−σ | (2+gσ)/(J−g) |

Take gσ<1. The common upper
bound 3/(J−g) on the other steps
is below 1/8 since J≥64.
Even at count two, each shortened
cell allows more than 1/8.
Both long steps too fit strictly.
The sums give the stated counts.
As σ decreases to zero the step
directions of the two waves become
arbitrarily close. For any fixed
finite d their means therefore
approach each other in every
reported harmonic. Give both
the midpoint reports once the
differences are below 2η_J.

## More than half a cell

For b>1/2 we predict D_J infinite
even with exact reports. Use
the same g and choose

    1/2 < b′ ≤ min(b,5/8).

Use (3) with b′. All cells remain
strictly positive in length. The
long cells now allow **more** than
one lap at count N. Use σ laps
at 2 and 1+σ laps at N in these
cells, with 0<σ<b′−1/2 and gσ<1.
Use (2−gσ)/(J−g) everywhere else
on both waves. This is positive,
below 3/32, and fits the contracted
cells since (1−b′)/4≥3/32. The
long steps meet both caps strictly
and both sums are correct.

The step directions now agree
cell by cell. By choosing the start,
even all J original arrow readings
agree. The ambiguity comes from
one extra turn in each long cell
while all short cells turn the
same way on both waves. No two
sites need to coincide or trade
places.

## How much can three readings tolerate at 400 sites?

Take J=400, n=1,…,100, 0≤b≤1/8,
d=3 and η_J=e/J with e=0 or 1/4.
We will bracket the position
allowance where three readings
stop working. Use [444's weighted
rule](../444-sines/PLAN.md#a-short-rule-for-400-sites).
With center H and weights A_l
estimate an by

    H + Σ A_l Im(exp(−ilH) R_l).

For P(x)=Σ A_l sin(lx) the error
is at most the absolute mean of

    F(θ_j−H),       F(x)=x−P(x)

plus e W/J with W=Σ |A_l|. We
give four bounds E for the angle
part, including one obtained by
direct perturbation of the estimate.
Each time success means

    π/J−E−e W/J > 0.                                           (5)

The speed and count are unchanged
when shifting the sites. Always
round the estimate in units of a.
The three-report minimum for
exact sites from 444 already gives
a lower bound throughout, since
exact sites remain allowed.

### Keep the short decimals

Use 444's coefficients

    1.650, −.445, .084,      W=2.179

and E₀=.0049728918, the verified
upper bound on |F| through π/2.
Here and below use oddness for
the other half. Set X=π/2+2πb.
On [π/2,X] the error F is positive,
increasing and convex. Indeed
F(π/2)=π/2−1.566>0, and
with u=cos x≤0 we have

    F′(x)=.110−.894u+1.780u²−1.008u³,

positive and increasing as x
increases. This gives three ways
to allow for site errors.

1. Keep H=π/2 and charge for every
   movement independently. A site
   moves in angle by at most πb,
   since speed is at most J/2.
   Each step then changes by at most
   2πb. The derivative of P costs
   at most Σ l |A_l|=2.792, giving

       E=E₀+2.792·2πb.

2. Use **the same instrument and
   rule** with H=π/2, but exploit
   cancellation. All changes from
   moving the sites sum to zero.
   The mean angle is still an≤π/2,
   even if the steps are very uneven.
   Take T=π(1+2b). On 0≤θ≤π we
   have |F(θ−π/2)|≤E₀. On [π,T]
   use convexity to join the bounds
   at the ends. On the entire arc
   this gives

       |F(θ−π/2)|≤E₀+(θ/T) max(0,F(X)−E₀).

   Indeed the line on the right
   majorizes the bound at π and
   the value at T. Average it to get

       E=E₀+max(0,F(X)−E₀)/(2+4b).

3. Move H to B=π(1+2b)/2. All
   |θ_j−B|≤B. Use

       E=max(E₀,F(B)).

### Change the weights too

4. Use H=B and propose a new triple
   of coefficients at each b with
   [444's seven linear solves](../444-sines/PLAN.md#propose-weights-on-a-chosen-interval)
   on [0,B]. Take E=max |F| on
   that interval, certified by
   the endpoint and three interior
   stationary points. We do not
   assume that these weights are
   optimal in the presence of noise.

## A collision with the same sites

Use p=97 and p+1=98. Let

    h₀=195π/J,        h=c_p(1+2b)/2.

Use [444's mirror equations (5)](../444-sines/PLAN.md#from-real-weights-to-physical-steps)
with d=3. Seek four positive
angles u_i<h and four signed
integer masses m_i. Put S=Σ |m_i|.
Require S<J and use |m_i| copies
of y=sign(m_i) u_i. On the active
steps use h−y for p and h+y for
p+1. Fill the rest of each list
with the **same** angle

    z=(Jh₀−Sh)/(J−S),         requiring z>0.

The target sums

    Σ m_i u_i=π,       Σ m_i sin(l u_i)=(−1)^(l+1) e          (6)

give precisely 2πp and 2π(p+1)
for the two angle sums. For each
l=1,2,3 the active parts of the two
reports become conjugates after
rotation by −lh. The identical
fillers preserve the difference,
of magnitude 2e/J. Both waves
can give the midpoint reports.

### Why both lists can fit one layout

We may reorder the steps of each
wave independently. The measurements
sum equally over cells. We will use
the same **ordered positions** on
both waves. Use the checked intervals
for the angles in each list to count

* high steps whose upper bound
  reaches or exceeds c_n,
* low steps whose upper bound is
  strictly below c_n(1−2b).

Use n=p and n=p+1 respectively.
Require every step strictly positive
with upper bound below c_n(1+2b).
Let k be the larger of the two high
counts. Require 2k≤J and at least
k low steps on each wave.

Take k pairs of cells with offsets
−b → b → −b and keep all remaining
offsets at −b. In each list put k
low steps on the contracted cells.
Put all high steps on the expanded
ones, filling out the rest of those
cells with any unused steps. All
remaining steps fit the unchanged
cells. Thus (1) holds strictly
on **both** lists and the collision
is physical in this model. The
proof counts only upper bounds
so every required inequality holds
even if a true angle falls short
of its estimate.

## Work and scope

The reports still take J samples,
J conjugations, dJ complex products,
d(J−1) additions, d scalings and
d complex readings. In the finite
tests at 400 sites all four angle
bounds use three reports and 1,200
products. The first two need the
same three weighted terms after
quarter turns. The others also use
three rotations depending on b.
The fourth prepares three new weights.
These are fixed before seeing the
wave. We count arithmetic on the
averages as exact and use a stored
list or arithmetic for the label
after obtaining the count. The
real-arithmetic cost at the endpoint
in (4) can be much larger, as in
[441](../441-seam/PLAN.md#costs-even-with-exact-readings).

At b<1/2 keeping all J individual
step directions would let us sum
the angles directly with exact
readings. This uses J products.
Indeed the change lies strictly
inside a full lap. A constant
error per **original arrow angle**
can also be tolerated at fixed
b<1/2. If each error in radians
is less than (2π−2B)/4, the
perturbed step has a unique lift
in (B−π,B+π). Sum those lifts.
The signed angular errors telescope
including at the return to the
first measured arrow. This uses J
individual angle readings, unlike
the averages here.

## Finite controls before scoring

Use two standalone commands with
standard Python and the low-level
helpers of 444. The driver may
import [sines.py](../444-sines/sines.py),
and the checker [check.py](../444-sines/check.py)
as `check444.py`, locally or at the
original paths. No input tables,
pilots or changes to earlier programs.
Use one CPU.

Fix b=t/20,000. Take the following
29 ticks in increasing order.

    0 1 2 4 20 40 80 100 120 140 160 200 400
    600 through 2000 inclusive in steps of 100
    2500

At each tick take e=0 then 1/4,
written e4=4e. In `spacing.csv`
give 58 integer rows with fields

    t e4 direct sum shift weights A1 A2 A3

Give the four left sides of (5)
in the order above, multiplied by
10¹² and rounded **down**. Use the
declared E₀ in the first three.
For the last use the actual maximum
E, rounded only in (5). Test by
the sign of the saved integer,
requiring nonzero on resolved rows.
Give the last rule's A_l in units
q=2⁻⁹⁶. Require these to be
identical across e. At t=0 require
the last E and W multiplied by
10¹⁰ and rounded down to give
38,650,459 and 21,893,809,722 as
in [444](../444-sines/envelopes.csv).
Check F(π/2)>0, the derivative
coefficients, the weight sums and
the ordered bounds on B and X.

Use the seventeen ticks t=0 and
t≥600 for `limits.csv`, in that
order, again both e. Give 34 rows
of integers

    t e4 m0 m1 m2 m3 S w0 w1 w2 w3 high97 low97 high98 low98 code

### Angles, calibration and failed attempts

* For both tables use 444's q grid,
  nearest rounding with ties toward
  positive infinity, six updates and
  a final solve. Use its 64-interval
  grid, 60 bisections and final
  brackets of radius 2⁻⁵⁶. Require
  strict derivative sign changes
  across all three final brackets,
  disjoint and internal. Evaluate
  F by direct sines with q allowance
  and enlarge as in 444 by
  2⁻⁵⁶(1+Σ l |A_l|) at stationary
  points. For B and X use their
  true values with the appropriate
  π bounds, including the effect
  of endpoint uncertainty in the
  sines. At known quarter turns
  use the exact values.
* For the mirrors use the interval
  [0,h−1/200] to propose the four
  positive angles including its
  upper endpoint rounded to q.
  Require 0<h−1/200<h and h>h₀.
  Use the [444 mass solve and
  eight updates](../444-sines/PLAN.md#mirror-proposals-and-second-table)
  for (6), now skipping the updates
  whenever S≥J or z≤0, as well
  as for zero masses. Require the
  same bounds on all iterates,
  the same contraction tests with
  r=2⁻⁴⁰ and the upper angle limit
  h here. Save the last w_i in
  units of q or the initial trial
  values if skipped.
* Use [w_i−r,w_i+r] before the
  sign changes to verify the cell
  inequalities and count the high
  and low steps. Use the exact
  rational multiple of π for z.
  Check the layout by direct
  assignment or by the sorted
  thresholds above and verify
  the total lengths, step sums
  from (6) and midpoint distances.
  Check 97 and 98 and their labels
  as in 444.

* Set code=1 when the contraction
  and layout pass. Use code=0 if
  the updates were skipped or
  stopped, a Newton matrix was
  singular or either test failed.
  Give −1 for the four site counts
  if the contraction did not pass
  or z was unusable. Save any
  available masses or proposed
  angles even on failed attempts.
  As in 444 every unconfirmed angle
  proposal, failed mass solve or
  unresolved rounding or comparison
  gives code=−1, or zero for the
  affected integer margin in the
  first table. Use zero for unavailable
  coefficients, masses and proposal
  angles in that case. Keep all
  other tests independent.

### Predictions

At each e the largest successful
tick in each margin column gives
a lower bound on the radius for
certainty. A rule prepared at a
larger b also works on every
smaller b. We test the margins
prepared **at each tick**, retaining
any nonmonotonicity. A collision
at one tick proves failure there
and throughout the larger allowances.
It also applies to larger report
errors. Give the smallest tick
with code 1 for each e separately
before using that last transfer.

Predict all of the following.

* At each e the positive ticks
  form a nonempty proper initial
  segment in each of the four
  columns. With e=0 predict last
  success at 2,140,160 for the
  first three. With e=1/4 predict
  1,80,80.
* For the adjusted weights predict
  last success between 800 and 1200
  inclusive at e=0 and between
  600 and 900 inclusive at e=1/4.
* At each e predict successful
  collisions form a nonempty
  proper terminal segment of the
  attempted ticks. Predict first
  success between 1100 and 1600
  inclusive for e=0 and between
  800 and 1300 inclusive for
  e=1/4.

* Predict the adjusted weights
  permit a strictly larger final
  tick than either rule using
  unchanged weights. Predict the
  largest certified success and
  first certified failure are at
  most 600 ticks apart at each e,
  with at least one intermediate
  tick from the grid still open.

Check that all lower and upper
certificates are consistent under
the transfers. A failure of one
inequality (5) says nothing about
the actual impossibility of using
three readings. Keep the region
between the two kinds of certificate
open. We do not use these finite
examples to verify the asymptotic
terms or endpoints.

### Independent calculations

Use the [two rational routes of
444](../444-sines/PLAN.md#two-independent-routes)
for π, the circular functions
and the linear systems. Require
outward bounds and common floors
from both ends of each enclosure.
Ensure every argument used for
the trigonometric routines fits
their bounds. Keep the allowances
for uncertainty in π, including
when forming the first angles in
the stationary proposal.

* Use direct weighted sines for
  the short decimals in the driver.
  For the adjusted rule solve by
  elimination and use the Chebyshev
  recurrence. For (6) verify the
  inverse by the augmented system
  calculation and compute the
  allowed bounds per signed group.
  Explicitly place each high and
  low group as needed on the cells.
* In the checker evaluate the
  short polynomial by angle addition
  or the identities for sin(2x)
  and sin(3x) with interval bounds.
  Use determinants for the new
  weights and mirror masses, the
  binomial version of the Chebyshev
  polynomials and the cofactor norm
  for the contraction. Compare
  ordered angle bounds with ordered
  cell capacities after counting
  high and low steps independently.

Check all fields, headers, rows,
order and predictions by default.
Allow `--details` for additional
reporting in the checker. Retain
misses, including ties on strict
predictions. Leave any claim
depending on an unresolved control
or a disagreement open. Check
the analytic implications by proof
review. Aim for seconds to minutes
per command.
