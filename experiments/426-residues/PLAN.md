# 426 · Read a remainder from arrow pairs

[423](../423-diameters/) compared
opposite arrows and got the parity
of a count with no starting reference.
Compare instead with an arrow **one
third of a lap** ahead. Can we tell
which remainder the count leaves on
division by three?

We predict sharp limits for every
fixed modulus q≥3. Asking just whether
the remainder is zero has **the same
cost** as reading all possible
remainders in this model.

We also test a change of instrument.
If two comparisons use the same arrow,
do they share its error? For even q
we predict the exact answer in both
cases. Even small errors can give
very different limits.

## Two measurements

Keep [423's frozen wave](../423-diameters/PLAN.md#instrument).
Measure position x in laps and angle
in turns, reduced modulo one when
reported. The true angle is

    nx+φ+f(x),       |f′|≤δ,       n+f′>0.

Allow every positive integer n and
unknown φ. The real f is C¹ of period
one. We have exact sites

    x_j=j/J,      J=qk,      0≤j<J,

for an integer k≥1. Subscripts wrap
modulo J. Compare site j with site
j+k. This gives J relative angles
with true values, before reduction,

    y_j=n/q+f(x_{j+k})−f(x_j).                               (1)

1. **Direct comparison.** Observe
   y_j+b_j modulo one with any errors
   |b_j|≤η. Errors on the comparisons
   are separately bounded and otherwise
   unrestricted.
2. **Shared arrows.** Observe
   y_j+e_{j+k}−e_j modulo one with
   any errors |e_j|≤η at the arrows.
   Each arrow contributes with opposite
   signs to two comparisons. Only the
   differences are reported. The
   difference errors can reach 2η,
   but they cancel exactly on every
   cycle of q comparisons.

Here δ,η≥0. Require certainty on
every allowed input and error with
these fixed reports and unrestricted
processing. We do not supply any
external phase reference. The same
unknown count is used throughout.
We measure the resolution required
of these instruments only.

## Predictions

Write

    a=2δ/J,       t=1/2                 if k≥2,
                  t=⌈q/2⌉/q             if k=1.

For direct comparisons the infimum
over different residues of the largest
angular difference between corresponding
**true** reports is

    Δ = min(1/q, max(t−a,0)).                                  (2)

Always measure angular differences
along the shorter arc. For certainty
the rule is

    2η < Δ,

with one exception. At equality we
still succeed when k=1, q even and
1/2−1/q<a≤1/2. These are exactly
the cases where the infimum in (2)
is unattained.

For shared arrows at even q the
rule for certainty is

    4η < max(1/2−a,0),                                        (3)

allowing equality when k=1 and
0<a≤1/2. These endpoints count
actual possible errors, even when
η=0. Two candidate inputs can differ
by twice the error allowance at each
measurement. In (3) a comparison
also uses two measured arrows.
We give a sufficient condition from
(3) also for odd q, leaving its sharp
shared-arrow limit open.

For instance at q=3 and δ=1 one
cycle of three direct comparisons
can fail even with no errors. Six
comparisons suffice if each error
is below 30°. At q=10 with steady
speed, no number of direct comparisons
permits 18° error. Shared arrows
permit all error bounds below 45°
per arrow.

## What a possible collision must satisfy

For any two candidate inputs use
their difference f₁−f₂=h. Write
h_j=h(x_j), u_j=h_{j+1}−h_j, and
take d in 1,…,q−1 equal to the count
difference modulo q. Then

    Σ_j u_j=0,     |u_j|≤a,
    D_j=d/q+h_{j+k}−h_j=d/q+Σ_{i=0}^{k−1} u_{j+i},            (4)
    |D_{j+1}−D_j|=|u_{j+k}−u_j|≤2a.

The D_j are the differences of (1),
up to a common integer shift. For
each starting column l=0,…,k−1,

    Σ_{r=0}^{q−1} D_{rk+l}=d.                                (5)

Conversely for any periodic h of
class C¹ with |h′|≤2δ realize this
difference by f₁=h/2 and f₂=−h/2.
Take the second count to be a multiple
of q above δ and add d for the first.
This preserves positive speed. **Every
collision below can include residue
zero.** Thus none of the lower bounds
are avoided by asking just whether
the count is divisible by q.

For direct comparisons two inputs
allow common reports precisely when
the distance of each D_j to some
integer m_j is at most 2η. Use
midpoints along the shorter arcs.
For shared arrows the condition is
the existence of values w_j with

    |w_j|≤2η,       D_j+w_{j+k}−w_j=m_j                      (6)

for integers m_j. Indeed use w as
the difference of the two sets of
arrow errors, attainable by errors
±w_j/2 on the two waves.

### Which steps fit a smooth wave?

If a=0 the only u is zero. For
a>0, conditions Σu=0 and |u_j|≤a
in (4) suffice to realize h **except**
when adjacent steps take opposite
extreme values a and −a, including
across the end. Such neighbors would
force opposite derivatives of full
magnitude at their join.

To see sufficiency use the local
variable z=Jx−j from zero to one in
each cell. The allowed derivative
in z has magnitude at most a. On
an extreme step use constant derivative
u_j and give its two endpoints that
same derivative. Give remaining
undetermined endpoints derivative
zero. These assignments agree since
opposite extremes never meet. For
any remaining cell with endpoint
derivatives v,w put

    b=(a−|u_j|)/(4a),       c=[u_j−b(v+w)/2]/(1−b).

Run the derivative linearly from v
to c in width b, keep c until 1−b,
then run linearly to w. Its integral
is u_j and |c|≤a since |u_j|+2ba≤a.
Integrate all cells in order. The
sum condition gives a periodic h
with continuous derivative. For
limits alone one can always approach
any bounded step vector of sum zero
by scaling it slightly toward zero.

## Direct comparisons

Suppose every D_j is within distance
E<1/q of an integer m_j. There is
only one such integer at each site.
By (5) their sum in each column is
d, since the total error is below
one. Therefore these integers cannot
all agree. Across some adjacent pair
they differ by at least one. Hence

    1≤2E+2a.                                                  (7)

For k=1 use also D_j=d/q+u_j.
Some m_j is at least one and some
is at most zero. Thus

    E+a ≥ max(1−d/q,d/q) ≥ ⌈q/2⌉/q.                           (8)

This proves the lower bound (2).

When Δ=1/q take d=1 and h=0.
The separation is exactly Δ.

### A single cycle, k=1

Suppose Δ<1/q. Take d=⌊q/2⌋ and
write t=1−d/q as in (2). Put
s=min(a,t). On d cells set u_j=s.
On the remaining q−d cells set

    u_j=−s d/(q−d).

This gives sum zero. The D_j on the
first group equal 1−Δ, and on the
second group equal d Δ/(q−d).
For odd q the negative steps are
strictly smaller in magnitude and
the data are attainable. For even
q they are also attainable if a>1/2,
since then both steps have slack.

At even q with a≤1/2 they are limits.
Equality at Δ in (8) requires d=q/2.
Then every D_j must lie at one of
the two ends of [1/2−a,1/2+a] to
come close enough to an integer.
Both endpoints must occur by (5).
This forces two neighboring opposite
extremes, impossible in C¹. This
proves the equality exception in (2),
including the case Δ=0. All strictly
larger error allowances admit common
reports by approximation.

### Several cycles, k≥2

Again suppose Δ<1/q. Now take d=1.
Use rows r=0,…,q−1 of k successive
cells. Put

    s=min(a,1/2),    P=1/2−1/q,    Δ=1/2−s.

In row r use a common increment
X_r/(k−1) in the first k−1 cells
and increment L_r at the last.

| r | X_r | L_r |
| --- | ---: | ---: |
| 0 | P | s |
| 1 | P | −s |
| 2 through q−1 | s−1/q | −s |

These steps have sum zero. Since

    s>P≥1/(2q),

both P and |s−1/q| are strictly less
than s. The last cells of rows are
never adjacent, so the construction
is attainable, including equality at
a=1/2. In row r the D values in (4)
interpolate linearly between

    1/q+X_r+L_r     and     1/q+L_r+X_{r+1},

with the last row followed by row zero.
In row zero both values are 1−Δ.
In the other rows every endpoint is
zero or Δ. Thus the largest distance
to an integer is exactly Δ, proving
sharpness.

## Why shared arrows can help

Sum (6) in each column. The errors
cancel, so the integers m_j sum
exactly to d regardless of η. Once
again some neighbors differ. Hence

    1≤2a+8η.                                                   (9)

At k=1, 0<a≤1/2 and equality, a
collision would require two adjacent
u_j to differ by 2a, impossible
in C¹. This gives the sufficient
conditions in (3) even at odd q.

To prove necessity at **even** q,
put d=q/2. Take s=min(a,1/2),
E=1/2−s. In each row r use zeros
in the first k−1 cells and the
single step (−1)^r s in the last.
These add to zero by parity. The
value of D_j in row r is then

    1/2 + (−1)^r s.

Set w_j=−(−1)^r E/2 throughout row r.
The left side of (6) alternates
between one and zero, including
across the end. Thus η=E/4 suffices
to make common reports. If k≥2 these
steps are attainable. The same is
true for k=1 when a=0 or a>1/2.
For k=1, 0<a≤1/2 and 4η>E, use s
slightly below a instead and update
E=1/2−s. The steps are now attainable
and still meet the error bound. This
proves (3).

## How to read the remainder

In the direct model, if

    a+2η<1/2,        2η<1/q,

start with the first reported angle
and take the shorter step between
successive reports around the ring.
The true angle y_j in (1) changes
by at most a per site, using the two
terms in f. The shorter steps therefore
give the correct differences including
errors. Every running angle agrees
with y_j+b_j up to the same integer.
Add the q running angles at indices
0,k,…,(q−1)k. By (1) this sum
equals n plus a multiple of q with
error at most qη<1/2. Round to the
nearest integer and read its remainder.

For shared arrows use the same rule
under (3), with a+4η<1/2. The sum
is exact since the arrow errors
cancel. In either case a first
inequality at equality also works
when k=1 and a>0. Indeed the bound a
on changes in y cannot be attained
there. It would require consecutive
increments in f with opposite extreme
slopes, violating C¹.

For example at q=3, k=2 take direct
reports 300°, 330°, 10°, 30°, 50°,
0°. On the running scale the three
reports at even indices are 300°,
370° and 410°, summing to three
turns. The remainder is zero.
These reports arise exactly with
n=3 and f values in degrees of
0,−30,−60,−60,−50,−30 respectively.
All steps have slack at δ=1, so the
interpolation above gives an allowed
wave.

For direct comparisons at k=1 and
odd q, certainty can extend beyond
the shorter-step rule. Try each
remainder r=0,…,q−1. For each report
z_j take the nearest lift z_j+l_j
to r/q, with l_j integral. Test

    |z_j+l_j−r/q| ≤ a/2+η         at every site,
    |Σ_j (z_j+l_j)−r| ≤ qη.                                 (10)

The correct residue passes since
the individual increments of f have
magnitude at most a/2 and sum to
zero. The first bound is strictly
below half a turn since a+2η<t<1,
so the lifts are unique when valid.
If two residues pass, subtract the
smaller from the larger and call the
difference d. The differences m_j
of their lifts are integers summing
exactly to d, since 2qη<1. Yet

    |m_j−d/q|≤a+2η<t.

As in (8), the sum forces a value
at least one and a value at most
zero, impossible under this bound.
Thus (10) selects just the right
remainder, even in the extra range.

## Finite controls before scoring

Use one CPU, standard Python, exact
integer and fraction calculations,
no inputs or pilots. Store fractions
reduced and omit unit denominators.
Use 1 for true and 0 for false.

Take q in order

    3,4,5,6,7,8,9,10,16,19

then k=1,2,3,8 in order. Use direct
mode 0 then, only at even q, shared
mode 1. Take cases i=0,…,5 in order
in each mode. Choose a as follows
with P₀=t−1/q, using t from (2).

    0,   P₀/2,   P₀,   t−1/(2q),   t,   t+1/q.

This compares the same δ=aJ/2 in
both modes at a given row. The
error η in one mode is per comparison
and in the other per arrow.

### thresholds.csv

Give 360 rows in that order.

    q k mode i a delta limit closed exact
    d extreme opposed bad_eta graphs

Use limit for the supremum η_* of
the tolerable error, recording zero
also when certainty is impossible
even at η=0. Give flags closed for
success at η_* and exact for success
at zero. Thus exact is true if and
only if η_*>0 or closed is true.
Apply (2) or (3) with the endpoint
conventions. Include these controls.

* Use the displayed constructions at
  η_*. In direct mode take d=1 and
  the constant wave correction wherever
  Δ=1/q. In the single-cycle construction
  put the d positive cells first.
  Keep the vector u even if it is only
  a limit. Check (4) and (5), the
  maximum distance in (2) or the
  common-report identity (6), and
  the corresponding error threshold.
* Record d, the number of extreme
  cells and the number of adjacent
  opposite extreme pairs in cyclic
  order, one comparison per site.
  At a=0 give zero for both counts.
  Require opposed>0 exactly when
  closed is true.
* With no opposition use bad_eta=η_*.
  With opposition use 63a/64 instead
  of s in the construction. Update
  the shared error correction as well.
  Then bad_eta=η_*+a/128 in direct
  mode and η_*+a/256 in shared mode.
  Require an actual collision at this
  error on two waves with residues
  d and zero. Use the derivative
  interpolation before (7), checking
  endpoints, maximum derivative and
  integral in every cell. Use opposite
  half differences for the two waves
  and counts above δ as after (5).
  Compare direct reports at angular
  midpoints or use opposite arrow
  errors as in (6).

### A separate lower test on small grids

Record the number of graphs checked
for each row. Use this test for
q≤5, k≤2 with η_*>0. Put zero in
the other rows. Check **every** d
between one and q−1. Could any
collision happen at strictly smaller
error, even allowing corners?

Let m_j be the integers of the
collision test. In both modes their
sum in each column must be d. They
are zero or one on these small grids.
In direct mode

    |m_j−d/q|<ka+2η_*≤kt−(k−1)2η_*≤1

since 2η_*≤t−a, with k=1 or 2.
In shared mode use ka+4η_* in that
calculation with t=1/2. Therefore try
every column with exactly d ones.
This gives Σ binom(q,d)^k graphs
over d=1,…,q−1 for one such row.

Use variables h_j with

    |h_{j+1}−h_j|≤a.

For direct reports add

    |h_{j+k}−h_j+d/q−m_j|<2η_*.

For shared arrows add variables
l_j=h_j+w_j and use

    |l_j−h_j|<2η_*,        l_{j+k}−l_j=m_j−d/q.

Write every condition as directed
edges. An edge from x to y of cost c
means y−x≤c or y−x<c, as marked.
Use both directions for equality.
Require an impossible cycle in every
graph, with total cost negative or
zero and at least one strict edge
in the zero case. Indeed summing
along that cycle gives a contradiction.

The driver minimizes path costs by
allowing successive vertices as
interior vertices, starting with
edges and empty paths. Use ordered
pairs of the cost and the negative
number of strict edges, adding on
concatenation. Require a negative
diagonal in this order. In the checker
use a common denominator for edge
costs, multiply by that denominator
and by V+1 for V variables, then
subtract one on strict edges. A
simple cycle of positive original
cost still has positive cost since
it uses at most V edges. Hence any
negative cycle now contains a
contradiction of the original kind.
Start all vertices at zero cost.
Compute the least costs of paths
of at most i edges from any starting
vertex by appending one edge per
round and retaining any earlier
better values. Require an improvement
in round V. Without a negative cycle
one could delete repeated vertices
to get equally good paths of at most
V−1 edges.

### decoders.csv

Use all rows allowing certainty at
zero, keeping their order. Give

    q k mode i eta tested correct naive wraps

Use η=η_* if closed, 63η_*/64
otherwise. Use every residue r from
zero to q−1 with

    n=(⌊δ/q⌋+1)q+r,
    f(x_j)=(15a/32) min(j,J−j).

Check the step and speed conditions
using the interpolation with bound
a/2 for f, including constant data
at a=0. Use three error patterns
in each case. Multiply η by

    1,      (−1)^j,       (−1)^⌊j/k⌋

respectively. Use these as b_j in
direct mode and as e_j in shared
mode, comparing the individual
reports to the true angles modulo
one. For each of the 3q tests write
each report in [0,1).

Use (10) at k=1 on all direct tests
with odd q. Use the shorter steps
otherwise, including the shared
cases. Require 3q correct recoveries.
Check also the exact six-angle
example after (9) separately in both
programs. For a control, sum the
reported numbers directly at indices
0,k,…,(q−1)k and round to the nearest
integer, without tracking the steps.
Record the number of correct residues
from this rule in naive. Record in
wraps the number of tests with any
reported pair of adjacent sites
more than 1/2 apart in ordinary
absolute difference, including the
last and first sites. Count repeated
patterns with multiplicity.

### Forecasts and replay

Predict

* 250 decoder rows, with success
  at η_* in 10 direct and 20 shared
  rows,
* the shared limit strictly above
  the direct limit at exactly 28 of
  the 120 matched pairs, counting by
  the numeric limits alone,
* 1,872 impossible graphs with both
  methods and no failures of (4),
  (5), smooth interpolation on the
  actual witnesses, or recovery,
* at least one wrap and at least
  one wrong naive answer on **every**
  decoder row.

The last tests concern these finite
examples. The analytic results use
neither the assumed error patterns
nor the choice of f in that table.

In addition to the two graph methods,
the driver uses rational increments
and the sliding sums (4), with
separate conditions on each cell
of the interpolation. The checker
constructs the sampled values by
accumulation. It uses differences
at distance k, including wraparound,
and verifies the derivative areas
by trapezoids. It checks (2)–(3)
from the neighboring and column
bounds, comparing (8) at all d in
the single-cycle direct case. Test
the opposing extremes directly.
For recovery the driver uses centered
remainders. The checker compares
integer shifts, including both nearest
choices at a tie. Reject a candidate
if a nearest tie fails (10).

Check all rows, headers, order,
controls and forecasts by default,
with extra reporting under `--details`.
Preserve all misses, including ties
on strict tests. Mark claims affected
by any failed control or disagreement
unresolved. Aim for seconds to a
minute per program.
