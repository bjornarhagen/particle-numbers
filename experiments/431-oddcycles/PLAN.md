# 431 · When three comparisons share their errors

Take a wave that turns at uneven
speed. At three equally spaced
places, compare each arrow to the
next. Each comparison uses two arrows
and **each arrow is used twice**.
What angle error at an arrow can we
tolerate if we want the remainder
on division by three?

At a speed error of half a turn per
lap we predict a sharp distinction.

* With three sites, even 30° per
  arrow can hide the remainder.
* With six sites, comparing each
  arrow to the one two places ahead,
  30° per arrow is safe.
* At any strictly larger angle error
  both can fail.

We predict exact limits for this
triangle test with any number of
equally spaced triples. We also
give a formula for a single cycle
of any odd length, a range where
odd and even lengths behave alike,
and a finite rule for the other cases.

## Model and predictions

Use the [shared arrows of 426](../426-residues/PLAN.md#two-measurements).
Angles are in turns, positions in
laps. Take odd q≥3 and k≥1, both
integers. At sites j/J with J=qk
observe only

    z_j = n/q + f_{j+k}−f_j + e_{j+k}−e_j     modulo one,     (1)

with f_j=f(j/J). Subscripts wrap.
The unknown count n is any positive
integer. The real function f is C¹
of period one, |f′|≤δ and n+f′>0.
The unknown starting direction has
canceled. Each site has one error
|e_j|≤η, reused with opposite signs.
Assume exact sites and unrestricted
processing. Require certainty in
reading n modulo q. The same limits
will hold for just testing divisibility.

Write

    a=2δ/J,       E=4η.

Our boundary E_* is the infimum E
at which two residues can give the
same reports. Certainty holds below
it and fails above. Call the endpoint
closed if certainty still holds there.

**For q=3** we predict

    E_* = max(0, 2/3−a)                             for k=1,
          max(0, 1/2−a, 2/3−(1+k/2)a)              for k≥2.    (2)

The only closed endpoints are k=2
with 0<a≤1/6. For k=2 and 0≤δ≤1/2
the limit agrees numerically with
k=1. Both give 60(1−δ) degrees per
arrow. The exact endpoint separates
them as soon as δ is positive.

**For k=1**, take d=1,…,q−1.
At lengths L=1,…,q−1 use
r_L=frac(Ld/q), omitting zero
fractions. Write

    P_d=max_L (1−r_L−La),      N_d=max_L (r_L−La),
    B_d=max(0,P_d,N_d),        E_*=min_d B_d.                  (3)

We predict a closed endpoint exactly
when a>0 and **every** minimizing d
has P_d=N_d=B_d. For example, at q=5
and a=1/5 the predicted limit E_*=2/5
allows equality. The two active
lengths point in opposite directions.

## Reduce the question to sampled differences

For a collision let d be the difference
of counts modulo q, in 1,…,q−1.
Take differences h of the two f lists
and differences w of their errors.
Write Y=h+w and u_j=h_{j+1}−h_j.
The necessary conditions are

    |u_j|≤a,        |w_j|≤E/2,
    Y_{j+k}−Y_j=m_j−d/q     with m_j integral.                  (4)

The m_j sum to d in each column
j=l+rk, r=0,…,q−1, for fixed
0≤l<k. In particular some neighboring
m_j differ. Subtract their equations
in (4). The two changes in h cost
at most 2a and the four errors at
most 2E in total. Thus

    E≥1/2−a.                                                   (5)

For sufficiency when a>0 disallow
neighboring u values +a and −a
in either order, also across the end.
Such a pair would force opposite
derivatives at the join. These are
the only extra restrictions by
[426's interpolation](../426-residues/PLAN.md#which-steps-fit-a-smooth-wave).
At a=0 simply use constant h.
Use f values ±h/2, site errors ±w/2
and counts n₀+d,n₀ where n₀ is
a multiple of q above δ. The two
waves have positive speed and give
the same reports. This always gives
a collision involving residue zero.

Call (4) alone the relaxed test.
Whenever it passes, all strictly
larger error budgets give actual
collisions. Indeed replace h by
(1−ε)h and keep Y fixed for small
positive ε. The errors increase by
at most ε max_j |h_j|. The steps
now have slack when a>0.

### A pair at exactly 30°

At δ=1/2 use q=3, k=1. Take n=4
with the following lists in degrees.
Take n=3 with the negatives of both
lists.

| Quantity | Site 0 | Site 1 | Site 2 |
| --- | ---: | ---: | ---: |
| f | 0 | 60 | 30 |
| Error at the site | −30 | 30 | 0 |
| f plus error | −30 | 90 | 30 |

The f steps for the first count
are 60°, −30°, −30°. This permits
continuous speed because only the
first step reaches the bound.
At four turns add the successive
changes 120°, −60°, −60° of the
last row to 480°. At three turns
subtract those same changes from
360°. In both cases the reported
angles are **240°, 60°, 60°**.
The error at site 1 contributes
positively to the first reading
and negatively to the second.

## One cycle

Let k=1. For each length L used in
(3), the differences Y_{i+L}−Y_i
have fractional part 1−r_L. They
sum to zero over i. There is both
a positive value, at least 1−r_L,
and a negative value, at most −r_L.
Since (4) bounds the magnitudes by
La+E, we need E≥B_d.

Take the particular values

    Y_j=frac(−jd/q).

Every difference at length L now
equals 1−r_L or −r_L, or is zero
if r_L=0. We construct h with slopes
bounded in the two directions by
possibly different costs c₊,c₋.
The upper bound on a forward step
is c₊. The upper bound on its
negative is c₋. Set E=B_d and
use c₊=c₋=a at first. Then

    Y_{i+L}−Y_i ≤ E+Lc₊,
    Y_i−Y_{i+L} ≤ E+Lc₋.                                     (6)

These suffice. Let C(i,j) be the
smaller of the forward and backward
costs of going from i to j around
the ring, with C(i,i)=0. Use

    h_j = min_i [Y_i+E/2+C(i,j)].                            (7)

The i=j term gives h_j≤Y_j+E/2.
Each term is at least Y_j−E/2 by
(6). For the step bounds, follow a
minimizing route by one more step.
It can only cost less to use the
minimum at the new site. Hence (4)
holds with w=Y−h.

### Which equalities are possible?

If a=0 the constant h works. When
a>0 and P_d<E, decrease c₊ slightly
in (6) and (7). For example use

    c₊=a−min(a/2,(E−P_d)/(2q)).

Zero fractions still satisfy (6).
This rules out any step +a while
retaining all the required bounds.
When N_d<E we can instead decrease
c₋ with the same formula using N_d.
In either case we obtain a smooth
collision.

Now suppose both P_d and N_d equal
E and a>0. In **any** proposed
collision choose i with Y_i greatest.
Take lengths L and L′ attaining
P_d and N_d. The difference
Y_i−Y_{i−L} is positive, since the
fraction is nonzero. It is at least
1−r_L=E+La. This uses up the full
allowance, forcing the h step into
i to be +a. The difference
Y_i−Y_{i+L′} is likewise at least
r_{L′}=E+L′a, forcing the h step
out to be −a. These cannot meet.
This proves (3) and the endpoint rule.

For q=5 and a=1/5 take d=2.
The incoming length one forces 3/5.
The outgoing length two forces 4/5.
Both give E≥2/5 with opposite
extreme steps at equality. Lengths
three and four give weaker bounds.
Replacing d by 3 exchanges the two
directions. The other choices 1 and
4 require E≥3/5 already at length one.
Thus even exactly 36° per arrow
permits certainty.

For q=3 take d=1 by exchanging the
two waves if necessary. Then
P_d=2/3−a and N_d=max(1/3−a,2/3−2a),
strictly smaller for a>0. This gives
the first line of (2).

## Several triples

Let q=3, k≥2, again taking d=1.
Set b=1/(3k). For a≥b the larger
nonconstant bound in (2) is (5).
Consider 0≤a≤b and suppose
E≤2/3−(1+k/2)a. Write

    D_j=1/3+h_{j+k}−h_j,     |D_j−m_j|≤E.

All D_j are in [1/3−ka,1/3+ka],
inside [0,2/3]. Thus m_j is zero
or one and each column has a single
one. Somewhere around the ring
m_j=0 and m_{j+1}=1. Then

    D_{j+1} ≥ 1−E,
    D_j ≤ E−(1/3−ka).

Indeed the three D values in the
column of j sum to one. The site
with m=1 already needs at least
1−E. The other site with m=0 needs
at least 1/3−ka. Subtract the
displayed bounds and use (4),

    2a ≥ u_{j+k}−u_j = D_{j+1}−D_j ≥ 4/3−ka−2E.

This proves the remaining bound
E≥2/3−(1+k/2)a. At equality with
k=2 and a>0 we have u_j=−a and
D_j=1/3. But D_j=1/3+u_j+u_{j+1}
forces the following step to be +a.
This proves the closed case in (2),
including the six sites at δ=1/2.

### Achieve the limits

Use (4) with d=1 and m=1 in the
first row of k sites only. First take
a≥b and s=min(a,1/2). Put the same
step X_r/(k−1) in the first k−1
cells of row r, followed by step L_r.

| Row r | X_r | L_r |
| --- | ---: | ---: |
| 0 | 1/6 | s |
| 1 | 1/6 | −s |
| 2 | s−1/3 | −s |

For a<b use the table at s=b and
multiply **all** steps by a/b.
Take h₀=0 and accumulate the steps
to get h. They sum to zero. At
s≥b the table fits the bound s since

    1/6 ≤ (k−1)b,       |s−1/3| ≤ (k−1)s.

In row 2 the internal steps are
strictly below s in magnitude unless
s=b, when they are −s. They agree
in sign then with both neighboring
last steps. In rows 0 and 1 equality
of internal steps with s requires
k=2 and s=b. After any scaling,
opposing extremes therefore occur
exactly in the predicted closed case.

In the unscaled table the D values
in each row vary linearly with the
column. Their endpoints are

    1/3+X_r+L_r    and    1/3+L_r+X_{r+1}

with rows taken cyclically. Row
zero gives the constant 1/2+s.
The other rows stay nonnegative.
When scaling the table, D interpolates
between 1/3 and the values at b,
so the first row becomes

    1/3+(a/b)(1/6+b)=1/3+(1+k/2)a.

Thus in each column the first value
is 1−E_* and the other two are
nonnegative with sum E_*. For
l=0,…,k−1 set

    w_l=−E_*/2,      w_{l+k}=E_*/2,
    w_{l+2k}=E_*/2−D_{l+k}.                                  (8)

These satisfy (4) including the
wrap to row zero. This proves (2).

## Other odd cycles

At a=0 every column already needs
the bound (3) at a=0. For a given d
write p for the number of distinct
fractions frac(rd/q) as r varies.
They are 0,1/p,…,(p−1)/p, so B_d
is 1−1/p. This is attained at any k
by repeating each value in the
one-cycle construction k times
consecutively. Take the minimum over
d. Odd q excludes p=2, the alternation
that makes the bound (5) exact at
zero speed error for even q.

For q≥5, k≥2 there is also an
explicit range where the even and
odd answers agree. Namely if

    a > (1/2−1/q)/(k−1),

then E_*=max(0,1/2−a) with a
collision at equality. Use the
[many-row table from 426](../426-residues/PLAN.md#several-cycles-k2)
with d=1, s=min(a,1/2), and
X₀=X₁=1/2−1/q. All other X values
are s−1/q. The last steps are s
in row zero and −s elsewhere.
Now X₀<(k−1)s and ks>1/q, so each
internal step has strict slack.
The steps sum to zero. With
D_j=1/q+h_{j+k}−h_j the same linear
endpoint calculation as above gives
1−E_* in row zero and nonnegative
entries of total E_* below it in
each column. As in (8) start w at
−E_*/2, rise to E_*/2, then subtract
each remaining D in order. Hence (4)
holds and the lower bound (5) is sharp.

### A finite rule for every q and k

We give a potentially expensive exact
test even outside these formulas.
At fixed a it suffices to consider
E≤1 by the constant h construction
at a=0. Try all d in 1,…,q−1 and
all integer lists m with column sums
d and |m_j−d/q|≤ka+1. These are
necessary by (4).

Use a directed graph with variables
h_j,Y_j as vertices. A directed
edge v to w of cost c means w−v≤c.
Use (4) in these forms,

* two opposite edges of cost a on
  each neighboring h pair,
* two opposite edges of cost E/2
  between h_j and Y_j,
* from Y_j to Y_{j+k} cost m_j−d/q
  and back at the negative cost.

For a fixed list all simple cycle
costs must be nonnegative. This
also suffices. With no negative
cycle, the minimum path cost to
each vertex, starting anywhere
with cost zero, gives one feasible
assignment. Minimum costs exist
by removing cycles, and appending
an edge proves the required bounds.
Every cycle cost is affine in E
with nonnegative slope. The feasible
E values in [0,1] form a closed
interval ending at 1, or the list
is impossible. Use the least left
endpoint among all feasible lists.
By the relaxation argument after
(5) this is exactly E_*.

For a>0 at that endpoint consider
each list attaining it. An edge of
cost c from v to w forces equality
precisely when the least cost from
w back to v is −c. Indeed the
return path then forces w−v≥c.
Otherwise take shortest costs
starting at w alone. This is feasible
since all vertices are reachable.
It has w−v<c. Averaging such assignments
over the unforced edges gives strict
slack on all of them at once. Hence
a smooth collision exists for that
list unless adjacent h steps are
forced to opposite extremes. At
a=0 a feasible list always suffices.

The same graph gives a decoder.
Try each residue r=0,…,q−1 for
the observed reports z_j in [0,1).
Use f and f+e in place of h and Y,
with costs a/2 on neighboring f
values and η between the lists.
Use exact increments

    z_j+l_j−r/q

for f+e. Try all integer shifts l_j
making their magnitudes at most
ka/2+2η. Test feasibility and smooth
joins as above. A passing candidate
is realizable since we can take n
of that residue above δ. In a
certainty region exactly one residue
can pass on any valid reports.

## Finite controls before scoring

Use standalone standard Python,
one CPU and exact integers and
fractions. No input files, random
choices or pilots. Use fractions in
lowest terms, with unit denominators
omitted. Use 0 and 1 for false and true.

### cycles.csv

For q=3,5,7,…,25 and i=0,…,2q in
that order take k=1 and a=i/(2q).
Give 348 rows with

    q i a delta limit closed exact winners d P L N M
    opposed bad_eta graphs feasible smooth

Here limit is η_*=E_*/4, even at
E_*=0. Give closed as defined before
(2). Give exact for certainty at
zero error, i.e. limit positive or
closed. Give the number of minimizing
d in winners. Choose the least
minimizing d allowing an actual
collision at the limit, or just
the least minimizing d if closed.
Use P,N from (3) at that d, and
give their respective **least**
maximizing lengths L,M.

Build Y and h from (6) and (7) at
that d. When a>0 decrease c₊ by
the given formula if P<E_*, else
decrease c₋ if N<E_*.
Use this witness in the checks below.

### collisions.csv

Take q=3,5,7,9,15 and k=2,3,4,8,32
in that order. Within each pair take
i from zero up in the following lists.

* At q=3 take seven δ values
  0, 1/4, 1/2, 3/4, 1, 3k/4 and
  (3k+1)/4. Use the steps in the
  proof of (2) and the errors (8).
* For the other q write
  T=(1/2−1/q)/(k−1). Take four a
  values 0, (T+1/2)/2, 1/2 and
  1/2+1/q. At zero use the least
  minimizing d from (3) and set
  Y_{rk+l}=frac(−rd/q), h_j=E_*/2.
  Otherwise use d=1 and the table
  in the proof for a>T, with h₀=0.

Give 115 rows with

    q k i a delta limit closed exact d direct
    opposed bad_eta graphs feasible smooth

Use the same conventions as for
single cycles. For direct give
the numeric limit per comparison
of [426](../426-residues/PLAN.md#predictions),
min(1/q,max(0,1/2−a))/2.
Compare numeric limits separately
from endpoint success.

### Witnesses in both tables

Check (4), including the column
sums, and max |w_j|=E_*/2. Count
opposed as the number of neighboring
steps +a and −a in either order,
including across the end. At a=0
use zero. Require a positive count
exactly for the closed endpoints.

If opposed is positive, set
c=(max h+min h)/2. Replace h_j by
(63h_j+c)/64 keeping Y fixed.
Otherwise keep the witness unchanged.
Write bad_eta for half the maximum
absolute w after this operation.
Require bad_eta>limit for the closed
rows and equality on all others.
Check smooth feasibility by the
step criterion, (4) at this error,
positive speed by the choice
n₀=(⌊δ/q⌋+1)q, and equality modulo
one of the actual reports (1) at
n₀+d and n₀ with opposite half
differences. Also check the separate
three-site example and the five-site
opposite bounds above in both programs.

### Exhaust the small graphs independently

In cycles.csv use all q≤9. In
collisions.csv use q=3, k≤4,
i=0,…,4. Here ka+E_*≤1, so (4)
requires m_j in {0,1} even at E_*,
since 0<d/q<1. For these rows
give three counts, and use zeros
for them on all other rows.

* graphs counts **all** lists over
  1≤d≤q−1 with exactly d ones
  in each column.
* feasible counts those passing (4)
  at E_*. Require at least one. If
  E_*>0 require each such list to
  have some forced equality on an
  edge between h and Y. This rules
  out all collisions at smaller E.
* smooth counts feasible lists
  without neighboring forced opposite
  extreme steps for a>0. At a=0 use
  all feasible lists. Require this
  count to vanish exactly when closed
  is true.

Enumerate each list once. In the
driver use subsets in each column
and the graph from (4). Compute all
minimum costs by allowing successive
vertices as interior vertices. Check
the diagonal for contradictions and
the return costs for forced bounds.

In the checker inspect every bit
string of length J for equal nonzero
column sums below q. Use the same
inequalities but start every vertex
at zero and relax one edge per round
as in [426](../426-residues/PLAN.md#a-separate-lower-test-on-small-grids).
Here keep non-strict costs unchanged.
An improvement in round 2J means
infeasibility. Otherwise take the
final values and keep only those edges
at equality for this assignment.
By reachability in the retained graph
test whether each retained edge lies
on a retained cycle. This identifies
exactly the forced equalities. Indeed
a zero-cost cycle has every edge
tight, and any cycle of tight edges
has zero cost by summing along it.
In both routines integer scaling by
a common denominator is allowed.

### Forecasts and replay

Predict the following.

* Exactly 180 rows of cycles.csv
  and 65 of collisions.csv permit
  certainty at zero error.
* Among the one-cycle tests q=3
  gives no closed row. For each
  larger q the **last** closed row
  has i=q−3. At q=13 predict at
  least four closed rows, including
  i=1,2,4,10.
* In collisions.csv exactly two
  rows are closed. The shared limit
  is above the direct limit on 25
  rows and equal on 56. Predict a
  positive tie at q=9, k=8, i=1.
* All witnesses pass. All 13,122
  small graphs agree between checks,
  requiring the three counts to agree
  on every row.

Use (3) and (7) directly in the
driver. In the checker take the list
of fractions frac(−jd/q) at every d
and compute the largest increase
and decrease at each cyclic shift.
Ignore shifts with all values equal.
Apply the costs in (6) to these
extrema. Obtain h by starting from
Y+E_*/2 and relaxing both neighboring
step costs through q−1 rounds.
For the multiple cycles let the
driver accumulate steps and use
the row recursion of (8). In the
checker generate h directly from
the row starts and linear internal
steps. Start each column of Y at
its first h minus E_*/2 and advance
by m−d/q, with m=1 only in the
first row. At zero for q≥5 use
the separate repeated fractions
specified for those rows.

Check every header, row, order,
entry, control and forecast by
default, with additional reporting
under `--details` in the checker.
Preserve all misses including ties
on strict forecasts. Mark any claim
depending on a failed control or
disagreement unresolved. Aim for
under a minute per program.
