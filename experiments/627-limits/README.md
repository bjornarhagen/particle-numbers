# 627 · Can any calibration rule tell the peaks apart?

**One missing training label can
turn guaranteed recovery into an
exact ambiguity.** With unknown phase
origin, a clock trained through peak
16 can distinguish peaks 17 through
511 in one tested regime. Lose the
sample at 16 and peaks 55 and 511
can produce identical observations,
including all surviving training data.
Losing a known interior sample changes
no worst-case guarantee.

This is a sharp limit for the ideal
linear marker in [600](../600-beats/).
It applies to every decoder using
the specified data. The nonlinear
launch of [605](../605-counter/) has
its own dynamics and requires a
different error analysis.

## What the reader receives

Measure phase in turns modulo one.
One run uses a fixed origin β and
one fixed frequency ratio w. At
peak i the reported phase is

    β+i w+eᵢ,    |eᵢ|≤ε,    |w−w₀|≤δ,    w₀=√(5/2).

Errors can be chosen adversarially
at every reading. The origin is
either known or completely free.
The reader receives labeled training
samples from a subset of 0,…,L,
then one phase at an unknown label
between L+1 and N−1. No information
on elapsed time or the number of
intervening cycles accompanies it.
Training labels and the finite range
are supplied.

Let a,b be the first and last
training indices, a<b. Assume
2bδ+4ε<1, which holds in all
tests. Write ‖x‖ for distance to
the nearest integer. For candidate
labels n>m>L let d=n−m.

**Some training data and query
can agree for both labels exactly
when ‖d w₀‖≤R**, where

    R = dδ+(m−b) min(2δ,4ε/(b−a))+4ε    for free β,
    R = dδ+ m    min(2δ,2ε/b)    +2ε    for known β.

The signed margin is ‖d w₀‖−R.
All margins must be strictly positive
for guaranteed identification. At
zero, the two closed error intervals
can touch. A nonpositive margin only
requires a tie for **some** records.

## Why the bound is sharp

Take two possible slopes w₀+x and
w₀+y, with |x|,|y|≤δ. Write z=x−y
and r for the difference of origins.
A training reading can agree at i
if the distance of r+iz from an
integer is at most 2ε. Use an
integer shift of free r to center
the first such interval at zero.
The rest must use that same integer,
since the change is ≤2bδ<1−4ε.
With known origin take r=0, using
the same bound from index zero.
Thus compatibility reduces to

    |r+a z|≤2ε,    |r+b z|≤2ε.

The endpoints imply all intermediate
constraints by linearity. This
argument concerns possible common
records of two histories. Additional
data can refine the estimate for
one particular history.

At the query, the nominal difference
d w₀ can shift by

    d x + m z + r

and another ±2ε from the query errors.
The feasible shifts fill a symmetric
interval by convexity and symmetry.
For free β rewrite the expression as
d x+(m−b)z+(r+bz). Here z is at
most min(2δ,4ε/(b−a)). Simultaneously
maximize all terms by using this
value, x=δ, y=δ−z and r=2ε−bz.
For known β take r=0, x=δ and
z=min(2δ,2ε/b). This gives exactly R.

If the interval reaches the required
integer, interpolate from zero shift
toward the appropriate endpoint.
Split each required reading difference
equally between the two errors with
opposite signs. This constructs two
admissible runs with exactly the same
observations. A randomized decision
can give no certainty either.

### When recovery is possible

Test consistency with each possible
label. With free origin subtract
the first training phase and the
nominal increment (i−a)w₀. Lift
each residual to its nearest signed
turn in [−1/2,1/2). The correct
lift has absolute value at most
bδ+2ε<1/2. With known origin
subtract β+iw₀ instead. Thus
training gives linear inequalities
in the slope correction and, if
free, the corrected first phase.
The latter is the true phase at a
minus the measured phase there,
bounded by ε on the chosen lift.

Intersect the strips and bound each
candidate's possible lifted query
by minimizing and maximizing a
linear function over this polygon,
then adding ±ε. Check whether the
reported phase has any integer
translate inside. With positive
margins exactly one label survives.
The reader needs the labeled samples
or the feasible polygon, the slope
range, phase units and a scan over
possible labels. A simple polygon
representation costs O(L) storage
and scanning its vertices costs
O(LN) work after training. Rounding
and clock errors must fit into the
assumed phase budget.

## The lag of 456

The repeated near-tie in 600 has
an exact explanation,

    721²−(5/2)456²=1,
    721/456−w₀=1/[456(721+456w₀)] < 2·10⁻⁶.

Whenever the allowed slopes include
721/456, labels 456 apart can have
identical true phase. This holds
even with exact calibration, known
origin and no query error. For the
linearized triangle

    w²=(1+k)/(1−2k).

Substitution gives k=311905/1247618,
above 1/4 by 1/2495236. This lies
inside 600's detuning **range**.
The discrete list of tested couplings
does not include that exact value.

### A labeled erasure changes the answer

Take L=16, N=512, δ=10⁻⁷ and
ε=.00016 turns. All comparisons
keep the query range 17,…,511.
The worst lag is 456. For fixed
lag the radius is largest at the
latest pair, here m=55,n=511.

| Origin | Training | Smallest signed margin in turns, rounded down | First ambiguous larger label |
| --- | --- | ---: | ---: |
| Free | 0…16 | .000000081609512 | None |
| Free | 1…16 | .000000081609512 | None |
| Free | 0…15 | −.000000118390488 | 511 |
| Known | Any of those three | .000316881609512 | None |

For the free origin, z can reach
2δ in all three cases. The last
index b then matters even though
the first does not. Losing index 16
adds 2δ to R. These tiny margins
are differences of allowed phase
intervals. A calibrated system
needs explicit slack for uncertainty
in those error limits.

## A missed peak with unknown index

Suppose exactly one training index
from 0,…,L is missing. Only the
order and number of surviving data
are known. For the tested budgets
the nominal phase increments w₀
and 2w₀ differ modulo one by more
than 3δ+4ε. A double step therefore
locates an interior deletion. With
known origin even the first reading
separates a missing index zero
from the other possibilities.

If all steps are single and the
origin is free, missing zero or
missing L is indistinguishable.
In fact, take any admissible slope
w. One history starts at training
index 1 with origin β. The other
starts at index 0 with origin β+w.
Their L remaining training readings
agree in order with no errors.
Even the query agrees at labels
n and n−1 respectively whenever
both are allowed. Thus an unlabeled
loss can defeat every decoder
for a range containing neighbors.
An external time reference or
a known endpoint changes this
observation model.

## Independent checks

All [predictions](PLAN.md) passed.
Of the [864 labeled cases](tests.csv),
127 with free and 111 with known
origin admitted a tie. The critical
lags were 456 in 432 cases, 265 in
324 and 191 in 108. Increasing L
also shortens the query range here.
An improvement can come simply
from excluding a troublesome lag.
The [128 alignment tests](controls.csv)
found eight cases with two possible
missing indices, exactly the free
origin endpoint deletions.

The [driver](limits.py) evaluates
the radius directly and bounds the
radicals by integer square roots.
The [checker](check.py) intersects
triples of active planes for x,y,r,
checks every training constraint and
computes the maximum shift over all
vertices with rational arithmetic.
A bounded nonempty polytope has
extrema at vertices, including in
the degenerate cases. At fixed d
the maximum over vertices is convex
in m and largest at an endpoint.
For lags admitting ties the checker
also scans individual pairs up to
the first. It brackets the frequency
by bisection and independently
checks the downward rounding. The
alignment replay compares every pair
of candidate deletion schedules.

    python run.py 627
    python -B experiments/627-limits/check.py --details
