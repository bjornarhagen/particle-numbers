# 374 · Can one grid do well on both lists?

[368](../368-transfer/) found that every
eleven-bin setting perfect on its training
list scored below half on the next list. The
rule called every unused bin prime. Can another
choice on empty bins rescue it? Are the same
counts always wrong? How much of that perfect
score must we give up to do well on both?

## Two ranges, one instrument

Use [368's lists and scoring](../368-transfer/PLAN.md#freeze-the-rule-on-30-examples).
Range A runs from 128 through 255, range B from
256 through 511. Cross out multiples of 2,3,5,7.
Keep 23 primes and seven composites in A and
43 primes and 15 composites in B. In each range
average the two rates of correct classification,
giving the two labels equal weight.

At position x in laps and shift τ in bin widths
the observation is

    floor(11 n x + τ) modulo 11.

Allow every real x,τ and every assignment of
two labels to eleven bins. Keep all three
choices fixed across both ranges. We know
**both** lists when choosing them. This is an
optimization on the given counts. Any test of
the resulting camera on unseen counts would
require separate data.

1. Among settings perfect on A, compute the
   full set of predictions on the 58 counts
   of B. Do this both with 368's prime default
   and with every possible completion of the
   unused bins.
2. Without requiring a perfect score, find
   every pair of scores that cannot be improved
   on one range without losing on the other.
   This is the Pareto frontier. Choose one
   camera maximizing the lesser of the two
   scores. Also find the best possible A
   score with B at least 1/2.

### What could explain the failures?

For any collection of perfect A settings count
the u primes and v composites in B that **every**
one of those settings gets wrong. Then the
balanced score on B of each member is at most

    1−(15u+43v)/1290.                                       (1)

If this is strictly below half we have a common
reason for failure. Otherwise we will also look
within each way of grouping A's counts into
bins. That grouping forgets the names and order
of the bins. Within each group the 30 counts
have precisely the same equivalence relation
of being observed in the same bin. Different
groups may give the same predictions in B.

We will report whether (1) suffices globally,
only after grouping, or still leaves cases
unexplained. The exhaustive score bound applies
even if the errors move around. A failed common
error test would leave the search for such a
shared explanation open.

## Reduce the continuous choices

Every count is odd. Write u=(n−129)/2, a
distinct integer between 1 and 191 for each
of the 88 counts. Write

    22x=j+y,        t={11·129 x+τ},       0≤y,t<1.

The bin, up to a common rotation of its index,
is floor(u(j+y)+t) modulo eleven. Hence we
can reduce 22x modulo eleven. Negating 22x
and t reverses bin order up to a rotation
away from edges. Every assignment on edges
also occurs in an open region by increasing t
slightly and then moving x, as in 368. Both
the scores and the grouping on A ignore bin
names. We therefore need only

    0<j+y<11/2.

Use j=0,…,4 over 0<y<1 and j=5 over
0<y<1/2. The following search omits rational
vertices because their assignments also
occur in open regions.

Partition y at all reduced fractions of
denominator at most 191, including 0, 1/2
and 1. Use the mediant (a+c)/(b+d) in each
eligible interval between neighbors a/b,c/d.
The floors at t=0 and the order of changes
at t={−u y} are constant in the interior.
Indeed any change in order requires (u−u′)y
integral, and a wrap requires u y integral.
All 88 times are distinct and strictly inside
(0,1) for each such mediant.

At each position sweep the 88 events. At its
event a count moves one bin forward. Evaluate
right after each event. The initial gap at zero
is equivalent to the final gap before one by
a common rotation of names. Thus these 88
assignments suffice.

### An independent sweep through crossings

The driver uses the [Farey recurrence of 362](../362-arcs/PLAN.md#search-the-continuum-without-angle-rounding)
and every event just described. The checker
lists reduced fractions by coprime pairs. At
the left vertex a/b it uses the t=0 floors
there and sorts by

    ( (−u a) modulo b,  −u ),

replacing a zero first component by b. This
is the order immediately on the right, since
event times decrease at speed u. Changes with
equal first component form a block.

At a=0 use all 88 events. At any other left
vertex the checker need only evaluate gaps
**inside** those blocks. It still moves every
count to maintain the correct bins. Indeed the
gap following the last event in a block has
positive length at the vertex, on the t circle
up to a rotation of bin names. Choose a point
strictly inside it. Its assignment persists
to the left, so was already covered earlier.
This includes a block crossing the t seam,
and a single block occupying the entire event
list. The only new possibilities occur between
events that coincided at the vertex. Equivalently
the assignment after the event of u can first
occur there only if another offset u′<u has
(u−u′)a/b integral. We will use increasing
position and event order for both searches.

## Collect the possible failures

Whenever A can be perfect, each bin holds
at most one label from A. That label forces
its decision if occupied. For empty bins
take prime first, then allow both decisions.
Record the subset of B called composite as
a bit mask in increasing count order. Union
over all such cells and deduplicate, separately
for the default and for all completions, both
globally and within each grouping on A.

Identify a grouping by the increasing tuple
of nonzero masks of the A counts in each
bin, using bit zero for the first count in
increasing order. The driver uses subsets
of the empty bins and the checker can use
all binary decision tables compatible with A.
Use the union and intersection of B predictions
to find common errors. Equivalently intersect
the sets of wrongly classified counts.

## Build the frontier without trying every table everywhere

Use integer losses

    e_A = 7 times wrong primes + 23 times wrong composites,
    e_B = 15 times wrong primes + 43 times wrong composites.

The scores are 1−e_A/322 and 1−e_B/1290.
For each assignment of counts to bins, bound
the two losses below by choosing the best label
in each bin independently for **each range**.
These minima can be updated in constant time
per event since only two bins and one range
change. The two minima need not be attainable
together.

Store the best B loss seen at or below every
integer A loss budget 0,…,322. This array
starts above all possible losses. If the pair
of lower bounds is already matched or beaten,
skip the assignment **for the frontier only**.
No completion can give a new frontier pair.
In particular continue collecting possible
failures whenever the A loss bound is zero.

For the driver start with all bins calling
prime, giving losses 161 and 645.
Changing a bin to composite adds

    (7 P_A−23 C_A, 15 P_B−43 C_B),

where P and C with subscripts are bin counts
on the two ranges. Take the change if both
coordinates are nonpositive with at least one
strict. Leave the answer prime if both are
nonnegative. Either choice could work at
zero in both coordinates. Prime gives the
smaller mask below. Enumerate the two choices
at all remaining bins. For the checker count
the two kinds of mistakes directly, building
tables recursively and using the sum of the
independent minima of all unassigned bins
as a lower bound. Eliminate a branch only
if its bound is already matched or beaten.

Insert a feasible pair by lowering every
eligible array entry where it improves the
value. At the end take just the first finite
value and every strict decrease as the A
budget increases. These and only these are
the nondominated pairs. For any feasible pair
the best B loss is no larger at its A budget.
If this value was already reached at a smaller
A budget the pair is dominated.

### Save a reproducible camera for each pair

Order the events by increasing j+y, then by
increasing t. Use the earliest event producing
each frontier pair. Among tables there prefer
the smallest integer mask of composite answers
in the temporary bin names floor(u(j+y)+t)
modulo eleven, using bit zero for bin zero.
Process masks in this order or retain the
smallest at that event before finalizing a tie.
The checker's omitted gaps cannot be first
occurrences by the argument above.

For a witness take y at that interval's mediant.
Take t halfway between the chosen event and
the next, using 1 for the end of the last gap.
Return to physical coordinates

    x=(j+y)/22,       τ={t−11·129 x}.

If h=floor(t−11·129 x), a temporary bin k
becomes k−h modulo eleven. Save the mask
in those **physical** names. Check each
witness afresh with the physical formula.
For the camera maximizing the lesser score
break ties by the larger sum of scores, then
the larger A score. The remaining tie is the
same score pair and already settled above.
The midpoint convention keeps each count
off a boundary. We do not optimize position
tolerance in this study.

## Checks and forecasts before scoring

Use standard Python integers and fractions
with no pilots or input tables. Cross out
multiples for the driver. Use individual
classroom tests for the checker. Compare all
fields, order and both counts of rows. Keep
each miss, counting equality on a strict
forecast as a miss. Disagreement leaves the
affected claims unresolved.

* In `tradeoffs.csv` save a row per frontier
  pair in increasing A loss. Give both integer
  losses, A and B scores, the lesser score,
  x, τ, the physical integer mask and two flags.
  The first is 1 for the selected compromise
  and the second 1 for the first pair with B
  at least 1/2. Use 0 otherwise.
* In `failures.csv` use group zero for the
  global comparison. Then number the groupings
  on A from one in lexicographic order of their
  tuples. For each group give two rows, default
  first and all completions second. Save group
  number, option (0 default, 1 all), occupied
  A bins (0 for the global row), number of
  distinct B prediction vectors, number of
  distinct B scores, least and greatest such
  score, number of vectors attaining that
  greatest score, u,v from (1), their ceiling
  (1) and the first common error of each kind
  in increasing count order (−1 if absent).

Use exact reduced fractions. Check all ranges,
strict order on the frontier, the two unique
flags, all witness scores and absence of edge
hits, and the inclusion of default predictions
among all completions. Require every common
error bound to dominate its actual maximum.
Require the first frontier pair to have perfect
A and the global maximum B among all completions.

Use the earlier results as controls. Require
the best B score on the frontier to be 77/86
from [362](../362-arcs/grid.csv). Under the
default at perfect A, require five B scores
with extremes 268/645 and 203/430, and 551/1290
among them, as in [368](../368-transfer/transfer.csv).
The aligned training scores 21/23 and 113/215
must be matched or beaten simultaneously by
a frontier point.

Predict all of the following.

1. At most four distinct groupings on A give
   perfect separation. Even with all completions
   there are at most 20 distinct vectors on B.
2. Every completion still scores strictly below
   half on B and the best score stays 203/430.
3. Under each option (1) gives a global bound
   strictly below 1/2. Also test under each
   option whether (1) gives that bound in
   every separate grouping.
4. There are at most ten frontier pairs.
   The best lesser score is strictly above
   4/5, and A can still reach at least 45/46
   with B at least 1/2.
