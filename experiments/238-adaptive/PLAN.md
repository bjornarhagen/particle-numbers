# 238 · Can choosing the next reading from earlier answers help?

[233](../233-minimum/) and [237](../237-short/) test fixed
sets of readings. An adaptive observer might try inexpensive
choices first and then decide what is still ambiguous. Do the
same limits hold?

## Fixed claims and controls

Use exactly the family of [148](../148-mixed/) with n≥69
known slots and the 55 means of 233. At each query choose
1≤t≤s≤10. Let hᵢ(s) count marked sites in the s slots ending
at i. The mean y and the raw count Y obey

    w = s²t,     Y = Σᵢ hᵢ(s)² hᵢ(t),     y = Y/(nw).

Allow an arbitrary additive error of magnitude at most μ/(2n)
on each mean. A deterministic rule can choose its next pair
from n and the whole sequence so far, and stop after at most
r queries. The target is W at grid tick 2,100 only.

| r | μ at which ambiguity is predicted |
| ---: | ---: |
| 6 | 0 |
| 7 | 1/350 |
| 8 | 1/300 |
| 9 | 1/192 |
| 10 or more | 1/150 |

Predict that for every sufficiently large n the fixed limits
still apply, **including ambiguity at equality**. We seek
explicit sufficient lengths, without trying to find the first
such n. Below each positive threshold the fixed menus of 233
already work for all n≥69. The last row follows even for
adaptive queries at every n≥69 because 237 supplies a pair
with overlapping observations on all 55 readings.

1. Predict a single list of answers, independent of the observer,
   can force the ambiguity at each budget. Even if the noise on
   any repeated measurement is required to stay the same, the
   ambiguity should persist.
2. For seven and eight try a list with all shifts nonnegative.
   Predict success. For nine predict that the all-positive
   convention fails as a proof method. Try reversing just (8,3)
   and predict success. Preserve these specific tests even if
   other choices are needed.
3. As a separate test for **fixed** sets of readings, try
   reducing the guaranteed starting length to 10,000 slots at
   budgets six through nine. This was missed at seven to nine
   in 237. The change is to generate witnesses for specific
   uncovered menus, allowing some of the extra ties to break.
   In particular the longest example of 237 ties 17 readings
   even though it was used to exclude sets of nine.

The previous results, including the formulas and named witnesses
of 233 and the outcomes of 237, are available. There has been
no adaptive search. Our test at nine uses the parity observation
below, motivated by the signs in witness 93 of budget nine in 233.

## A common response to every query

Let Rᵢ be the integer row of raw reading i on the thirteen
coordinates of [233](../233-minimum/readings.csv). Write W for
the integer winding row. Consider a central ring with raw counts
Yᵢ. If asked for average i, answer

    (Yᵢ + bᵢ)/(n wᵢ),     Lᵢ=floor(μ wᵢ),     bᵢ=Lᵢ/2−aᵢ,

where aᵢ is any integer between 0 and Lᵢ. This is within the
allowed error at the center. Here all-positive means aᵢ=0,
including bᵢ=0 where necessary. Reversing an answer sets aᵢ=Lᵢ.

Another ring at integer displacement d from the center can
give the very same response precisely when

    −aᵢ ≤ Rᵢ d ≤ Lᵢ−aᵢ.

Indeed the permitted raw error is μ wᵢ/2 and Rᵢ d is integral.
Equivalently bᵢ is the midpoint of that integer interval.
For any d with W d≠0 call the readings violating these
inequalities its detecting set.

Find finitely many d such that **no** r readings jointly detect
all of them. Now follow any observer's path when given the
central responses. Its path misses at least one d. The same
answers are allowed at that displacement. At every step they
cause the same next choice, so the two different windings
cannot both be recovered. This works even when the observer
knows the central answers or may select the stopping time.

### One actual central ring for all the displacements

The [construction in 233](../233-minimum/PLAN.md#thirteen-coordinates-with-arbitrary-integer-differences)
gives each d a table E_d of signed **differences** in counts
of gaps with their two endpoint signs. There are 32 edge
types e=(g,p,q). Each signed table has total length zero and
zero flow imbalance. Hence the following coordinatewise
choice on the edge types suffices.

    B(e) = max(0, max_d (−E_d(e))).

Repair the imbalance of B using transitions at gap 11 and
add one further transition in each direction there. Do this
by **adding** edges only. Both B after repair and every
B+E_d are nonnegative and balanced, with at least one
transition in each direction. Their lengths agree. Following
the edges in a closed walk gives actual rings of that length.
Each gap starts a group of the sign p, with marks at 0,2,6
for + or 0,4,6 for −. All raw responses and W are additive
over the edges. In particular the raw differences are Rᵢ d.

Any common extra length of at least 22 can be supplied by
identical (+,+) loops with gaps from 11 through 18. This
proves that one finite certificate works for a full tail of
known n. For the separate fixed-menu test only two tables
must be realized at once. Use this construction separately
for each single d with symmetric conditions |Rᵢ d|≤Lᵢ,
and then take the largest sufficient length. Here observations
are at the midpoints of the two lists. In both tests signed
lifts can be shortened provided the equalities are checked.

### Random choices of readings

The same finite certificate excludes a uniform guarantee
with success probability one. In fact let m be the number of
displacements. Use m+1 fixed scenarios. For the central ring,
return the central responses everywhere. For each displaced
ring return those same responses at every undetecting reading,
and its true values elsewhere. These are fixed error tables,
independent of the observer's random choices. For any fixed
random seed with at most r queries, at least one scenario
produces a wrong answer by the path argument. Averaging over
seeds gives a sum of error probabilities of at least one,
so at least one scenario has error probability at least
1/(m+1). This argument is conditional on a successful common
certificate. It gives no tight bound on success probability
and does not model independent statistical noise.

## Why the nine-reading control should fail

Take the [best nine menu](../233-minimum/README.md#simple-decoders-found-after-scoring).
At μ=1/192 any displacement consistent with the all-positive
answers leaves the raw readings at (1,1), (6,1), (7,3),
(9,1), (10,1) unchanged. Both diagonal counts at widths
9 and 10 are unchanged too. Their differences are multiples
of six, yet their magnitudes using (9,8), (10,8) and the
known endpoint corrections are at most three and four.
The two remaining readings at (8,3) and (10,3) have raw
changes either zero or one. By 233 they have the same
parity and ΔW equals their difference. Thus W must agree.
Taking opposite signs at these two readings removes this
particular obstruction. It need not remove all obstructions.

## Tests and limits on inference

Use the 233 rows, menus and old witnesses as inputs. For fixed
offsets search by branching on a still undetected displacement.
When all known examples are detected, use integer elimination
as in 233 to find a new displacement consistent on that menu,
or certify none exists. Try short displacements and discard
redundant examples. Branching and elimination order may be
changed. If a predicted convention fails, retain a specific
menu on which no qualifying displacement exists, and verify
this independently. Other offset lists may then be tried as
exploration.

* In `shifts.csv` store the signed displacement data for each
  successful certificate, including the edge tables or enough
  to reconstruct them. All must change W and preserve length
  and flow. Check both the center and the displaced tables.
* In `coverage.csv` give the conventions, budgets, numbers
  of displacements and sufficient starts. Store failed offset
  tests including a menu if one defeats the convention. Include
  the probability bound where proved.
* In `controls.csv` check the predicted comparisons and test
  the opposite direction. At 99% of each positive error level
  the matching menu of 233 must distinguish **every** center
  and displacement in the corresponding certificate, even
  with errors on both sides. Require direct local counts on
  the gap tables, independent exclusion on all 55 readings,
  and independent integer feasibility for any claim of no
  displacement. Keep the 10,000-slot comparison separate from
  the adaptive thresholds.

Any failed verification invalidates its certificate. Failure
of one offset list, or even failure to find any common list,
does not prove an adaptive improvement. Do not report incomplete
searches as impossibility. These results concern the sampled
wave at one tick and the specified bounded-error rule only.
