# 368 · What did the perfect eleven-bin grid learn?

[362](../362-arcs/grid.csv) found a rotated
eleven-bin grid that separated all 23 primes
from the seven screened composites at N=128.
It found 38 open position intervals where this
was possible. How unusual is a perfect fit?
How precisely must we set the camera? How
well do those settings travel to a new list?

## Freeze the rule on 30 examples

Use [the lists of 362](../362-arcs/PLAN.md#measurements-and-predictions).
For each N use [N,2N) and cross out multiples
of primes through z=⌊√(10 log₂ N)⌋. Classify
the remaining counts as prime or composite.
Give each class weight 1/2 and each count in
that class the same weight. Write P,C for the
two list sizes at the N being scored.

Train once on N=128. At position x in laps
report the bin

    floor(11 n x + τ) modulo 11.

Use x and τ in [0,1). Here τ adds a rotation
in **bin widths**. Every bin includes its lower
edge and excludes its upper edge. A whole bin
shift simply renames the bins. With u primes and
v composites in a training bin call it prime if
7u≥23v. This includes ties and unused bins.
Use this rule also for the aligned baseline
x=1/11, τ=0.

Evaluate at N=256,512,1024 in that order using
the **same** x, τ and decisions. The screen and
class weights change with N. Training sees no
later counts. The N=256 list already appeared
in 362, where its own optimum was 77/86. Thus
it is held out from fitting here, though its
labels and that earlier result are known.
This study tests transfer across ranges. It
does not assume independent random samples.

## How much freedom did the grid have?

Put d=n−128 for **all** ranges, including the
new lists. Write

    11x=j+y,         t={τ+128(j+y)},
    0≤j≤10 integer,      0≤y,t<1.

Braces mean fractional part. Up to a common
renaming, the bin is floor(d(j+y)+t) modulo 11.
Uniform position and rotation give uniform j
and uniform area in y,t, since at fixed j,y
the change of rotation just shifts a circle.

Use the [open pieces of 362](../362-arcs/PLAN.md#search-the-continuum-without-angle-rounding)
in y, between successive fractions with
denominators at most 127. For each j and
piece the 30 changes in t stay in the same
order. Their lines are

    t=k−d y,        k=floor(d y)+1.

Include the two horizontal edges at 0 and 1.
The 31 gaps give trapezoids, possibly triangles,
on which every bin stays fixed. The uniform
area of a cell is its width times the average
of its two end heights, divided by eleven.
Every boundary assignment also occurs inside
a cell, up to renaming. Increase t slightly
first and then perturb y. These movements can
preserve all assignments on any finite set,
so this argument also applies to later lists.

Count the cells on the true labels that allow
a perfect fit and sum their areas. This is the
probability of perfect separation for one uniform
position and rotation with decisions learned
on the 30 counts.

### Try every other labeling too

Keep exactly those same 30 counts. Give any
seven the composite label, with all choices
equally likely. Count how many of the
binomial(30,7)=2,035,800 choices admit **some**
perfect position, rotation and decision table.
This statistic measures how easily the camera
could fit arbitrary labels of those sizes. It
uses a stipulated random relabeling. It gives
no probability model for actual primes.

A labeling works in a cell exactly when the
seven form a union of occupied bins. Index the
counts in increasing order. Use one bit per
count and deduplicate the resulting masks across
all cells. The driver sweeps the 31 gaps in t
at the mediant in each open piece, following the
Farey recurrence in 362. It can skip repeated
partitions when collecting masks. Add occupied
bins one by one, keeping subsets up to size seven.

The checker uses a second enumeration. Anchor a
lower bin edge at the angle of any one of the
30 counts m. Now the other bin indices relative
to m are

    floor((n−m)(j+y)) modulo 11.

This suffices because every training partition
can be reached just as one point crosses a bin
edge. At fixed position slide the common rotation
back to the last change, on a circle up to
renaming. That change already uses the new bin.
We can start at a generic y by the perturbation
argument. For each m collect all fractions in
[0,1] whose denominator divides some nonzero
|n−m|. Use all open intervals between them.
Split the occupied bins into two groups, list
their subset sizes and combine sizes totaling
seven. Count distinct masks. In both enumerations
check that the true labeling occurs.

## Find a position with room for error

Keep the physical rotation τ **fixed**. For
each perfect setting ask for the largest r
such that every position change of magnitude
strictly below r laps leaves every training
count in its original bin. This implies the
same prediction. A larger change could cross
into a different bin with the same decision.
The guarantee covers only the training bins.

For one perfect cell let b_n=floor(d(j+y)+t)
in the cell **before** reduction modulo eleven.
Using a real rotation h=t−128(j+y), these are
also the floors of 11nx+h. To retain these
integer floors for all |δx|<r with r>0 require

    b_n + 11nr ≤ 11nx+h ≤ b_n+1−11nr.

For fixed h define

    L(h)=max_n (b_n−h)/n,
    U(h)=min_n (b_n+1−h)/n.

If U>L the best radius and center are

    r=(U−L)/22,        x=(U+L)/22.

We can optimize over all h. Any feasible
solution still has the same integer floors
at its center. Reducing x and h modulo one
preserves the bins up to a common shift.
Conversely every positive-radius solution
appears in this search. Its central bins are
away from all edges, so its integer floors
up to common shifts and full turns occur on
some open cell.

The piecewise linear width U−L tends to
minus infinity in both directions since
the counts differ. Its maximum occurs at a
change of L or U, including the case of a
flat maximum. The driver tries all crossings
of pairs of lower lines or pairs of upper
lines, requiring both lines active there.
Among these finite candidates for all perfect
cells maximize r, then minimize x modulo one,
then τ=h modulo one. Freeze that representative
and learn its table using the physical formula.

The checker uses three contacts. At a candidate
two distinct counts hit a lower edge together
at x−r or an upper edge together at x+r.
At least one count hits the opposite edge at
the other end. Solve those three equalities
and require all inequalities above. Use the
same tie rules. Check the selected radius
directly from the center as the least distance
of 11nx+τ to an integer, divided by 11n for
each count before taking the minimum.

## Test all perfect settings on later ranges

Condition uniform area on the training fit
being perfect. This weights a wide region more
than a narrow one. For each later N form the
distribution of the balanced score under this
conditional law. Keep every decision fixed,
including the default on unused training bins.
Also score the representative and the aligned
baseline. Neither can use the distribution
to select or adjust its settings.

The driver subdivides each perfect trapezoid
in y at fractions of denominator at most
2N−129. These include all new wraps and all
coincidences among new and old changes, by
the same argument as for training. Between
Farey neighbors insert their mediant recursively
while its denominator fits. At an interior y
start at the lower edge of the trapezoid,
then sweep the new changes in t inside it.
Keep the weight of correct predictions with
C units per prime and P per composite, out
of 2PC. Sum each new cell's exact area at
its score.

The checker uses individual classroom label
tests. For the true training fit, enumerate
fractions by coprime pairs and order changes
just to the right of each left endpoint as in
[362's checker](../362-arcs/check.py). Count
mixed bins and use polygon areas. Inside each
perfect training trapezoid retain the segments
of the new lines k−d y lying between its two
edges. Use their endpoints and their pairwise
intersections inside as the only extra divisions
in y. Between them the order is fixed. Compute
the weight of mistakes and subtract its fraction
from one. Find areas from the corners again.
The driver crosses out multiples for all lists.

## Evidence and predictions

Use standard Python integers and fractions,
no pilots and no input tables. Write exact
reduced fractions. Compare every field,
the order and both row counts. Keep each
prediction miss, including equality on a
strict forecast. Any disagreement leaves
the affected result unresolved.

* In `fit.csv` store one row with training
  N,z,P,C, total and realizable labelings,
  their ratio (realizable divided by total),
  position pieces, winning pieces, cells,
  perfect cells, perfect area, radius r in
  laps, x, τ in bin widths for the rotation,
  and aligned training score.
* In `transfer.csv` store one row per new
  N with N,z,P,C, aligned and representative
  scores, number of distinct scores over all
  perfect settings, minimum, area-weighted
  mean and maximum, and conditional areas
  strictly above and exactly tied with aligned.
  Add the first representative error in order
  of increasing count, its bin and its true
  label (1 prime, 0 composite). Use −1 in
  all three fields if there is no error.

Require agreement with the known training
counts, 54,538 pieces, 38 winning pieces,
31 cells per piece and aligned score 21/23.
Require the representative to score one on
training, with 0<r≤1/(22 max n) there.
Require valid counts and probabilities, and
total transfer area equal to the perfect
training area at every N. Check that both
the mean and representative fall between the
extremes, that the areas for better, equal
and worse add to one, and that no N=256
score exceeds 77/86.

Predict the realizable fraction below 1/4,
the perfect area below 1/1000 and the largest
radius above 1/100000 lap. At **each** later
N predict the representative and the mean
each score below 3/4. Predict the mean beats
aligned and more than half the conditional
area beats aligned. These are forecasts on
the new comparison. The known 362 results
are controls.

In the guide show how the seven training
composites group by bin at the representative,
with at least one angle example. Explain the
first error on the earliest new range with
an error if there is one. The count of
relabelings, training area and transfer
scores answer three separate questions.
