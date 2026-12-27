# 193 · How precisely must we read a ring to predict its winding?

[172](../172-precision/) found the exact tolerance for recovering
all directed triple counts from pairs of window measurements. The
margin shrinks like 1/n⁴, even on prime lengths where those counts
identify the entire input up to rotation. [148](../148-mixed/) gives
a different target. On one family of binary masks ten slots already
determine every grid winding through tick 2,100. How much measurement
precision does that prediction really need?

## Setting and predictions

Keep exactly the family and dynamics of 148. On n slots, a group is
a triple with offsets 0,2,6 or 0,4,6 for sign + or − respectively.
Consecutive starts are 11 through 18 slots apart cyclically. The
pulse shape, calibration, grid and interpolation are fixed as there.
Let h_i(s) count marks in s slots ending at i. The observer receives

    y(s,t)=Y(s,t)/(n s²t),      Y(s,t)=Σ_i h_i(s)² h_i(t),
    1≤t≤s≤10.

Errors can vary independently between readings. The observer knows
the length and family. No error is allowed in the launch, recurrence
or transfer law itself.

**Predict the exact threshold ε=1/(300n) for every n≥69.**
Strictly smaller absolute errors suffice to forecast the whole
integer history through tick 2,100. At equality, even the single
integer at tick 2,100 can be ambiguous. Only thirteen measurements
will be needed for recovery. Nine-slot measurements fail even without
errors.

As an extension, give the observer every additional reading through
s=floor(2n/3) as in 172. Test whether these too can have the same
sharp tolerance at 69,137 and every length from 671. This extension
depends on extra tests below. Failure leaves the ten-slot claim
separate. None of these claims extends to arbitrary placements of
the marks or to later dynamics without another proof.

## Why a few short measurements suffice

Use forward offsets to match 148. Let C_d count pairs at distance
d, and T_{d,j} count triples with offsets 0,j,d where 0<j<d. Let
S_d=Σ_j T_{d,j}. The count c_d used in 148 is T_{d,2}−T_{d,d−2}.

If there are k groups then the mark count is 3k. For d≤4 the only
nonzero pair counts are C₂=C₄=k. At d=5 only the nearest endpoints
of groups at spacing eleven can contribute. Thus C₅ counts such
spacings. No three marks fit in a span smaller than six.

For d=6,7,8 the only possible interior offsets j are 2,d−2.
At d=6 this is one whole group, so S₆=k. At d=9 there can also
be offsets 4,5. Indeed a triple crossing a gap uses at least five
slots of separation across the gap and an internal distance of at
least two. If an endpoint at the gap is skipped the cross distance
is at least seven. The only interior distances that fit are two
and four, the latter with cross distance exactly five.

The extra counts at d=9 are known before reaching that width:

    T_{9,4} = C₅−T_{7,2},     T_{9,5} = C₅−T_{7,5}.

Every spacing eleven with a forward group at its left contributes
to T_{9,4}. With a reversed group there it contributes to T_{7,2}.
Similarly a reversed group at the right contributes to T_{9,5},
and a forward group there contributes to T_{7,5}.

### Undoing the averages

Recover the mark count by rounding n y(1,1). Process d=5,…,9 in
order. For s=d+1 expand Y(s,t) as a sum of ordered products of
three taps. Two range over the whole window and one over the
short window ending at its right edge. Subtract all terms of span
less than d using the mark count, pairs and triples already known.

* At t=1 the remainder is A=3C_d+2S_d. The right endpoint must
  be the short tap. Among the two other taps either both use the
  left endpoint or just one does. Round this reading to an integer.
  The scaled error is below s²/300≤1/3. At d=5,6 we already know
  S_d and thus also get C_d.
* At d=7,8,9 use t=s−2. Now every possible internal mark is in
  the short window while the left endpoint is still excluded.
  The remainder is B=3C_d+4S_d. Since A=3C_d+2S_d we know S_d
  modulo three. Thus B=A+2S_d is known modulo six. Round to that
  residue. The error is below 10²·8/300<3. This gives C_d,S_d.
* At d=6,…,9 use t=3. The only possible short tap in the interior
  is at distance two from the right endpoint. The remainder
  A+2T_{d,d−2} is known modulo two. Its error is strictly below
  10²·3/300=1, so recover it exactly. At span nine subtract the
  two extra interior counts above from S₉. This determines T_{d,2}.

The total is one mark count, five endpoint checks, three wide
short windows and four windows with t=3. The argument uses exact
subtraction of previously decoded integers. It incurs no compounded
rounding error.

### The forecast

By [148](../148-mixed/README.md#reading-the-result-from-ten-slot-counts),
at each tick through 2,100 the winding is exactly

    c₆ U + Σ_{j=7,8,9} c_j (U−H_{j+4}).

Here U is the winding template of the isolated forward group and
H_g is the template for its repetition at spacing g. The coefficients
we have recovered suffice without identifying the ring. At the last
tick this simplifies to W=c₆+c₈+c₉. Tests in this study reconstruct
the coefficients and W. The wave and transfer proofs are inputs.

## Why the threshold cannot be raised at width ten

Use starts with the first spacing 13 and all other spacings 14
through 18. For k≥5 the possible total lengths range from 14k−1
to 18k−5 in overlapping integer intervals. This covers all n≥69.
Take the first four group signs to be ++−− or −−++, with the same
remaining signs. Each ring has the same counts of both orientations.

Pairs through span nine agree. The only cross-group counts that
could depend on orientation are at distance nine across the 13 gap.
Both rings have one such pair. Internal triples agree. No other gap
admits a triple. The only change in triples through span nine is
one count moving from T_{9,7} to T_{9,2}. Hence the two windings
differ by two. No paired measurement through width nine differs.

At s=10 these triples contribute the same amounts except when the
middle mark is the short tap and only one of the two middle positions
is visible. This holds for t=3,…,7. There the raw difference has
magnitude two, so the largest normalized difference is 2/(300n).
The midpoint of the two exact lists can be observed from either ring
with errors of size at most ε.

## Can wider windows improve the answer?

Fix n≥671. Let k be the largest even integer with 14k−1≤n, so
k≥48. Use k groups and start with spacing 13 from position 0 to
position 13, and spacing 14 elsewhere. The extra length E=n−(14k−1)
satisfies 0≤E≤27. Add E mod 2 to the spacing opposite the 13.
Allocate the remaining E−(E mod 2) symmetrically to the four pairs
of spacings nearest that opposite gap, adding at most four per
spacing. Fill the nearest ones first. This preserves reflection
of the starts about the midpoint between 0 and 13.

Give the four groups at −14,0,13,27 the signs −++− in X and
+−−+ in Y. On each side the remaining groups have sign − to
the left, + to the right in both rings. Then Y is the reflection
of X in slot coordinates j↦19−j. In particular the two have the
same pair counts at all distances. The width-ten argument is
unchanged since both group counts agree and only the central gap
admits a triple at these widths.

### Long windows

At any width s write the two count arrays as h_X and h_Y.
Each of the four changed groups moves one mark by two slots, so

    Σ_i |h_X(i,s)−h_Y(i,s)| ≤ 16.

Indeed the sets of s endpoints seeing the old or new mark have
symmetric difference at most four. We will also use a common
centering constant per width such that both arrays have every
entry within 9/2 of that constant. For widths at most eighteen
use 3. At most two groups meet such a window.

For any longer width s≤floor(2n/3), set D(j) equal to a cumulative
mark count through j, minus 3j/14, in the periodic extension to the
integer line. At two successive group starts separated by g this
quantity changes by 3−3g/14. Within a group interval, from one
start through the slot before the next start,

* D is at most the starting value plus 5/7, attained by the last mark,
* D is at least the smaller of its two bounding start values minus
  11/14. Immediately before the second mark the loss is at most
  9/14. Immediately before the third it is 1/14. The last slot
  before the next group is 11/14 below that next start value.

The starts bounding i−s and i are in order, with the intermediate
range spanning less than one period since s+36<n. Differences of
their respective start values are between −3E/14 and 3/14.
Thus h(i,s)−3s/14 = D(i)−D(i−s) lies between

    −3E/14 − 3/2      and      3/14 + 3/2.

This interval has length at most nine. Subtract its midpoint as
well as 3s/14 from the counts.

Replacing each count by its centered value leaves the difference
of raw readings unchanged. All terms involving fewer than three
counts agree by equal mark and pair counts. Subtracting the cubic
products one factor at a time therefore gives

    |ΔY(s,t)| ≤ 3·16·(9/2)² = 972.

For t=1 there is no difference under reflection. Every product
uses a marked right endpoint. The other two taps use one or two
marks, and reversing the order gives the same number of choices
at a fixed span after summation over endpoints. At t=2 the reading
is Y(s,1)+Y(s−1,1), since no two marks are adjacent.

Thus for s≥221 the normalized difference never exceeds 2/(300n).
For t≥3 it suffices that 972≤221²·3/150.

### Finite remainder

For s≤220 a term of the raw difference can only be nonzero when
the long window contains a changed slot in [−12,31]. Thus every
slot needed is in [−231,250]. The first twenty groups on each
side including those at 0 and 13 have unchanged starts and fixed
signs within each launch across all lengths n≥671. This covers
the stated interval. A single exact computation at n=671 therefore
tests every shorter width on all n≥671.

Predict that no normalized difference for 11≤s≤220 beats the
one at (10,3). If a width does, retain where and by how much.
That rejects this construction for the extended statement. We
will also report the worst difference scaled by n to bound the
possible improvement when longer readings are allowed.

## Tests

Record the following exact integer or rational comparisons.

1. In `cases.csv` decode the ordered triples through span nine on
   every one- or two-group arrangement with spacings 11 through
   18 and both signs. Check the identities for C₅ and both extra
   triples at d=9. Compare all recovered counts to direct counts
   and W to the analytic rule of 148 using signs and gaps. Repeat
   with every reading moved by 99% of ε in either direction,
   including one alternating sign pattern.
2. In `bounds.csv` record the width-ten distance, the distance
   through width floor(2n/3) and the first maximum in lexicographic
   order for each. Also give the largest difference confined to
   widths greater than ten. Test the 69-slot pair of 148, the
   mirror construction at 137 using k=10 and the opposite spacing
   12 with no other change in gap lengths, and the general mirror
   construction at 671. Add n=672 and 698 to test opposite and
   outer changes at the extremes of E. Predict width-ten sharpness
   on all. Predict that the full-window margin is also sharp on
   all three sizes of the construction and the 137 example. At 69
   slots I expect a larger difference from wider windows. If so,
   test every pair of sign assignments on those same spacings
   with equal nine-slot readings and differing final W. Record
   the smallest full distance over those pairs as an additional
   test at that length. No global minimum over spacings is implied.
3. In `controls.csv` check all 28 values of E at k=48. Verify
   the center patterns, all raw differences in the short-width
   argument (by comparing the common local masks), and the
   long-window centering and absolute difference inequalities.
   Test also the midpoint ambiguity at ε and adversarial swaps
   past the midpoint at 101% for the width-ten witnesses. The
   last control moves toward the other list along their line
   segment. Check the decoder at 99% and 101% of the way to the
   midpoint. Test the formulas for margins of 172 and for this
   study at 69, 137 and 1,000,003 slots, without claiming the
   last length prime. Compare the guarantee using 172's margin
   with the forecast-only threshold there.

One implementation may use endpoint counting and sparse differences
where the windows change. The other should recompute the distances
independently and test the recovery using direct counts or a separate
inversion. Record failures instead of adjusting the signs or spacings.
The number of windows needed for a sharper result or a shorter list
is open. Verification of the underlying dynamics remains with the
full replay of 148 and its dependencies.
