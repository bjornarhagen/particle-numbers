# 233 · How many readings does one winding need?

[193](../193-forecast/) forecasts every grid winding through
tick 2,100 from thirteen paired readings of windows up to ten
slots wide. Here we ask for just **the winding at tick 2,100**
and try to minimize how many readings an observer needs.

## Setting and predictions

Keep exactly [148's family and dynamics](../148-mixed/). We
assume the proof and replay there. Let n≥69 be the known
number of slots. Group starts are cyclically separated by
11 to 18 slots. Each group has three marks at offsets 0,2,6
for sign + or 0,4,6 for sign −. Write hᵢ(s) for the number of
marks in s slots ending at i. Use

    Y(s,t) = Σᵢ hᵢ(s)² hᵢ(t),      y(s,t) = Y(s,t)/(n s²t).

The observer chooses **any fixed subset** of the 55 pairs
1≤t≤s≤10 before seeing the readings. The subset can depend
on n. There is no limitation on how the readings are decoded.
Each y may suffer its own arbitrary additive error. The launch
and its evolution are unchanged. Adaptive choices, other sensors
and later windings are outside this study.

* Predict that seven pairs are necessary and sufficient with
  exact readings, and ten at the full error tolerance of 193.
* For each budget r=7,8,9,10 find the largest μᵣ for which
  errors strictly less than μᵣ/(2n) per reading suffice.
  Predict 0<μ₇<μ₈<μ₉<μ₁₀=1/150. Keep any plateaus.
* Sufficiency is to hold for **every** n≥69. Necessity, including
  ambiguity at equality for the best error constants, is to hold
  for **every sufficiently large n**, with an explicit sufficient
  starting length. We make no prediction of the earliest length.

### Pilot before the tests

In memory we computed the contribution of each of 32 possible
gaps with signs and separately expanded Y over three taps. A
formula for W from the raw readings agreed on summing around
the ring. At a single signed gap a term proportional to the
difference of its two signs did not cancel until the sum.
Parity suggested the following ten pairs suffice at full
tolerance.

    (1,1), (6,1), (7,3), (8,1), (8,3),
    (9,1), (9,9), (10,1), (10,3), (10,8).

A preliminary search in the thirteen coordinates below, assuming
all integer differences possible, found no working lists of six
at zero error or nine at full tolerance. It gave these seven at
zero error,

    (6,2), (7,3), (7,7), (9,5), (9,9), (10,4), (10,10).

A floating-point fit suggested the identity below. The pilot
did not check realizability, exact optimal intermediate errors
or any of the proof certificates. Its outcomes informed the
predictions, including the choice of these examples.

## Thirteen coordinates with arbitrary integer differences

Use the notation C_d for the count of pairs at offsets 0,d
and T_{d,j} for triples at 0,j,d, where 0<j<d. Write
S_d=Σⱼ T_{d,j}, U_d=T_{d,d−2}. Use coordinates

    k, C₅, C₆, U₆, C₇, S₇, U₇, C₈, S₈, U₈, C₉, S₉, U₉

where k counts groups. In addition C₀=3k, C₂=C₄=k and S₆=k.
The only triples through span nine are at d=6,7,8,9 with
j=2,d−2 and, for d=9 only, j=4,5.

At each gap g=11,…,18 let G_g be the number of occurrences.
Let H_g count those with sign − at the left group, R_g those
with + on the right and Z_g those with both. We have

    ΣG_g=k,    Σg G_g=n,    ΣH_g=U₆,    ΣR_g=k−U₆.

The distance from the last mark on the left to the first on
the right is g−6. The other two inner positions on the two
sides cost two or four additional slots each. Both can fit in
one span of nine only with g=11 and signs −,+. Counting gives

    C₅=G₁₁,    C₆=k+G₁₂,    C₇=G₁₃+S₇,    C₈=G₁₄+S₈,
    S₇=H₁₁+R₁₁,    U₇=R₁₁,    S₈=H₁₂+R₁₂,    U₈=R₁₂,
    T_{9,4}=G₁₁−H₁₁,    T_{9,5}=G₁₁−R₁₁,
    U₉=R₁₃+Z₁₁,    S₉=H₁₃+R₁₃+2G₁₁−S₇+2Z₁₁,
    C₉=G₁₅+S₉−Z₁₁.

Indeed a pair spanning nine across a gap of eleven with signs
−,+ and both inner positions as endpoints contains **two**
possible middle taps. This explains the extra Z₁₁ in S₉ relative
to C₉−G₁₅.

**Converse for differences.** Prescribe arbitrary integer
differences in all thirteen coordinates, taking Δn=0. The same
linear formulas can be solved for signed edge counts. Set all
ΔZ_g=0. Determine ΔG₁₁,…,ΔG₁₅, then choose ΔG₁₆,ΔG₁₇ to
satisfy the total and length constraints with ΔG₁₈=0. Their
two-by-two determinant is one. Determine ΔH,ΔR at 11,12,13.
Use gap 16 for all remaining totals of H,R. Unused entries
are zero. Convert into differences of signed transition counts
(−,+), (−,−), (+,+), (+,−) by taking

    Z_g, H_g−Z_g, R_g−Z_g, G_g−H_g−R_g+Z_g

on the differences. They balance at the two vertices +,− by
the total constraints.

Take the positive and negative parts as two nonnegative tables.
The transition imbalance is the same in both. Add identical
transitions at gap 11 to balance both and supply at least one
edge in each direction between + and −. Every table now admits
a closed traversal using each edge once, giving an actual ring.
Explicitly one can alternate between the vertices, inserting
all self-loops on the first visit to their vertex. The lengths
agree. Add identical (+,+) loops to both to reach any length
at least 22 greater, since the intervals [11j,18j] for j≥2
cover all such increments. Thus every finite list of difference
vectors has a **common** range of lengths on which they can all
be realized, each by its own pair.

## Compute the integer from the measurements

From [148](../148-mixed/) and [193](../193-forecast/),
the winding at the fixed tick is

    W = k−2U₆ + S₈−2U₈ + S₉−2C₅+S₇−2U₉.

Each raw Y is another integer linear form in these coordinates.
Expand the three sums over taps, two in the long window and
one in the short. Sort their positions. For a repeated tap use
C at the total span. For three distinct taps use the corresponding
T, from the list above and subtraction from S. In particular we
expect the following seven-term identity, clearing denominators
for the exact check.

    W = −5Y(6,2)/3 − Y(7,3) + Y(7,7)/2 + Y(9,5)
        − Y(9,9)/2 − Y(10,4) + Y(10,10)/2.

For the ten readings write m=3k, A_s=Y(s,1) and L_s=Y(s,s).
Expanding the same sums gives

    2W = L₁₀−L₉ + 2A₉ − 2Y(10,3) − 4A₆/3
                    + 2Y(8,3) − 2Y(7,3) + 13m.

One way to see the cancellations is to count the last three
taps in the short window separately. For s≥3,

    Y(s,3) = A_s + A_{s−1} + A_{s−2} + 3k + 2 Σ_{d<s} U_d,

using zero U for d<6. Adjacent marks are impossible. A mark
two slots back can have a mark at the right end, contributing
the extra 3k for the repeated taps and twice the count of
triples ending with these two marks.

Under errors strictly below 1/(300n), undo the normalization
of each reading. The raw error at (s,t) is below s²t/300.

1. Round m,A₆,Y(7,3),A₈,A₉,A₁₀ to the nearest integer using
   m=Y(1,1). Each raw error here is below one half.
2. Since cubes are equal to their bases modulo six, L_s≡sm
   modulo six. Round L₉ to this residue. Similarly use
   L₁₀=Y(10,8)+A₁₀+A₉ since the taps omitted from the short
   count are the two leftmost and pair counts are invariant
   under reflection. More explicitly when conditioning on a
   marked **left** endpoint, the sum of squared window counts
   equals the corresponding sum for the right endpoint. For
   each span, both sums count all triples of that span, and
   the same repeated marks. With no adjacent marks, the next
   endpoint term uses the window shorter by one. Both raw
   errors before this rounding are below three.
3. Use the displayed identity for Y(s,3) modulo two. Obtain
   the parity of A₇ from Y(7,3)−A₆ since A₅=3m. Now both
   Y(8,3) and Y(10,3) have known parity and raw errors below
   one. Round to that parity and evaluate the formula for 2W.

## Finding and certifying the best tolerance

For a subset S of readings define its separation score

    μ(S) = min_{d integer, W d≠0} max_{i∈S} |Y_i d| / wᵢ,
    wᵢ=s²t for i=(s,t).

Here W and Y_i denote rows on the thirteen coordinates. Every
ring pair with different terminal integers gives one such d.
Conversely each fixed d is realized for all sufficiently large
lengths. For a positive score, observations under errors strictly
below μ(S)/(2n) admit only one winding. One can use any compatible
input. At equality a midpoint of two lists can explain both,
once the minimizing difference has been realized. At zero score
the ambiguity occurs even with no error.

Take the largest score over subsets of size at most r. The
thirteen-coordinate vector with U₉=1 and every other entry
zero gives an upper bound 1/150 for the whole menu. The only
possible positive scores through this bound are the finite list
j/wᵢ≤1/150 with j a positive integer. For a candidate μ>0, the
subset fails to guarantee this score exactly if there exists
d with W d≠0 and all

    |Y_i d| ≤ ceil(μ wᵢ)−1,       i∈S.

For a failure at equality instead use floor(μ wᵢ), including
zero. We will keep evidence on both sides of the optimum.

### Proving a chosen menu works

For the selected subset, triangularize the equations using
integer changes of coordinates with determinant ±1. A row
with at least one free coefficient can be reduced on the free
coordinates to a single positive pivot by the Euclidean
algorithm. Later free changes then preserve that row.

Any remaining free direction with nonzero W disproves the menu,
even at zero error. Otherwise enumerate all possible values
of each pivot variable in succession, using the two-sided bound
for its row and the fixed preceding variables. At the end test
every other row as well as W. This is finite and exhaustive.
The checker must repeat the feasibility test independently,
for example by eliminating integer variables recursively from
one equation at a time.

### Disproving all cheaper or better menus

Each bad difference d gives a set of readings that detect it,
i.e. exceed the applicable bound. A working menu must meet
every such set. Keep an explicit finite family of bad differences
for which no menu of the size in question meets them all. Search
by adding a reading from a previously unmet set. When all known
sets are met, run the feasibility test. If it fails, the new
bad difference gives another necessary set. Remove redundant
sets as needed. Order or prune the search in any way that
preserves exhaustive coverage.

For search one can replace all widths s≤5 by (1,1). They give
only multiples of k, and their normalized value is at most
the mark fraction since hᵢ(s)/s≤1. Also (6,6) is exactly the
same normalized reading as (6,3). Nevertheless the independent
rejection check must cover **all 55** readings. It will use
the stored differences directly and its own recursion to
exclude all sets of size r at equality. This also covers
subsets that depend on the observer's known n once all
witness pairs fit.

## Tests, records and rejection

* In `readings.csv` keep the coefficients for all raw readings
  and W. Check both winding identities and the auxiliary
  identities used for rounding. Test against direct counts on
  all one- and two-group rings, covering every signed gap type.
* In `search.csv` keep the seven- and ten-reading examples and
  a best menu at each budget from seven through ten. Record
  the exact score and raw detection bounds. Require independent
  proofs of sufficiency below the score. Record also the
  zero-error comparison at six. The intermediate optimum
  comparisons are new, separate from the pilot counts.
* In `witnesses.csv` retain the integer differences for exclusion
  at each score, their signed edge lifts or data sufficient to
  reconstruct them, and the lengths needed. Include the common
  sufficient starting length. Each must change W. Require each
  lift to balance, have the required length equality and
  reproduce every reading difference by direct counting of
  local patterns.
* In `controls.csv` compare the lifts to literal rings for
  at least one witness per budget. Use the smallest constructed
  length there, padded as needed to reach 69 or higher. Check
  the ten-reading decoder there with errors at 99% of the
  guarantee in both directions and with alternating signs.
  Test ambiguity at the midpoint using an attaining witness
  for each best menu. For one signed coordinate difference
  set (U₇,U₈,U₉)=(1,−2,2), all others zero. Expect the seven
  example readings to agree, with the same W but different
  coefficients of the rule in 148. This is a control against
  inferring more than the target. We make no new claim about
  the history before 2,100.

Failure of the realization proof or finite coverage withdraws
the corresponding necessity result. Failure of a feasibility
test withdraws that sufficiency claim. If a proposed comparison
fails keep the actual result and distinguish it from an
incomplete search. No additional simulations are assumed.
The link to the actual integer at tick 2,100 requires the
verification of 148 and its dependencies.
