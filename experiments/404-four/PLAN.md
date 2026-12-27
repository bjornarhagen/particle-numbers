# 404 · Can four readings give 90% accuracy?

We predict **yes** when all four share
the same unknown angle. The first three
can look like fair coins even together.
They reveal enough about the angle to
make the fourth reading decisive most of
the time.

## Model and prediction

Take the [single batch of 394](../394-shared/)
with signed turn count +1 or −1, an exact
center, shared rotation error U uniform
over a turn and no fresh error. On reading
i choose rotation x and reference phase t
in turns. Given U, the signed answer sᵢ
is +1 or −1 with mean

    cos(2π(U+x−t))  for +1,
    cos(2π(U+x+t))  for −1.

Each reading uses fresh independent
randomness given the settings and U.
Allow arbitrary phases, feedback from
the earlier answers, free processing
and independent private randomness.
The only cost is the number of readings.
An early stop can use dummy readings.

Write α=x−t, β=x+t. These two headings
can be chosen independently by setting
x=(α+β)/2, t=(β−α)/2. Equivalently
choose a unit vector for each sign,
pointing at 2πα and 2πβ. The conditional
mean is the dot product of that vector
with V=(cos(2πU),−sin(2πU)).

The target is the largest equal-prior
probability of identifying the sign
correctly in four readings. We predict

    1/2 + √41/16, about 90.02%.                             (1)

This is also the best accuracy guaranteed
on each sign. A fair private coin can swap
the two heading lists and exchange the
decision labels, equalizing the two
success probabilities. We predict every
optimal rule with fixed random seed needs
feedback, and all eight three-answer
prefixes have probability 1/8 each under
both signs at the optimum.

In [394](../394-shared/README.md#best-possible-with-three-looks)
the best unrestricted accuracy with
feedback at three readings was
1/2+1/(2√2). The earlier restriction
to quarter-turn headings gave only
27/32 with feedback even at four readings.

### Try this rule

Use the same heading for both signs on
each of the first three readings. Start
with (1,0) then (0,1). Set

    e=(s₁,s₂)/√2,       d=(−s₂,s₁)/√2.

Use d for reading three. Now form

    B=e/√2 + (3/8) s₃ d.

For the fourth reading point along B for
+1 and in the opposite direction for −1.
Report s₄. We derive the rule and its
guarantee below.

## Work backward from the last answer

Fix the private seed. Along each answer
path the directions are fixed. For one
of the two hypotheses, call them uᵢ.
After k answers put

    W=∏_{i=1}^k (1+sᵢ V·uᵢ),
    A=E W,      B=E(VW),      C=E(VVᵀ W),

with expectation over V. These are
unnormalized moments. The probability of
the path under that hypothesis is A/2ᵏ.
Subscripts + and − distinguish hypotheses.
At the leaves choose the more likely sign.
Summing the larger probability and halving
gives equal-prior success

    1/2 + (1/4) E_fair |A₊−A₋|.                             (2)

Here E_fair weights all sixteen paths
equally, regardless of their probabilities
in the experiment. Randomizing over seeds
cannot increase the best equal-prior score.

On taking a new reading in direction u
with answer s the mass A changes to
A+s B·u and B changes to B+s Cu.
Averaging the absolute difference in (2)
over the last fair sign uses
(|x+y|+|x−y|)/2=max(|x|,|y|). Thus
given three answers the best continuation
value inside (2) is

    max(|A₊−A₋|, ‖B₊‖+‖B₋‖).                                (3)

For the second entry use the fourth
directions along B₊ and against B₋. A
zero vector permits any heading.

### What matters after two answers?

For either hypothesis let u,v be its
first two directions multiplied by s₁,s₂
respectively. Put

    a=(1+u·v)/2,      r=√a,
    P=(3+4a)/8,       Q=(1+4a)/8.

Choose the first coordinate along u+v,
or perpendicular to u if u+v=0. In
these coordinates

    A=1/2+a,       B=(r,0),       C=diag(P,Q).

Indeed E(VVᵀ)=I/2, odd moments vanish,
and the fourth moments E V₁⁴=3/8,
E(V₁²V₂²)=1/8 follow by expanding the
double-angle formula. Hence

    B=(u+v)/2,
    C=I/2 + [(u·v)I+uvᵀ+vuᵀ]/8.

The third direction has first coordinate
w in [−1,1]. After reading s₃ the mass
is A+s₃ r w and the length of the updated
B is R(−s₃w), with

    R(w)=√[(r−Pw)²+Q²(1−w²)].

For +1 use a as above, for −1 denote
its counterpart by b. Define

    f₀(a) = max_w [R(w)+R(−w)]/2,
    fᵢ(a) = [i A + max_w {i r w+R(w)}]/2   for i=+1,−1.

The best average of (3) over the third
fair sign is exactly

    F(a,b)=max_{i=0,+1,−1} [fᵢ(a)+f₋ᵢ(b)].                 (4)

To see this, select one of the two entries
in (3) on each third-answer branch.
Where an absolute mass difference is used,
select its sign too. We may maximize over
these finite choices and the directions
in either order.

* Using lengths on both branches gives
  the index 0 in (4).
* Using a mass difference on just one
  branch gives index +1 or −1 according
  to its sign. We can use the branch
  s₃=+1 for this by reversing both third
  directions if needed. The lengths then
  use s₃=−1. Maximizing separates over
  the hypotheses.
* Using mass differences on both gives
  max(|a−b|,√a+√b)=√a+√b, by the
  same absolute-value identity as before.
  This is covered by index 0 because
  f₀(a)≥R(0)≥√a.

### Evaluate the three functions

Write D=P²−Q²=(1+2a)/8. In the open
interval we have R>0 and

    R″(w)=Q²(D−a)/R(w)³.

Thus R is convex for a≤1/6 and concave
for a≥1/6, extending to the endpoints
by continuity.

For f₀ maximize an even function, at
the endpoints in the convex case and
at zero in the concave case. In the
first case P≥r. For f₋ use w=−1,
which maximizes both −rw and R(w)
since R(w)≤r+P by the triangle inequality.
For f₊ in the convex case both endpoints
give rw+R(w)=P. In the concave case
take w=r/(P+Q). It lies in [0,1),
R(w)=Q there and R′(w)=−r. This gives

    G(a)=√[a+(1+4a)²/64],
    f₀(a)= P                        if a≤1/6,
           G(a)                     if a≥1/6,
    f₊(a)= 7/16 + 3a/4              if a≤1/6,
           5/16 + 3a/4 + a/(1+2a)   if a≥1/6,
    f₋(a)= √a − 1/16 − a/4.                                 (5)

All three are continuous and strictly
increasing on [0,1]. Each is concave
on [1/6,1]. In particular G is strictly
concave since the quadratic under its
square root has positive discriminant
and is positive throughout [0,1].

### Reduce the second setting to six comparisons

Fix the first answer and directions.
For the second setting a,b can be chosen
independently anywhere in [0,1] on the
branch s₂=+1. Changing s₂ to −1 replaces
them by 1−a,1−b. Define

    Hᵢⱼ(a)=fᵢ(a)+fⱼ(1−a),      Mᵢⱼ=max_{0≤a≤1} Hᵢⱼ(a).

By (4) the largest fair expectation in
(2) is

    (1/2) max_{i,j=0,+,−} [Mᵢⱼ + M₋ᵢ,₋ⱼ].                   (6)

Indeed, first choose the maximizing index
in (4) on each second-answer branch, then
optimize separately over a and b. Neither
the first answer nor its directions affect
the result. We have Mᵢⱼ=Mⱼᵢ by reflection.

Here are bounds for all six functions.
On [1/6,5/6] we may bound each by its
tangent at any interior point. Several
of these tangents also apply beyond this
interval.

* **00.** On [1/6,5/6] strict concavity
  and symmetry give a unique maximum at
  1/2 with value √41/4. On [0,1/6]
  the sum P+G(1−a) decreases since
  G′>1/2 throughout [0,1], by squaring
  or by concavity and G′(1)>1/2.
  Its value at zero is (3+√89)/8<8/5.
  Reflect for the other end.
* **0+.** On [0,1/6] this decreases
  since P′=1/2 and f₊′(1−a)≥3/4.
  The value at zero is 85/48. On
  [5/6,1] use G(1)+f₊(1/6)=√89/8+9/16.
  In the middle the tangent at 1/2 has
  value √41/8+15/16 and slope
  11/(2√41)−1 between −3/20 and 0.
  Since √41/8<81/100, all three bounds
  give M₀₊<9/5.
* **0−.** On [1/6,1] the tangent at
  3/4 is constant 11/8. For a≤1/6
  use P(1/6)+f₋(1)=11/24+11/16
  (here P(a)=(3+4a)/8). Thus M₀₋=11/8.
* **++.** The middle maximum at 1/2
  is 15/8. At either end bound the sum
  by f₊(1/6)+f₊(1)=47/24. Thus M₊₊<2.
* **−−.** Concavity gives the maximum
  at 1/2 of √2−3/8<21/20.
* **+−.** On [1/6,1] the tangent at
  3/4 has value 31/20 and slope 4/25,
  giving an upper bound of 159/100.
  For a≤1/6 use f₊(1/6)+f₋(1)=5/4.
  Thus M₊₋<8/5.

Every pair of maxima in (6) except
00 with itself now sums to less than
16/5. That pair gives √41/2>16/5.
Substitution into (2) proves (1).

### Why use three readings without learning the sign?

Equality forces a=b=1/2, so the first
two directions in each list are
perpendicular. Each two-answer path has
mass A=1 for both signs. Only the two
lengths option in (4) attains the bound.
Indeed the mixed options lost strictly
in (6), and using two mass differences
loses since R(0)>√a.

Strict concavity of R forces w=0 in each
list. This keeps A=1 after all three
answers and gives ‖B‖=√41/8. In the
proposed rule this updated vector is
exactly e/√2 + (3/8)s₃d. Since both
masses are equal, the fourth direction
choice in (3) makes s₄ the optimal
decision. The first three answers are
fair together under either hypothesis.
They help predict what the common phase
will do to the final reading.

No fixed third direction can be
perpendicular to both the sum and the
difference of two orthogonal vectors.
Thus every optimal deterministic rule
needs feedback. Fixed settings have a
strictly smaller best score by compactness
and continuity of the optimized success
for four fixed settings. Private randomness
does not close this gap. Any randomized
rule optimal in (2) must attain the
optimum for almost every seed.

### What if the shared offset is fixed in advance?

The same best score applies if success
must hold for every sign and every
fixed U chosen before our private seed.
The uniform law already gives the upper
bound. In the proposed rule add the same
random rotation to all four x settings,
uniform among 0,1/5,2/5,3/5,4/5 turns.
On a fixed answer path W is a
trigonometric polynomial in U through
degree four. Averaging the five shifts
kills each nonconstant harmonic by the
geometric sum, exactly reproducing the
uniform path probabilities. This uses
the same offset on all four readings.

## Finite checks before scoring

These are checks of the comparisons and
of a restricted family of settings. The
analytic proof above covers arbitrary
settings. Both programs use integers and
exact rational arithmetic. Set S=10¹².

### Bound every competing branch

For L=6·2ᵖ with p=0,…,9, check the six
functions in the order 00, 0+, 0−, ++,
−−, +−. Write floor(i,n) for the floor
of S fᵢ(n/L), and ceil(i,n) for the
ceiling. Compute

    loᵢⱼ=max_{0≤n≤L} [floor(i,n)+floor(j,L−n)],
    hiᵢⱼ=max_{0≤n<L} [ceil(i,n+1)+ceil(j,L−n)].

These enclose S Mᵢⱼ by monotonicity on
each grid cell. In each maximum take
the smallest winning n, after rounding
as displayed. In `branches.csv` save 60
rows by increasing p then the order above.
Give L, the two indices as numbers 0,1,−1,
lo, its n, hi, its n, and hiᵢⱼ+hi₋ᵢ,₋ⱼ.
Reflect indices to use the saved order
for the opposite pair.

Require the bounds to nest with each
refinement and the limits proved above
to agree with the enclosures. In particular
check the known maxima for 00, 0−, −−,
and check the lower endpoints against
the analytic upper bounds for the other
three. At the last L require every mixed
sum of upper bounds (all pairs except 00)
to be strictly below 16S/5. Predict

* L=48 already suffices to separate all
  those sums from 16S/5.
* At L=3072 the largest of those sums
  comes from 0+ alone up to reflection
  and simultaneous index reversal.

### How accurately must we aim the last reading?

Keep the first three settings in the
proposed rule. On reading four point
along

    g(t)=(e+t s₃ d)/√(1+t²)

for +1 and against it for −1. Here t
denotes a slope, separate from the
reference phase. Keep the decision s₄.
Each sign gets success

    J(t) = 1/2 + (1/√2 + 3t/8)/(2√(1+t²)),                  (7)

by dotting B into g(t). The ideal slope
is 3√2/8. At zero this reproduces the
three-reading optimum.

For p=0,…,12 take all slopes j/q,
q=2ᵖ and j=0,…,q. Rank by exact success,
breaking ties toward smaller j. Save
13 rows in `angles.csv` by increasing p.
Record p, q, winning j, runner-up j,
the floor and ceiling of S times the
winning success, then the floor and
ceiling for the runner-up. Require the
best success to stay below (1) and to
increase or stay level with refinement.
Predict

* The first success above 90% occurs
  at p=1 with slope 1/2, and that slope
  stays best through p=4.
* The first success within 10⁻⁶ of (1)
  occurs at p=5.
* Every winning numerator is the nearest
  integer to q times the ideal slope.

### Independent methods and cost

The driver uses (5) and integer square
roots after clearing denominators. It
ranks slopes by the exact square of
2J−1 in the form x+y√2, comparing signs
by squaring only after checking the signs
of x and y.

The checker evaluates f₀ at both
candidates and takes the larger. It
reconstructs f₊ and f₋ from the endpoint
and stationary values before (5).
It finds each outward bound by rational
threshold tests and binary search.
For the angles it directly integrates
the products W on all sixteen paths for
both signs. Collect coefficients once
in the two components e and s₃d of the
unnormalized last direction. Check all
eight prefix masses and the two success
probabilities. Rank by disjoint rational
enclosures, refining as needed. Slopes
are distinct in score since the rational
part of (2J−1)² in (7) is strictly
decreasing for t≥0, and the √2 part
cannot cancel a nonzero rational. The
checker compares all headers, orders,
values and forecasts.

Fewer than 6200 grid points per function
and 8210 slope entries suffice. Use
standard Python with no inputs or random
choices. Aim for seconds on one CPU.
If a required control or replay fails,
leave the comparison unresolved. Report
all forecast misses including ties on
strict predictions.
