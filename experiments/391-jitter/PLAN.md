# 391 · When do angle errors hide a turn?

With the [centered comparison of 384](../384-rotate/)
one well-chosen rotation can tell +1 from
−1 with certainty. Keep the center exact.
Now the angle itself changes by an unseen
random amount at every reading. Is the cost
of finding the signed count set by the one
count that loses the most contrast?

## Predictions and limits of the claim

Use the [same clouds, signed range and binary
instrument](../384-rotate/PLAN.md#model-and-forecasts).
Write angles in turns. Let the actual rotation
be x+U for chosen x. The reference phase t is
exact. The law of U is known and independent
of the wave, settings and previous data.
Draw a fresh U each time. Set

    c_m=E exp(2πi m U),       a_m=|c_m|,
    μ_m(x,t)=Re[c_m exp(2πi(mx−t))].

For any signed count −M≤m≤M, the answer is
±1 with probability (1±μ_m)/2. This follows
by averaging the centered law of 384. We have
c₀=1 and c_(−m) equal to the conjugate of c_m.
The [explicit waves](../384-rotate/PLAN.md#a-family-that-forces-a-cost)
ensure every count is possible. We assume
exact preparation of the nominal settings,
known gain and full access to this phase
comparison. We price independent answers only.

Let T be the least hard cap on readings giving
error at most ε on **every** count, allowing
feedback and independent randomness. Use
M≥1 and 0<ε≤1/4. Sort the M contrasts for
positive counts in increasing order as
a_(1),…,a_(M), counting ties separately.
All logarithms are natural unless marked.
For positive contrasts put

    Q = max_{1≤k≤M} log(k/ε)/a_(k)².

We predict the following.

* A zero contrast makes the two signs of
  that count indistinguishable forever.
  Otherwise T is finite. If a_(1)≤1/2,

      Q/16 ≤ T ≤ ceil(32Q).                                (1)

  The upper bound uses no feedback. Knowing
  only the weakest contrast can miss a factor
  of order log M at fixed accuracy.
* For uniform errors of full width w turns,
  exact loss occurs at rational widths whose
  reduced denominator is at most M. For the
  golden angle w=(3−√5)/2 the cost grows
  like M⁴ log(1/ε). Two independent copies
  of this error added at each reading give a
  triangular distribution and cost of order
  M⁸ log(1/ε).
* We will give a two-distance test for the
  cost at any positive uniform width in the
  regime of (1). Even a single fixed irrational
  width can have many almost equally weak
  counts along a sequence of ranges.

Here and below an order statement means
upper and lower bounds by positive constant
multiples. Q is a measure of difficulty.
Differences in Q need not order the exact
optima. We leave the optimal constants and
the general case a_(1)>1/2 open. With no
angle error the exact zero-error budget is
⌈log₂(2M+1)⌉ by 384.

## A finite menu that works for every error law

Let R₀ be the smallest power of two above
2M. At each step independently choose x
uniform on the R₀ marks j/R₀ starting at
zero. Choose t independently at 0 or 1/4
with equal chances. Take the count of maximum
likelihood, using the smallest on ties.

For distinct m,n, averaging over both settings
gives

    E(μ_m−μ_n)² = (a_m²+a_n²)/2.

Indeed t selects one of the two coordinates
of the complex difference. The cross term
averages to zero over x by geometric summation
since 0<|m−n|≤2M<R₀.

For the two sign laws at given settings, let
A be their affinity, the sum of square roots
of the products of corresponding masses.
As in [387](../387-arrows/PLAN.md#read-a-mark-with-many-binary-answers),

    A ≤ √(1−(μ_m−μ_n)²/4) ≤ 1−(μ_m−μ_n)²/8.

Where n beats or ties the true likelihood
for m, the latter is at most the geometric
mean. Summing this over answer strings and
averaging over independent settings gives
an error contribution at most

    exp(−b(a_m²+a_n²)/16)

for b readings. Drop the true contrast from
this bound. If m is nonzero, include its term
in the competitor list in place of zero's,
since a_m≤a₀. Thus at b≥32Q the total error
is at most

    2 Σ_{k=1}^M exp(−b a_(k)²/16)
       ≤ 2 Σ_{k=1}^M (ε/k)² ≤ 4ε² ≤ ε.

For the last sum compare 1/k² with 1/[k(k−1)]
for k≥2. Use log₂ R₀+1 random bits per
reading. A direct search takes (2M+1)b
likelihood factors. We allow arbitrary
computation and exact likelihood comparisons.

## Exact answer for the two signs of one count

Fix m>0. Write c_m exp(2πimx)=a exp(iθ)
and β=2πt. The two means for ±m are

    a cos θ cos β ± a sin θ sin β.

If a=0 every reading gives a fair coin for
either sign, including after earlier answers.
Otherwise choose θ=β=π/2 to obtain a binary
answer Y with means ±a. This single setting
can reproduce **any** other setting for the
pair. On receiving Y report a fresh binary
answer with conditional mean

    a cos θ cos β + Y sin θ sin β.

This lies in [−1,1] by Cauchy–Schwarz and
averages to the required mean. Repeat the
simulation after each answer. Hence even
an adaptive strategy using b readings can
do no better on the pair than b independent
copies of Y. With equal priors, majority is
optimal by comparing the two likelihoods.
Use a fair tie and both errors agree, giving
the optimum for the worse sign too.

With Z binomial on b trials of success
probability (1+a)/2, the exact least error
is therefore

    Pr(Z<b/2) + Pr(Z=b/2)/2.                                (2)

This includes a=0. For 0<a<1, the affinity
of the two product laws equals (1−a²)^(b/2).
The [variation bound of 384](../384-rotate/PLAN.md#a-bound-even-if-the-next-setting-uses-the-answers)
requires (1−a²)^b≤4ε(1−ε). At a=a_(1)≤1/2,

    b ≥ log(1/[4ε(1−ε)])/log(1/(1−a²))
      ≥ (3/20) log(1/ε)/a².

Use −log(1−a²)≤4a²/3 and
4ε^(4/5)(1−ε)≤1 as in 384.

## Many weak counts cost more

Compare a given procedure on a true count m
with a version that always receives independent
fair coins for its answers. Include the same
law for its random seed and pad both to b
steps. At each common history, the ratio of
the true probability of the next answer s to
the fair one is 1+s μ_m. The expected log
of this ratio under the true law is at most
μ_m²≤a_m² by log(1+r)≤r, ignoring outcomes
of zero true mass. The ratios multiply along
each path, so the expected log ratio between
the two transcript laws is at most b a_m².

For k≥2 consider both signs of each of
the k weakest positive counts. At least one
of these 2k labels is returned with fair-coin
probability q≤1/(2k). Under that true count
the probability p of this event must be at
least 3/4. Restrict the expected log ratio
to the event and its complement. Convexity of
y log y applied to the probability ratio
under the fair law gives the lower bound

    p log(p/q)+(1−p) log((1−p)/(1−q))
       ≥ (3/4) log(2k)−log 2 ≥ log(k)/4.

Indeed the entropy of a binary answer is
maximal at equal probabilities by differentiation.
Here q>0 because the fair law allows every
answer string at every seed. Thus b a_(k)²
is at least log(k)/4, also true at k=1.
Together with the pair bound this implies
b a_(k)²≥log(k/ε)/16 for each k. This proves
(1) including arbitrary feedback.

## Two distances for uniform errors

Use a uniform error from −w/2 to w/2 with
**full width** w>0 turns. We also allow the
sum of two independent such errors. Write
h=1 or 2 for the number added at each
reading. For h=2 the triangular law has
full width 2w. Direct integration and
independence give

    a_m = |sin(πmw)/(πmw)|^h,          m>0.

Thus if w=p/q in lowest terms, every
multiple of q loses all contrast. At
w=137/360 turns this first happens at 360.
We put 137 degrees into the error law.
This resonance follows from the fraction
chosen and supplies no evidence for a
connection to a physical constant.

Assume no zeros through M. Define

    d_m = distance of mw to the nearest integer,
    δ = min d_m,      η = min (d_m/m),      R = Mη/δ,

over 1≤m≤M. The first minimum measures
the closest approach to a whole turn.
The second measures the smallest change
in width needed to reach an exact zero.
These need not occur at the same m.

We claim

    Q is of order (w/η)^(2h) log(R/ε).                     (3)

In particular T has this order if a_(1)≤1/2.
The latter holds whenever Mw≥1 since
a_M≤(1/(πMw))^h.

### Upper bound

The M+1 points 0,w,…,Mw on the unit circle
in turns are at least δ apart in circular
distance. Thus δ≤1/(M+1). Let q realize
the minimum δ. Then 1≤R≤M/q. At most
2⌊d/δ⌋ of the M positive counts have d_m≤d
for 0≤d≤1/2, by counting on each side of
zero. Since 2d≤sin(πd)≤πd in this range,

    a_(k)^(1/h) ≥ max(2η,kδ/M)/(πw).                       (4)

The two bounds come from the individual
minimum η and the ordered distances. For
k≤2R use log(k/ε)≤log(2R/ε). Above this
cutoff log(k/ε)/k^(2h) decreases. This
proves the upper order in (3).

### At least R/4 counts are weak

If η=δ/q, all ⌊M/q⌋ multiples of q through
M have d_m/m≤δ/q=η. Otherwise let m realize
η. The fractions nearest to w with denominators
q and m must differ. Their distance is at
least 1/(qm), so

    1 ≤ m(δ+qη) < 2mδ.

Thus m>M/2. For 0≤j≤⌊R/4⌋ take n=m−jq.
As jq≤M/4 and jδ≤Mη/4,

    n≥m/2,       d_n≤mη+jδ≤3mη/2,      d_n/n≤3η.

In both cases at least k≥max(1,R/4)
contrasts are at most (3η/w)^h. We have
log(k/ε)≥log(R/ε)/2 since ε≤1/4.
This proves the lower order in (3).

### Near a rational width

Take w=p/q+e>0 with p/q reduced, q≤M and
0<|e|≤1/(4qM). The multiples of q have
d_m=m|e|. For all other counts
d_m≥1/q−M|e|≥3/(4q). Hence δ=q|e|,
η=|e| and R=M/q. For example, the width
1/2+1/(8M²) costs order

    M⁴ log(M/ε)

for h=1 and M≥2. The least contrast has
order 1/M². Just that one sign pair would
cost order M⁴ log(1/ε), by the lower bound
above and the product affinity upper bound
of [384](../384-rotate/PLAN.md#a-bound-even-if-the-next-setting-uses-the-answers).

For a fixed irrational example use

    w=Σ_{j≥1} 10^(−j!).

Truncation at j gives a fraction with
denominator q=10^(j!) in lowest terms for
j≥2. Its positive error is below 2q^(−j−1).
This proves irrationality since a different
fraction with fixed denominator b would
give error at least 1/(bq). Take M=q².
The near-rational test applies for large j
and R=√M. Thus the extra log M can be
necessary even for one fixed width.

## Exact steps at the golden angle

Take φ=(1+√5)/2, w=φ^(−2). Start F₀=0,
F₁=1 and add consecutive terms. We show
that for every F_j≤M<F_(j+1), j≥6,
the weakest contrast occurs at F_j alone
and **rank one** sets Q. Thus Q stays
constant between these Fibonacci numbers
for each ε and h.

For j≥2 the identity

    F_j w−F_(j−2)=(−1)^j φ^(−j)

follows by induction. Put d=φ^(−j) and
r=F_(j−1)/F_j, so 1/2≤r≤2/3 by the
recurrence for j≥3. For 1≤m≤M let p
be nearest to mw. Write

    (m,p) = A(F_j,F_(j−2)) + B(F_(j−1),F_(j−3)).

The coefficients are integers because
the determinant has magnitude one, starting
at j=3 and reversing sign at each step.
Then

    0<A+rB<1+r,       d_m=d |A−φB|.

If |A−φB|<φ² then −2<B<2, by subtracting
the two expressions and dividing by φ+r.
For B=−1 we need A≥1, contradicting this
strict bound. For B=0 we have A=1 and for
B=1 we have A=0. Thus only F_j and F_(j−1)
have distance below φ²d. In particular δ=d.

Compare the hth roots of the contrasts with
that at F_j. At any other m outside this
pair the ratio is at least

    (3/5) sin(πφ²d)/sin(πd) > 3/2.

Indeed F_j/M>3/5, φ²d≤φ^(−4)<3/20,
and sin y/y≥1−y²/6 gives more than .96
at the larger argument using π²<10.
Also φ²>2.61. At F_(j−1) the same reasoning
gives at least (3/2)·.96φ>3/2.

For ranks 2 through 5 this already beats
√(log(k/ε)/log(1/ε)). For ranks 6 through
9 at least one of the first k counts must
have d_m≥3d, by spacing. The ratio there
is at least

    (3/5) sin(3πd)/sin(πd) > 5/3,

using d<1/17. For k≥10 use (4) and
sin(πd)≤πd to get at least 3k/(5π).
Each bound strictly exceeds the required
square root, using ε≤1/4 and monotonicity
of log(k/ε)/k². Raising to h=2 only
increases these ratios. Thus

    Q = log(1/ε) [πF_j w/sin(πφ^(−j))]^(2h).              (5)

Since F_j=[φ^j−(−φ)^(−j)]/√5 by induction,
F_j φ^(−j) tends to 1/√5. Consequently
Q/[M^(4h) log(1/ε)] has

    limsup (5w²)^h,       liminf (5w²)^h/φ^(4h).

Use the two ends of the constant steps.
These give the orders for T by (1).
The two limiting constants concern Q only.

## Checks and challenges before scoring

Use standard Python only. No pilots or
input tables. The finite challenges below
use estimates by hand from the width
fractions, the Fibonacci argument and the
near-rational rule. Compare all fields,
row counts and order. Keep every missed
forecast including equality on a strict
one. A failed control, unresolved rounding
or disagreement leaves that result open.
The probability and limit arguments above
require proof review.

### Small exact sign tests

Use a=0,1/8,1/3,1/2,1 and b=0,…,3. Take
the cosine and sine pairs of θ and β
independently from (1,0), (0,1), (3/5,4/5).
At all nine settings require the simulation
probabilities to lie in [0,1] and reproduce
the sign laws exactly. The driver minimizes
the equal-prior error with feedback among
these settings, tracking both likelihoods
along each history and choosing the smaller
mass for the error at each leaf. Compare
with (2). The checker enumerates the strings
of the optimal signs Y for (2) and checks
both errors. Its check of the simulation
proves no adaptive strategy in this menu
improves that error. For both programs use
exact fractions throughout.

### Which width is harder?

Fix ε=1/100. In `widths.csv` give 359 rows
in order M=2,…,360. Use h=1 with

    G = (3−√5)/2,          A = 137/360.

Give M followed for each of G,A in that
order by the four integers

1. m with weakest contrast,
2. rank k maximizing Q's expression,
3. m at that rank,
4. ceil(Q).

Finally give the sign of Q(G)−Q(A), using
the unrounded values. Sort tied contrasts
by increasing m. Prefer the smallest rank
on a tie for Q. For a zero use the smallest
blind m, k=1, the same m and −1 for infinite
cost. Count infinite Q as larger than any
finite Q. We expect no ties except exact
zeros. Require (5) at G throughout M≥8,
with the predicted weakest m. Require Q
nondecreasing in M for each fixed width.

Predict Q(G)>Q(A) at M=2. Before M=360
predict exactly ten changes in the sign,
at the following new values of M.

    3, 5, 8, 13, 21, 34, 42, 55, 113, 144.

Test the number and the set separately.
In particular predict that **42** changes
the preference even though A has already
had a weak count at 21. Predict k=2 for A
at 42 and predict rank one for G even below
eight. The final step to M=360 is separate.
There A must go blind for the first time.

### Vary the shape and proximity to a rational

In `resonances.csv` give 95 rows. Use these
menus, in order, still at ε=1/100.

| Menu | w | h |
| ---: | --- | ---: |
| 1 | G | 1 |
| 2 | G | 2 |
| 3 | A | 1 |
| 4 | A+10⁻⁸ | 1 |
| 5 | 1/2+1/(8M²) | 1 |

Within each use M increasing through

    2, 4, 8, 16, 32, 64, 128, 256, 359, 360, 361,
    512, 720, 1024, 1080, 1440, 1800, 2048, 4096.

Save menu, M, number of zero positive
contrasts, the least m realizing δ and
the least realizing η, then R as a reduced
fraction. For G require that both least
indices coincide and use R=M divided by
that index. Give the same four fields as
in the width comparison. Add lower and
upper bounds for the best single-reading
score (1+a_(1))/2 on the **known weakest
sign pair**, in units of 10⁻¹⁵ rounded
outward. End with ceil(Q/16) and ceil(32Q)
as lower and upper bounds on the reading
budget for the **full signed range**.
At exact zeros put R=0, use both score
endpoints at 1/2 and −1 for both budgets.

Require zeros precisely at multiples of
360 on menu 3. For every other row require
positive ordered budgets, 0<a_(1)≤1/2,
1≤R≤M and (4) at every rank. Require
at least R/4 contrasts at most (3η/w)^h.
Check the exact steps of (5) on both G
menus at M≥8. Require the repeated rows
of the two tables to agree. Check that
menu 2 has squared contrasts from menu 1.

* Predict different minimizers of δ and η
  for A at M=359, namely 113 and 247.
* Predict on menu 4 for every M≥360 that
  k=⌊M/360⌋, with weakest contrast at
  360k and rank k at 360. At M=4096
  predict the one-reading score on that
  pair strictly between .500000013 and
  .500000014.
* On menu 5 predict k=⌊M/2⌋ throughout.
  At M=4096 predict Q divided by its
  first-rank term strictly between 2.64
  and 2.66.

### Independent arithmetic

Use exact fractions for rational distances
and compare the distances at G using rational
enclosures for √5. For η these comparisons
can use the nearest fractions with equal
fractions detected exactly. Compute all
contrasts by enumeration and bound all logs
and sines. Use at least 192 fractional bits
when rounding intermediate values outward.
Refine when adjacent values cannot be
separated. Compare ranks, inequalities and
predictions **before** rounding to the
storage grids. Detect zero sines by exact
integer tests. For equal Q across consecutive
ranges compare the maximizing m and k
directly, using that the law is unchanged.

* The driver uses integer square roots and
  π=16 arctan(1/5)−4 arctan(1/239). Evaluate
  sin(πd_m). For log y on [1,2] sum twice
  the odd powers of (y−1)/(y+1) divided by
  their exponents.
* The checker uses bisection for √5 and
  π=4 arctan(1/2)+4 arctan(1/3). Evaluate
  cos(π(1/2−d_m)). For log y on [1,2] sum
  the powers of 1−1/y divided by their
  exponents. Verify the claimed extremal
  ranks against every other rank and check
  the storage bounds by adjacent grid tests.

The π identities follow from tangent
addition with the angles in the first
quadrant. Use alternating series bounds for
arctangents and trigonometric functions on
that quadrant, after terms decrease. Reduce
logarithms by powers of two, using log 2
itself. Bound either log tail by replacing
all remaining divisors with the first and
summing the resulting geometric series.
Cache repeated angles and log arguments.
There are at most 4,096 contrasts in a row.
Aim for seconds to a few minutes per pass
on one CPU.
