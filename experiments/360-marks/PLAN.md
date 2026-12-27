# 360 · Which bits help with the prime test?

[356](../356-blocks/) distinguishes coarse and fine
location hints for squares. A prime camera faces a
different obstacle. Knowing a count to within a short
interval gives different information from knowing
where an arrow lands on a circle.

We predict that even giving away **almost two thirds
of the binary digits as a block location** still leaves
the best score tending to 50% with a bounded number
of simple brightness comparisons. On the same lists
a single launch angle with a growing number of marks
can approach **75%** while its mark number takes a
vanishing fraction of the digits. We specify the extra
resolution, preparation and decision rule below.

## Predictions and budgets

Use [350](../350-signs/PLAN.md#what-comes-back-from-the-camera).
Choose a list by a fair coin and draw a uniform n on
the chosen list in [N,2N). One list contains primes.
The other contains composites surviving the removal
of all multiples of primes through z=⌊√(10 log₂ N)⌋.
All other logarithms below are natural unless marked.

Allow the same exact signs as in 350. A bounded number
of angles enter a real trigonometric polynomial of
bounded degree. The coefficients are unrestricted.
Each angle can be a real polynomial of bounded degree
in n or the movie in turns

    n x − 2tR(√(R²+n²)−R),        R>0,     |t|≤N^a

for fixed a≥0 and any position x in laps. The sign
can report a tie. Use measurable choices from N, both
lists, all previous answers and an independent private
seed. No further access to exact angles.

Replace the free block of 350 by [location questions
as in 356](../356-blocks/PLAN.md#test-and-information-budget).
One question chooses a partition into B≥2 contiguous
intervals of counts, learns which contains n and costs
log₂ B bits. Add these charges on the actual path.
The camera can change the cuts and B in response
to signs or locations. Charge for every location
question, including any initial hint.

* Fix 0<ε<2/3. With location cost capped at
  (2/3−ε) log₂ N bits and a fixed upper bound on
  expected sign count under each list, predict
  best accuracy 1/2+o(1). Fix all camera size and
  cost bounds before taking the supremum at each N.
* With unrestricted location cost but the same sign
  budget, accuracy at least 1/2+δ for fixed δ>0
  should require exceeding that location cap with
  probability at least 2δ−o(1) **on each list**.
* Now permit a separate device. At launch, read the
  nearest of Q equal marks at position 1/Q of a lap.
  Mark in advance those indices divisible by a prime
  in a chosen set above z whose product is Q. Say
  composite at those marks and prime elsewhere.
  Among such rules with log Q≤(log N)^β, 1/2<β<1
  fixed, predict limiting best accuracy 1−1/(4β).
  Under log Q=o(log N) predict a ceiling of 75%
  on the limit superior, attainable in the limit.
  This ceiling applies to the specified marking
  rule. We make no optimality claim for other uses
  of a growing number of marks or signs.

## Which short intervals work?

Use integer length h=⌈N^(1/3+ε/2)⌉. Let Λ(n) be
log p at powers of primes p and zero elsewhere.
Write e(u)=exp(2πiu), and use

    g_p(n)=p/(p−1) 1_{p does not divide n},
    W=∏_{p≤z} g_p,      W*=∏_{p<Y} g_p,
    Y=exp((log N)^(1/10)).

For every fixed degree d≥1 and A>0, all but
O_{A,d,ε}(N/(log N)^A) integer starts N≤s<2N
satisfy

    sup_P | E_{s<n≤s+h} (Λ(n)−W*(n)) e(P(n)) |
        ≤ (log N)^(−A),                                     (1)

over **all** real polynomials P of degree at most d.

This is [Matomäki, Radziwiłł, Shao, Tao and Teräväinen,
Theorem 1.1(ii), equations (1.1) and (1.4)](https://link.springer.com/article/10.1007/s00222-026-01408-6).
Use their X=N, θ=1/3 and exponent margin ε/4.
Both length bounds hold for large N. Use the circle
with filtration through degree d and F(u)=e(−u)
since the theorem conjugates F. Its complexity and
Lipschitz norm are fixed for d. Take the whole
interval in the supremum over progressions. Their
exceptional set is measured in real starts. For
integer h the tested sums are constant throughout
each [s,s+1), proving the integer count. Crucially
the supremum over polynomial phases is **inside**
the assertion about each good start.

### Account for the screen on these intervals

Uniformly on good intervals both conditional label
means of e(P) are

    E_{s<n≤s+h} W(n) e(P(n)) + o(1),                         (2)

and each label puts mass (h/N)(1+o(1)) on each
good interval contained in [N,2N). Here and below
choose A=4, for example. We detail the adjustments
from [331](../331-waits/PLAN.md#why-the-two-screens-can-be-compared).

* The comparison of W* to W by cubes of dimension
  d+1 uses only the cutoff sizes and a boundary
  error from counting shorter periods inside the
  interval. With the same inclusion-exclusion
  truncation as in 331 the accumulated boundary
  error is N^o(1)/h=o(1). Indeed the moduli and
  number of terms are bounded by fixed powers of
  (J+1)Y^J with J=⌊(log N)^(2/5)⌋, up to multipliers
  Y^O_d(1). Each period box crossing a face of the
  cube region occupies part of a boundary strip of
  thickness O_d(period), with total fraction
  O_d(period/h). The truncation gaps are unchanged.
  In [sum (4) of 331](../331-waits/PLAN.md#which-terms-survive-the-subtraction)
  the factors through z have bounded product, while
  each prime above z contributes O_d(p⁻³) in total
  absolute weight for nonempty choices. At least
  one is needed, giving o(1). Taking the cube norm
  yields the desired o(1) against the phases.
* W has mean 1+o(1) by its period dividing z!=N^o(1).
  Hence Λ has the same mean here. Powers with exponent
  ≥2 need a **local** count since h may be below √N.
  For each exponent j≥2 there are O(h/√N+1) possible
  bases by the variation of the j-th root. Summing
  O(log N) exponents and allowing weight log(2N)
  costs O((1/√N+1/h) log² N)=o(1) in the mean.
* Replacing the prime weights by log N costs o(1)
  by the bounded log variation. Removing primes
  from W costs O(z/log N)=o(1), since W≤z. The
  remaining weights are constant on each group.
  This proves (2) by normalization. The corresponding
  full-range mean weights also tend to one by
  [331](../331-waits/PLAN.md#return-to-reports),
  giving the claimed interval masses.

### Keep the exact signs

For any fixed cap m on comparisons, (2) implies an
o(1) probability gap for all events determined by
the signs, conditional on the good interval. To see
this apply [350](../350-signs/PLAN.md#when-a-mean-stays-large)
on that interval, fixing the seed and including
settings from all nodes of the sign tree.

1. The polynomial approximation of each movie for
   estimating continuous exponential means still
   has uniform error o(1) on the real interval.
   Indeed h=O(N^(2/3)) is shorter than the lengths
   used in 331. Use d at least ⌈4(a+2)⌉ and at
   least the polynomial degree allowed in the tests.
2. The fixed-cutoff reduction of W in 350 needs only
   that z^(2^(d+1)) z!/h tends to zero, which holds.
   The large-mean inverse and bounded-cost subgroup
   therefore work with h as the interval length.
   Restricting to a fixed residue and twisting by a
   fixed frequency in (n−s)/h still uses only degree
   d in (2). The small periods needed to identify
   the allowable residues and the limiting length
   law are at most a fixed multiple of z!.
3. The bounded slow angles are the exact same kind
   of algebraic functions as in 350, including the
   original square roots. The remaining angles fill
   their circles in the same limiting distribution
   under both labels. The [zero count and direction
   argument](../350-signs/PLAN.md#keep-a-tiny-brightness-difference-honest)
   handles arbitrary coefficients and equality.
   The uniformity follows by taking a sequence of
   offending good intervals if necessary.

## Choose a grid that avoids most bad intervals

For a fixed seed, cap the number of signs at m and
the location cost as in the prediction. These caps
may be enforced by stopping and flagging the first
request that would exceed either one. By [the tree
count in 356](../356-blocks/PLAN.md#let-the-camera-ask-where-to-look)
all the possible partitions together have at most
3^m N^(2/3−ε) cut points.

For each offset modulo h take all full tiles (s,s+h]
in the range with s≥N at that offset. Uncovered ends
have O(h) sites. Each bad integer start occurs at
most once across the h offsets. Thus some offset has
at most O(N/(h log⁴ N)) bad tiles. Use that offset
for the proof. Discard bad tiles, uncovered ends
and every tile crossing any of the cut points.
Together these occupy at most

    O_m(h + N/log⁴ N + h N^(2/3−ε)) = o(N/log N)

sites. Both lists have at least a constant times
N/log N members, so the discarded probability is
o(1) for either label.

On each remaining tile all location answers are
determined at the nodes where they might be asked.
The sign result applies there. Sum using the matched
tile masses and integrate the seed. The probability
gap of any event observable by the capped tree is
o(1). With expected sign count bounded by C, removing
the sign cap costs at most C/m per list. Take N large,
then m large. This proves the 50% limit with the
location cap.

Now allow more location bits. Truncate just before
exceeding that cap. At accuracy 1/2+δ or better,
the event of deciding prime has probability at least
2δ higher under primes. On paths never reaching the
flag its gap is o(1) by the truncated result. The
remaining gap is at most the flag probability under
primes. Reverse labels and use the event of deciding
composite for the other bound. Thus the cap is
exceeded with probability at least 2δ−o(1) on
each list. In particular expected location cost
divided by log₂ N has limit inferior at least 4δ/3
on each list, taking ε arbitrarily small. We do not
claim that the coefficient 2/3 is a sharp threshold.

## An angle with many marks

Choose a finite set S of primes above z and put
Q=∏_{p∈S} p with log Q=o(log N). For large N every
member of S is below N. Take the ideal launch arrow
at 1/Q lap. Its angle in turns is n/Q modulo one.
Label the marks 0,…,Q−1 around the circle. The
observed mark j is the remainder of n modulo Q.

Prepare the lamp by marking every p-th place from
zero, including zero, for each p in S. Light up at
the union of those places. Say composite when lit
and prime otherwise. No prime in the list can light
up. For the probability of missing the signal on
the other list put

    ρ = ∏_{p∈S} (1−1/p).

On all survivors of the original screen the fraction
unlit is ρ+o(1). Indeed over a complete period of
W times the lamp pattern the ratio is exactly ρ by
the Chinese remainder theorem. The period divides
Q z!=N^o(1), and W has mean one, so incomplete periods
cost o(1). The primes form only O(z/log N)=o(1) of
survivors. Thus **balanced accuracy is 1−ρ/2+o(1)**.
Equivalently if P,C count primes and surviving
composites, the exact lit fraction on composites
is the lit fraction on all survivors times (P+C)/C.
This correction can matter in small examples.

### How to spend the marks

The prime number theorem as [used in 331](../331-waits/PLAN.md#which-terms-survive-the-subtraction)
gives π(x)∼x/log x for the prime count, and by partial
summation Σ_{p≤x} log p ∼ x. Indeed the subtracted
integral of π(u)/u is o(x). For T≥z with log T/log z
bounded, another partial summation gives

    Σ_{z<p≤T} 1/p = log(log T/log z) + o(1).

The endpoint terms are O(1/log z) and the relative
error in integrating 1/(u log u) tends uniformly to
zero above z. In taking the log of ρ the sum of the
quadratic and higher errors is O(Σ_{n>z} n⁻²)=o(1).

Fix 1/2<β<1 and T=(log N)^β. Under log Q≤T the
terms of S above T add at most

    (log Q)/(T log T) ≤ 1/log T

to the reciprocal sum. The rest add at most
log(2β)+o(1) since log z∼(log log N)/2. This gives
ρ≥1/(2β)−o(1). Take all primes between z exclusive
and T/2 inclusive. They fit the budget eventually
by the sum of log primes, and have reciprocal sum
log(2β)+o(1). This proves the first marking optimum.

For general log Q=o(log N), use T=log N in the
same upper bound. Then ρ≥1/2−o(1). Take all primes
above z through Y₀=log N/log log N. This gives
log Q∼Y₀ and ρ→1/2, proving the 75% claim.

### What the camera and the decision cost

* Preparing the positions, the list S and the pattern
  is part of the design. Storing a separate flag at
  every mark uses Q bits. The pattern can also be
  specified by the list of spacings and tested on
  the observed index.
* One mark reading at launch requires resolution
  finer than half a mark, 1/(2Q) turn, to guarantee
  correct rounding. A position error below 1/(4NQ)
  lap suffices by itself. The returned index can be
  stored in ⌈log₂ Q⌉ bits. Knowing it specifies an
  arithmetic progression of possible counts. The
  location questions above specify intervals.
* The union of the selected marks can have many
  separated pieces. With exact brightness signs one
  can locate the mark in ⌈log₂ Q⌉ tests by repeatedly
  halving a consecutive arc of remaining marks using
  a rotated reference and a threshold. Decision on
  that index still needs the prepared pattern.
* More directly, ask one [full-brightness question](../350-signs/)
  at each position 1/p for p in S, stopping at the
  first yes. This gives the same decision. At the
  75% construction the maximum number needed is
  |S|∼Y₀/log Y₀ by prime counting, smaller in order
  than log Q. It still grows with N. There is no
  contradiction with the fixed sign budget above.

The first part gives no lower bound on the growing
number of simple comparisons needed without a location
hint, beyond excluding bounded expected cost. The
second part concerns one particular way of preparing
a pattern from small-prime spacings.

## Finite challenges before scoring

Use standard Python with integers and fractions. No
pilots or input tables. Work only with aggregate
classroom label counts. The tested ranges are far
too small for log N/log log N to outrun this screen,
so test the mark mechanism on actual small lists and
the product formula separately at larger cutoffs.

### Blocks and marks with the same index budget

Use N=2^10,2^13,2^16,2^19 and the screen z above.
Take the first j primes above z for j=1,2,3, with
product Q. In [readings.csv](readings.csv) save
N,z,j,Q,⌈log₂ Q⌉, the full counts P,C, the number
of lit composites and these exact scores.

1. Best decision from the index of one of B=min(Q,N)
   intervals split at N+⌊iN/B⌋.
2. The prepared lamp on Q marks.
3. Best decision allowed at each of those Q marks
   separately, even if different from the lamp.
4. The full-period estimate 1−ρ/2 for the lamp.
5. The estimate 1/2+(1−ρ)(P+C)/(2C) with prime
   removal. This is a prediction for a finite score
   and need not satisfy all bounds on actual scores.

For the two best decisions permit the observer to
know both lists when choosing the answers. In a
cell containing u primes and v screened composites
the best contribution to the accuracy is
max(u C,v P)/(2PC). The driver crosses out multiples
and counts labels in each cell. It builds the lamp
by marking the chosen spacings. The checker uses
individual classroom divisibility tests, counts
the overlap in each set of cells and checks the
lamp directly from the separate single-position
answers. Both use exact integer cutoffs.

Require no lit prime, agreement of lamp score with
one half plus half the lit fraction on composites,
and scores 1 to 3 between 1/2 and 1, with score 3
at least score 2. When Q≥N require both best scores
to be one. For j=1 require score 2 to match the
direct equality scores without blocks from
[350](../350-signs/gates.csv), known before scoring,
respectively 59/97, 48/83,
1493/2637 and 33923/61928.

For N=2^16 and 2^19 predict at each j that the
prepared lamp strictly beats the block index,
and that prime removal brings the estimate strictly
closer to the actual lamp score. At j=3 on each
of those two ranges also predict a strict improvement
from deciding separately at every mark. Few counts
per mark can leave imbalances even among the unlit
marks. A tie defeats a strict prediction.

### How quickly does the product approach its limit?

Use artificial integer screens Z=2^j for j=2,4,6,8,10
and upper cutoffs Y₁=Z^(3/2) or Z². Take every prime
above Z through Y₁. The limits from the reciprocal
sum for the ideal lamp scores are 2/3 and 3/4
respectively. These are complete-period comparisons
without finite populations or prime removal.

In [ideal.csv](ideal.csv) save j,Z,Y₁, the number of
primes chosen, ⌈log₂ Q⌉, ideal score in billionths
rounded to nearest with ties upward and limiting score
as a fraction. The driver uses exact integer products.
The checker uses outward rational bounds for the
successive factors of ρ and independently counts
the bits of Q. Use distinct prime enumerations.
Require the same rounding, a larger score at the
larger cutoff for each Z and fewer single-position
tests than bits in the mark index. At each upper
cutoff rule predict that the absolute score error
strictly drops at each increase of Z, and that the
error is below 0.001 at j=8 and j=10. Check with
unrounded bounds.

Order the 12 readings by increasing N and then j.
Order the 10 ideal scores by increasing j and then
upper cutoff. Compare every field and row count.
Keep all prediction misses. Leave tests affected by
disagreement or inconclusive bounds unresolved.
These tables cannot establish the limit for all
adaptive cameras.
