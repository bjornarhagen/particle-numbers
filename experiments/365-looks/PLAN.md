# 365 · Can the first angle tell us where to look next?

[362](../362-arcs/) compares all positions for
one launch reading. Now give the observer several
angles. Each answer can change all later settings.
Even a noisy **real** reading can select the next
position, with no continuity requirement.

We predict that this feedback leaves the best
limiting accuracy unchanged for the budgets below.
In small examples we predict an advantage from
letting the first answer choose the second look.

## Two instruments and their budgets

Use the same two lists as [360](../360-marks/).
Choose the label by a fair coin, then draw n
uniformly on the chosen list in [N,2N). Compare
primes with composites surviving the removal of
multiples of all primes through z=⌊√(10 log₂ N)⌋.
Other logarithms are natural.

Every look uses the **same n**. At any real
position x in laps the launch angle in turns
is nx modulo one. Allow N, both lists, the
past answers and an independent seed to enter
all settings and decisions. Require measurable
rules. Allow arbitrary preparation, computation
and position precision. No location hints,
later times or extra observations.

Set T=(log N)^α for fixed 0<α<1. Consider these
instruments separately.

1. At each look put up to exp(T) cut points on
   the circle. Report which open arc contains
   the angle, or which cut it hits exactly. For
   m≥1 cuts there are at most 2m answers, storable
   in ⌈log₂(2m)⌉ bits.
2. Report the angle plus independent uniform
   error on [−ε,ε], modulo one, using the chosen
   exp(−T)≤ε≤1/2 at each look. The error is fresh
   given all previous answers, the seed and n.
   This gives a real answer with a noise budget.

Allow up to d≥1 looks, where d can depend on N
and

    d log(2d) = o(log log N).

Also consider a fixed upper bound on the
**expected** number of looks under each list,
with the same per-look budgets on every path.
Take this bound at least one for attainment.
Fix the bounds before taking suprema.

Using [the real-zero gap (G) of 362](../362-arcs/PLAN.md#two-versions-of-the-prime-estimate)
predict in all cases the limiting best score

    1/2                    for α≤1/2,
    1−1/(4α)               for α>1/2.                         (1)

This gap is an external input from the October
2026 preprints of [Banks, Theorem 1.1](https://arxiv.org/pdf/2610.15483v1#page=2)
and [Kerr, Theorem 1](https://arxiv.org/pdf/2610.21099v1#page=1).
We also give a bound independent of those preprints.
For fixed d or bounded expectations, under a
common o(log N) bound on the log of the cut
count or reciprocal error, predict the sharp
limit superior ceiling of **75%** using (G).
For growing d we give a sufficient restriction
on that more general budget below.

## Compare one path at a time

First use the cut instrument. For the proof
allow an integer cap M≥2 with
log M≤T+O(log log N), so a few extra bits
are available for the noise argument. Fix the
seed and pad shorter paths with ignored constant
answers at position zero. There are at most
(2M)^d paths. Each leaf event is a box in

    n x mod 1,         x=(x₁,…,x_d),

where the positions are **fixed on that path**.
Each coordinate condition is a single arc, a
point or the whole circle. The box and the
positions can be different at every leaf.

Use two probability measures on counts. Let Π
give each prime weight log p and normalize by
the sum. Let S be uniform on all screen survivors,
including primes. Equivalently use the weight

    W(n)=∏_{p≤z} [p/(p−1)] 1_{p does not divide n}

and normalize. Each total weight is ∼N. The
two measures are within o(1) in total variation
of the respective desired laws by [362](../362-arcs/PLAN.md#compare-the-two-lists).
We restore those laws once after summing over
leaves. Write ρ₀=min(1,1/(2α)).

For any leaf event A we claim, uniformly,

    S(A) ≥ (ρ₀−o(1)) Π(A) − o((2M)^(−d)).                    (2)

The distinction between the two errors matters.
In the first we need no rate beyond o(1), since
the probabilities Π(A) sum to one. The second
error must pay for every leaf.

### Find a common denominator for the slow angles

Use integer frequencies h in the box |h_i|≤J.
Set

    J=⌈(M log N)^(8d+8)⌉,    L₀=d! (2J+1)^d,
    B=100(d+1),    C=B+d+3,    L_{i+1}=L_i^C.

The following estimates keep track of dimension.
We have log L₀=O((d+1)² log(M log N)). Consequently

    (d+1) log L_{d+1}
      = O((d+1)³ C^(d+1) log(M log N))
      ≤ (log N)^(α+o(1)).

Indeed log((d+1)³ C^(d+1))=O(d log(2d)).
All absolute constants in the estimates below
are independent of d unless displayed. For a
general budget it suffices that

    (d+1)³ C^(d+1) log(M log N) = o(log N),                  (3)

still with the stated restriction on d.

At scale L collect all rows h in the box such
that h·x is within L/N of a rational with
denominator at most L. These sets increase.
Among the d+1 transitions L_i to L_{i+1} for
i=0,…,d, at least one leaves the dimension of
the real span unchanged. Use L=L_i for that
transition. Write V for the common span.

Choose r independent rows from the smaller set
spanning V, with approximating denominators q_i.
Take any nonsingular r-column minor with determinant
Δ. Every row in the box in V is a linear combination
of the chosen rows with coefficients u_i/Δ.
By Cramer's rule |u_i|,|Δ|≤r! J^r≤L. Thus with

    b=|Δ| ∏ q_i ≤ L^(d+1),

for every such row

    h·x = a_h/b + δ_h,      a_h integer,    |δ_h|≤L³/N.      (4)

Indeed the sum of errors costs at most dL²/N.
Use b=1 in rank zero. No claim about an integral
basis of V is needed.

### Give away a residue and a short interval

For the proof only, split the counts by residue
modulo b and into L⁶ nearly equal consecutive
intervals. On each residue refine the intervals
further to fix the answer to every coordinate i
whose unit row e_i belongs to V. Indeed at this
residue (4) makes the angle an affine function
of n of slope at most L³/N in magnitude.
For nonzero slope each cut is hit at most
L³+1 times on the real interval [N,2N).
Keep exact integer hits as singletons if needed.
Zero slope gives a constant answer. This gives
O(L⁶+d M (L³+1))=O(L⁶) pieces per residue.
Each piece is an integer interval, used only
on its own residue.

Discard intervals of length below N/L^(2d+20).
Each individual site has probability at most
O(log N/N) under either law since W≤z. Even
counting all sites in each discarded interval,
the total cost is at most

    O(b L⁶ log N/L^(2d+20)) = o((2M)^(−d)).

For large N the prime law lives on reduced
residues only. In a remaining cell with reduced
residue and interval length H put

    a=H/(N φ(b)),    p=Π(cell)/a,    s=S(cell)/a,
    ρ_b=∏_{p′ prime, p′|b, p′>z} (1−1/p′).

Here φ counts reduced residues. We have
a≥L^(−3d−21), and the sum of a over such
cells is at most one. By [362, equations (2)
and (3)](../362-arcs/PLAN.md#two-versions-of-the-prime-estimate),

    s=ρ_b+o(1),     p≤1+o(1) using (G),
                   p≤2+o(1) without it.

The estimates apply to our log weights directly.
Indeed H=N^(1−o(1)) and b=N^o(1) uniformly by
(3) or the fixed α bound. The common period
of the screen and residue divides b z!, even
with repeated prime factors. The estimate (G)
applies to a real character induced from a
smaller conductor by the argument in 362.

Under the fixed α budget, log b≤(log N)^(α+o(1))
gives ρ_b≥ρ₀−o(1). Apply [360's bound](../360-marks/PLAN.md#how-to-spend-the-marks)
with any fixed exponent above max(α,1/2) and
below one, then let it decrease to max(α,1/2).
Under (3) alone use ρ₀=1/2. In either case
s is bounded away from zero.

## Compare angles inside a cell

Restrict Π and S to one retained reduced cell,
divide each measure by a and take the laws of
n x on the d-dimensional torus. Call the resulting
finite measures F and G with masses p and s.
Use e(t)=exp(2πit). Throughout the frequency box
we claim

    |∫ e(h·y) d(F−(p/s)G)(y)| = O(L^(−3)).                  (5)

For h in V the exponential is within O(L^(−3))
of a constant on the cell. Its rational part
is fixed and the drift is bounded by (4) times
the tile length at most 2N/L⁶. The constant
integrates to zero against the difference.

For h outside V we claim both Fourier integrals
separately have magnitude O(L^(−10)). Expand
the residue indicator using all b characters
e(jn/b), with sum of absolute coefficients one.
For each twisted slope h·x+j/b choose a reduced
approximation u/q with 1≤q≤D=⌊N/L^B⌋ and
error at most 1/(qD). We must have q>L^B.
Otherwise h·x is within 2L^B/N of a rational of
denominator at most bL^B≤L^(B+d+1). This puts
h into the set at scale L^C and hence into V,
a contradiction.

On the cell's interval, before dividing by a,
use the [minor arc estimates from 362](../362-arcs/PLAN.md#when-every-q-exceeds-k)
with K=L^B. The two endpoints remain comparable
to N. For the prime sum use [Vinogradov's
estimate as stated by Ruzsa and Sanders, Theorem
6.1](https://arxiv.org/pdf/0710.0644#page=10)
on the two prefixes and subtract the contribution
of higher prime powers. The latter costs at most
O(N^(−1/2) log² N) with the global normalization.
For W the geometric sums use the bound by the
reciprocal distance to the nearest integer for
any interval length. Thus the respective bounds
with global normalization are

    O(log⁴ N (L^(−B/2)+N^(−1/5))),
    O(L^(−B/4)+(z!)²/N).

Dividing by a loses at most L^(3d+21). Since
B/4=25(d+1), log⁴ N≤L and L^(3d+31)=N^o(1),
both final bounds are O(L^(−10)), as claimed.

### Exact ties and moving cuts

The answer on each coordinate with e_i in V is
fixed on this cell. If it conflicts with the
path, the cell contributes zero. Otherwise keep
only the conditions on the remaining coordinates.
For any such coordinate i all frequencies k e_i
with 1≤|k|≤J are outside V. This controls how
much mass can be near **any** endpoint.

Use the [Fejér kernel of 362](../362-arcs/PLAN.md#when-every-q-exceeds-k)
of order J, of integral one with coefficients
bounded by one. It puts O(J^(−1/2)) outside
distance w=J^(−1/2) of zero. To bound a strip
of width w on either side of a given endpoint,
convolve the indicator of the strip of double
width with this kernel. It is at least
1−O(w) on the original strip. Its integral
against either measure is O(w+J L^(−10))
by the preceding frequency estimates. Thus
each strip costs O(w), including a point answer.

Now convolve the box indicator in these remaining
coordinates with the product of the same kernels.
Away from all strips it changes by O(dw) by the
union bound. The strips themselves cost O(dw).
This polynomial has at most (2J+1)^d≤L terms,
each coefficient bounded by one. Apply (5) to
the polynomial and restore the original indicator.
For the event A on this cell this gives

    |F(A)−(p/s)G(A)| = O(dw+L^(−2)) = o((2M)^(−d)).

Here F(A) denotes evaluation on the corresponding
angle box and likewise for G. We never divide by
p, which could be small in the older estimate.
With (G), p/s≤1/ρ₀+o(1). Multiply by a, sum over
retained reduced cells, and restore discarded
pieces at the stated cost. The other residues
can only increase the survivor probability.
This proves (2). Without (G) replace ρ₀ in (2)
by ρ₀/2.

## Put the paths back together

Sum (2) over leaves giving the answer prime.
Integrate the seed and restore the actual laws.
The prime probability of this answer can exceed
the composite probability by at most 1−ρ₀+o(1).
With equal priors this gives accuracy at most
1−ρ₀/2+o(1). Without (G) the general bound
becomes 1−ρ₀/4+o(1), at most 87.5%+o(1).

For the noisy camera let η be a common lower
bound on every chosen ε. Simulate it by reading
M=⌈log N/η⌉ equal bins at each step and adding
independent noise with the requested width to
the bin center. Ties can be assigned to either
adjacent bin. Feed this real number into the
original rule, with no rounding afterwards.
At a common history the true and simulated
uniform intervals differ by a shift of at most
1/(2M), costing at most 1/(4Mη) in total variation.
Couple the common parts at each step. The chance
of any disagreement is at most d/(4Mη)=o(1).
This uses no regularity of the choice of the
next position. The simulated rule uses cuts and
a private seed. For η=exp(−T) the extra bits fit
the proof budget. For the general case use (3)
with this M.

A fixed bound on expected looks under each label
suffices. Truncate at any fixed d, paying at most
the bound divided by d under either law. Let N
grow first, then d. In each case one look already
attains the limits in (1) by [362](../362-arcs/).
The general ceiling is attained along suitable
budget sequences too. Even for the growing d
above take all prime spacings above z through

    Y=log N / [(d+1)⁴ C^(d+1) log log N].

Then log Y/log log N→1, so [360's product](../360-marks/PLAN.md#how-to-spend-the-marks)
tends to 1/2 and the log of the number of marks
is asymptotic to Y. One bin per mark or uniform
error up to one quarter of a mark works with (3).

## Finite challenges before scoring

Use standard Python integers and fractions. No
pilots or input tables. Work with the same two
lists as above at N=128,256,1024,8192. At each
N test q=25,29,33 in order. This includes a
repeated prime power within the screen, a prime
above it, and a modulus that shares one prime
with the screen at the smaller ranges.

Allow at each of two looks any position a/q with
integer a. Split the circle into two semicircles
at any rotation. Use two separate conventions.

* Binary. Each semicircle includes its starting
  point and excludes its endpoint in the direction
  of increasing angle.
* Ties. Return a third answer for a hit exactly
  on either dividing point.

All answers may be relabeled and the positions
and rotations may be tuned on the actual lists.
Compare the best one look, the best two set in
advance, and the best two with the second chosen
after seeing the first answer. Repetition is
allowed. Also compute the best possible score
after seeing the whole mark n modulo q.

### A finite menu for every rotation

Put m=(q−1)/2. For each a=1,…,m and r=0,…,q−1
use k=(an−r) modulo q in 0,…,q−1. In the binary
test use 0,…,m as one answer and the remaining
marks as the other. For ties separate zero.

This menu covers every relevant case. Positive
and negative slopes just reverse the order of
the q marks. The zero slope gives no information.
Any half-open semicircle contains m or m+1
consecutive marks. Choose the side with m+1 to
obtain the binary rule after rotation. With ties,
q odd allows only one dividing point to be on
a mark. The two sides then have m marks each.
Any rotation with no such hit can be matched by
merging one tie answer with a side. This also
works when the slope visits only some marks.
Count all q m menu entries, including repeated
partitions and entries with empty answer cells.

### Compare the trees

Write P,C₁ for the full prime and composite list
sizes and u,v for their counts in one observation
cell. The driver crosses out multiples and counts
labels by mark. Use weight u C₁−v P. For any
partition the best accuracy is

    1/2 + Σ_cells |u C₁−v P| / (4 P C₁).

For a fixed first question and each possible
second question form the sum of absolute weights
of the intersections **separately for each first
answer**. For a predetermined pair add these
sums before maximizing over the second question.
With feedback maximize separately before adding.
Maximize over the first question in both cases.

The checker uses individual classroom label tests.
Build the partitions from consecutive marks on
the circle. Count the overlap min(u C₁,v P) in
each cell. Minimize the total overlap using the
same two information budgets and subtract it
divided by 2 P C₁ from one. Independently verify
the reduction of rotations by checking every
slope and the cases on and halfway between the
possible boundary hits. With q odd these hits
are spaced 1/(2q) turn apart. A rotation without
a hit for the tie test need only be a merging
of a menu partition. Include zero slope as a
constant answer that any partition can simulate.

### Evidence and predictions

In `binary.csv` and `ties.csv` save N,z,q,P,C₁,
the menu size and the exact scores in order
for one look, a fixed pair, an adaptive pair
and the whole mark. Then save the number of
winning single menu entries, winning ordered
fixed pairs and winning first entries for the
adaptive test. Count an adaptive first entry
once however many choices of the second work.
Store only aggregate results. Compare every
field as an integer or reduced fraction and
both counts of 12 rows.

Require positive winner counts within the menu
sizes, the same whole-mark score under both
conventions, and all scores in the order

    1/2 ≤ single ≤ fixed ≤ adaptive ≤ whole mark ≤ 1.

At each N,q require the tie test to do at least
as well as the binary test for each observation
budget. Try the following stricter predictions.

* At q=29 and 33 for every N predict a strict
  advantage of feedback over a fixed pair under
  **each** convention. Also predict the adaptive
  tie score strictly beats the adaptive binary
  score.
* At q=25 for every N predict even the best
  single tie test falls strictly short of the
  whole mark.

Preserve every miss, including equality on a
strict prediction. A disagreement leaves the
affected comparisons unresolved. The finite
tests need no assumptions about zeros of
Dirichlet L-functions.
