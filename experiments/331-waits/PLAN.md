# 331 · Can waiting a power of the range help?

[327](../327-retune/) allowed a noisy camera to choose its
settings in response to previous readings. At bounded radius,
waiting up to a constant times the count range left the best
accuracy approaching 1/2. With unlimited waiting, one tick
could instead carry a whole prepared table of answers.

We predict **every fixed power of the range still gives only
chance accuracy in the limit**. Allow every positive radius,
even a new one for every reading. Also tell the observer a
short interval containing the count, free of charge. The
intervals and the two populations are specified below.

The proof will compare two different cutoffs on small primes.
We predict the leading term of that comparison, then try to
break it in exact finite models and test how accurately a
polynomial describes the turns on a short interval.

## What the camera knows

Use [318](../318-screen/). Draw a fair label. Given one
label take a uniform prime from [N,2N). Given the other,
take a uniform composite in the same range with no prime
divisor through z=⌊√(10 log₂ N)⌋. Write n for the count.
Take N an integer large enough for both populations.
Use natural logarithms unless a base is shown.

Let q=⌊N^(1/4)⌋. Split [N,2N) at the integers
N+⌊jN/q⌋ for j=0,…,q. Give the camera the index of the
half-open block containing n. Write its integers as
X<n≤X+H, so X is one less than the left endpoint and
H is between N^(3/4)/2 and 2 N^(3/4) for large N.

One report is the angle

    n x − t νₙ(R) + error   modulo one,
    νₙ(R) = 2R(√(R²+n²)−R),    R>0.

Choose any position x in turns. For any fixed real a≥0
allow |t|≤N^a. Use independent uniform angular errors on
[−ε,ε], 0<ε≤1/2, independent of n and a private seed.
Allow the observer both lists and an independent seed.
Settings, stopping and the final decision are measurable
functions only of that information, the block and previous
reports. No extra exact angles or frequencies. The limit
uses fixed ε and a common finite bound on the expected
number of reports under each label. We also seek necessary
costs when the precision and number of reports can grow.

Use TV for the largest probability gap over events. With
equal priors the best accuracy from a history is (1+TV)/2.
We bound TV including the block, seed and stopped history,
uniformly over all allowed rules. The claim is for the
average over the blocks with their actual probabilities.

## Make the frequency polynomial within each block

Write u=(n−X)/X, d=2u+u², r=R/X and w=d/(1+r²).
Then

    νₙ(R) = 2X² r √(1+r²) √(1+w) − 2R².

Use the binomial series through term K=⌈4(a+2)⌉ in w.
For large N we have 0≤w≤d=O(N^(−1/4))<1. The alternating
tail after the constant has decreasing absolute terms.
The first omitted term gives the bound in turns

    |t| 2X² |binom(1/2,K+1)| d^(K+1) r/(1+r²)^(K+1/2).       (1)

The last factor peaks at r=1/√(2K) by differentiation.
This bound is uniform as R tends to zero or infinity.
The same argument bounds every nonconstant coefficient
of d^j before multiplication by t by O_K(X²), since
r/(1+r²)^(j−1/2)≤1 for j≥1.

Expand in u and also discard all powers above K. The
extra cost in turns is O_K(N^(a+2) u^(K+1)). Thus on
each block the ideal angle is within C_a N^(−1/4)
of a polynomial in n of degree at most K. The finite
tests of (1) below keep **all** powers arising from
the first K terms in w. Trimming in u is only used to
improve the degree in the proof.

## Why the two screens can be compared

Set e(v)=exp(2πiv). Let Λ(n)=log p for powers of a prime p
with positive exponent and zero otherwise. At each prime p
set g_p(n)=0 if p divides n, and p/(p−1) otherwise. Use

    W(n) = ∏_{p≤z} g_p(n),
    W*(n) = ∏_{p<Y} g_p(n),       Y = exp((log X)^(1/10)).

The cutoff Y depends on the block. Eventually Y exceeds
every fixed power of z. For any fixed A>0 and degree K,
uniformly in all real polynomials P of degree at most K,

    |E_{X<n≤X+H} (Λ(n)−W*(n)) e(P(n))| ≪_{K,A} (log N)^(−A).

This is [Matomäki, Shao, Tao and Teräväinen, Theorem 1.1(ii)
and (1.1)](https://arxiv.org/pdf/2204.03754#page=3).
Take their θ=5/8 and interval exponent margin 1/16.
Use the circle ℝ/ℤ with ℝ at levels zero through K and
zero thereafter. The polynomial sequence P has vanishing
differences of order K+1. The circle and the Lipschitz
function e have fixed complexity and norm for this K.
Taking the whole interval is allowed by their supremum.
The constants need no numerical evaluation here.

### The sharper comparison we will test

Fix k≥2. Set V={0,1}^k and D=2^k. For ω in V write

    L_ω(y) = y₀ + Σ_{j=1}^k ωⱼ yⱼ.

Average over all integer y for which every L_ω lies in
the block. Predict the following asymptotic formula,
uniform over our blocks for fixed k.

    E_y ∏_{ω∈V} (W*−W)(L_ω(y))  ∼  C_k / (k z^k log z).       (2)

This is the 2^k power of the local U^k norm of W*−W,
with normalization as in [327](../327-retune/PLAN.md#a-bound-for-all-polynomial-phases-at-once).
For a prime p and S⊆V let

    A_p(S) = E_{y mod p} ∏_{ω∈S} g_p(L_ω(y)),
    c_p(S) = E_{y mod p} ∏_{ω∈S} (g_p(L_ω(y))−1),
    C_k    = ∏_p A_p(V).

Each modular average is uniform over all k+1 coordinates.
The product for C_k is positive and converges, as shown
below. The constant concerns the two models W*,W only.
It gives no matching lower bound for a camera's advantage.

### Replace interval averages by local factors

Expand the left side of (2) by choosing W* at S and W
elsewhere. For one such choice its unsigned average equals

    ∏_{p≤z} A_p(V) ∏_{z<p<Y} A_p(S) + O_{k,A}((log N)^(−A))    (3)

for every fixed A. Here are details since taking the full
period of W* inside one block would be unjustified.

Remove the constant multipliers from the chosen product.
Their total is at most Y^D by telescoping over all integers
from 2 through ⌊Y⌋. For each prime p<Y call divisibility of
at least one of its tested forms a bad event. Its modular
probability β_p is at most D/p. For a set of such primes
with product m, the simultaneous modular probability is
∏β_p by the Chinese remainder theorem.

For m≤H this probability differs from the corresponding
block average by O_k(m/H). Indeed the cube region has
at least a constant times H^(k+1) lattice points by
taking y₀ in the middle half and |yⱼ|≤H/(8k) for j≥1.
Split space into boxes of m consecutive integers on
each axis. Full boxes give the modular probability.
A partially occupied box forces some form within
(k+1)m of a boundary. There are O_k(H^k m) such points
inside since |yⱼ|≤H and the coefficient of y₀ is one.

Bound the probability of no bad event by the two successive
inclusion-exclusion truncations at orders J−1,J, with
J=⌊(log N)^(2/5)⌋. This works pointwise since the partial
alternating sums for l>0 bad events through order j<l
are (−1)^j binom(l−1,j). There are at most (J+1)Y^J
terms, each with m≤Y^J=exp(O((log N)^(1/2))). After
restoring all multipliers, the accumulated block error
is at most N^(−3/4+o(1)). In the modular model the gap
between truncations costs at most

    Y^D (Σ_{p<Y} β_p)^J / J! ≤ Y^D (D log Y)^J / J!.

Here the harmonic sum starts at two. This decays faster
than any fixed power of 1/log N, for instance by
J!≥(J/e)^J. The modular product lies between the same
truncations. This proves (3).

### Which terms survive the subtraction?

For nonempty S write h(S) for the rank modulo p of the
rows (1,ω) with ω in S. Then

    |S| ≤ 2^(h(S)−1),      |c_p(S)| ≪_k p^(−h(S)).

For the first bound, choose h(S) independent columns
including the initial ones column. The projected rows
remain distinct. For the second, write
g_p−1=(1−p 1_{p divides n})/(p−1). Expanding the
numerator gives terms

    (−p)^|T| p^(−h(T)),     T⊆S,    h(∅)=0.

Their magnitudes are largest at T=S since adding a row
raises rank by at most one. This proves the bound after
division by (p−1)^|S|. With at most three distinct rows
the rank bound and the number of rows force independence.
Thus c_p(S)=0 for 1≤|S|≤3 by centering.

At S=V the rank is k+1 from the origin and unit vectors.
Deleting any one vertex preserves it because a square
through that vertex expresses its row using the other
three. Hence every proper-subset term in the numerator
loses at least a factor p. Since D is even,

    c_p(V) = p^(−k−1) (1+O_k(1/p)).

Also A_p(S)=Σ_{T⊆S} c_p(T)=1+O_k(p^(−3)). Each A_p(V)
is positive by choosing y₀=1 and all steps zero. This
proves the claims for C_k.

Now sum (3) over S with sign (−1)^(D−|S|). After taking
out the common product over p≤z we get exactly

    Σ_{(T_p)} ∏_{z<p<Y} c_p(T_p),     union of all T_p = V,    (4)

up to the stated block errors. Indeed a term occurs for
every S containing this union. The alternating sum is
zero unless the union is V, when it is one. The empty
choice at any prime contributes c_p(∅)=1.

For a fixed nonempty choice T of at least four vertices
put l(T)=⌈log₂ |T|⌉≥2. Summing absolute contributions
over one prime costs O_k(z^(−l(T))) by the rank bound
and comparison with a sum over integers. For any cover
using at least two primes with nonempty choices,

    2^k ≤ Σ 2^l ≤ 2^(Σ l − 1),

by 2^a+2^b≤2^(a+b−1) for a,b≥2 and induction. So
for each fixed number of these primes the total is
O_k(z^(−k−1)) when that number is between 2 and k+1.
For more primes the sum is at most
Σ_{j>k+1}(C z^(−2))^j/j! with C depending on k, by
ignoring coverage and counting distinct primes without
order. This is smaller still.

The remaining terms in (4) use one prime each, giving

    Σ_{z<p<Y} c_p(V) = Σ_{p>z} p^(−k−1) + O_k(z^(−k−1))
                     ∼ 1/(k z^k log z).

The omitted tail above Y costs O_k(Y^(−k)). To see the
last equivalent, the dyadic count in 327 gives
π(x)∼x/log x for the number of primes through x. Indeed
sum the dyadic asymptotics down to √x, with any rounding
errors O(log x). The ratios to x/log x on the successive
intervals are bounded by a constant times 2^(−j) and tend
to 2^(−j−1) starting at j=0. The smaller numbers contribute
at most √x. Partial summation now gives

    −π(z) z^(−k−1) + (k+1) ∫_z^∞ π(t) t^(−k−2) dt.

The integral is asymptotic to z^(−k)/(k log z) by scaling
t=zv and dominated convergence. Together with the small
prime product this proves (2).

## Return to reports

Take k=K+1, D=2^k and E=(z^k log z)^(−1/D).
By [327](../327-retune/PLAN.md#a-bound-for-all-polynomial-phases-at-once)
the mean of (W*−W)e(P) over a block has magnitude O_k(E).
Indeed translate the interval to start at one and extend
by zero to the cyclic group of size (2k+2)H. The degree
bound makes the phase vanish in every alternating cube
sum and the group norm bounds the absolute mean.
Combining with the short-interval theorem gives the same
estimate for (Λ−W)e(P).

The mean of W alone on a block is 1+O(z!/H) by complete
periods, since its period divides z! and its mean on that
period is one. Hence Λ has mean 1+O_k(E) there as well.
Powers of primes of exponent at least two cost at most
O(√N log² N/H) in this mean by counting bases and
exponents. Replacing prime weights log p by log N
costs O(1/log N) because the block has O(H/log N)
primes. Removing primes from W costs O(z/log N) since
W≤z. These errors are all O_k(E), also with phases of
absolute value one. Each remaining population has a
constant weight within its support, with mean weight
1+O_k(E) on every block and thus overall.

Consequently for *any* choice of one polynomial P per
block the difference between population averages of e(P)
on that block, using full population denominators and
zero outside, is O_k((H/N)E). This simultaneous bound
allows even the revealed block index.

For a cap m≥1 pad early stops with ignored reports of
constant phase zero. Replace each ideal phase by its
block polynomial. The density of a uniform box changes
by at most the displacement divided by ε in L¹. At a
fixed previous path both strategies choose the same
setting. Telescoping conditional densities and integrating
later reports first therefore costs at most
C_a m N^(−1/4)/ε in L¹ for each population. This avoids
approximating a large Fourier harmonic directly.

Now use the [smoothing of 327](../327-retune/PLAN.md#how-the-observation-budget-enters)
with 0<η≤1. Its L¹ cost per group is at most mη.
At a fixed block, seed and vector of reports the smoothed
likelihood is an absolutely convergent sum of phases of
degree ≤K with coefficient sum in absolute value at most
F^m, F=C log(e/η)/ε. Apply the block bound termwise and
integrate over seed and angles. Summing H/N over the
blocks gives one, so

    TV ≤ mη + C_a m N^(−1/4)/ε + C_a E F^m.                   (5)

At fixed ε,m let N grow and then η decrease. A fixed
bound on expected reports suffices by discarding paths
longer than m and then increasing m. More quantitatively,
for accuracy at least 1/2+δ with δ>0 fixed set η=δ/m.
At least one of the last two terms must reach δ/2. Thus

    m log[(C/ε) log(e m/δ)]
      ≥ (k log log N / 2 + log log log N)/D − O_{a,δ}(1).

Indeed the last term of (5) gives this bound by taking
logs. If instead m/ε is at least a constant times N^(1/4),
the left side already exceeds log(m/ε) for C≥2. For
expected budget L in each population take m=1+⌈2L/δ⌉
and use δ/2 in the cap result by Markov's inequality.

In fact allow unlimited times, still with fixed precision
and bounded expected reports. Let T be the largest |t|
used on a path, zero for an empty path. For accuracy at
least 1/2+δ with fixed δ>0, under **each** population
and for each fixed a≥0 we must have

    Pr(T>N^a) ≥ 2δ − o(1).

Indeed stop immediately before the first setting beyond
the time limit and flag that stop. The truncated history
has TV tending to zero. In the full experiment the event
of deciding prime has probability at least 2δ higher
under primes. On paths within the limit this gap is o(1)
since the event together with no flag is visible in the
truncated experiment. The rest of the gap is at most the
flag probability under primes. Use the decision composite
and reverse the labels for the other bound. Thus both
expected maximum waits individually must grow faster
than every fixed power for a fixed advantage at all
large N. The unlimited-wait example in 327 takes its
target labels in advance.

## Exact challenges before scoring

Use standard Python with integers and fractions in
`waits.py` and independently in `check.py`. No pilot
and no input tables. These tests probe the two analytical
approximations. Neither one searches for a label code.

### When is the polynomial accurate enough?

In `taylor.csv` take the right endpoint n=X+H with

    j=4,8,16,32,64,     X=2^(4j),     H=2^(3j),
    a=0,1,2,6,          t=X^a,        K=4(a+2),
    r²=s/(2K),          s=1/16,1/4,127/128,1,129/128,4,16.

Use the untrimmed polynomial in w above. Record j,a,K,s,
the absolute error in unwrapped turns and its upper
bound (1), each rounded down in units of 2^(−100).
Compare also the signed error before rounding in the
positive accumulated phase tν, true minus approximate.
Require it positive here since K is even. Require
it below (1) and above (1)
times 1−w. Check every rounded value including the
largest and smallest radii.

The driver forms the polynomial by the binomial recurrence.
Bound both square roots in

    2t X² √(r²(1+r²)) (√(1+w) − polynomial in w)

by integer square roots with mesh 2^(−3072) or finer.
For (1) square the bound before taking its scaled integer
square root. The checker instead uses the alternating
tail, independently computing binomial coefficients from
central binomial numbers. Use 192 and 193 successive
omitted terms to bracket it. Compare the resulting
positive products after squaring. Resolve any exact
bound equality by rational squaring.

Require (1) largest at s=1 for each j,a. Try three more
predictions on the actual errors, comparing at full
precision with certified bounds.

* In each j,a group the largest error is below 1/64
  turn exactly when j≥K on this grid.
* For j=4,a=0 the worst tested s is 129/128, slightly
  above the peak of the bound. A smaller w reduces
  cancellation against the second omitted term.
* For each j≥16 and each a the worst tested s is 1.

### Can several primes outweigh the one-prime terms?

In `cubes.csv` use k=2,3 and
z=1,2,3,5,7,11,13,17,19,23,29. Use Y=32 and the entire
period of W* in every cube coordinate. Thus (3) is exact
without the error. This small complete-period model
isolates the prime contributions in (2). It does not
simulate the interval endpoints.

Per k,z save exact fractions for

* the common multiplier ∏_{p≤z} A_p(V),
* the full average of the product of W*−W,
* the remaining factor (4) after dividing by the multiplier,
* its one-prime part Σ_{z<p<32} c_p(V),
* the simpler prediction Σ_{z<p<32} p^(−k−1).

For each p the driver enumerates all modular cubes and
counts their sets of vertices avoiding zero. This gives
every A_p(S) by counting sets containing S and multiplying
by (p/(p−1))^|S|. Evaluate the alternating sum over S
using these factors. The checker instead computes c_p(S)
from modular ranks and the expanded numerator. Start
with weight one on the empty set, then for each new
prime distribute every current weight on U to U∪T
with multiplier c_p(T) for each T. The final weight
on V gives (4). Use the centered expansion also for
the common multiplier.

Require exact agreement, positivity of all five quantities,
and equality of (4) to the one-prime part when z=29.
Check c_p(T)=0 on every nonempty set of size ≤3. For
k=2 also require (4) to equal
∏_{z<p<32}(1+(p−1)^(−3))−1. Here the only nonempty
support is the full square. Its expanded numerator has
value p−1 since each proper subset is independent.

These further guesses are deliberately stronger than
the limit in (2).

1. The one-prime part strictly exceeds the simpler
   prediction at every tested k,z.
2. The terms covering V with at least two primes have
   positive sum whenever two or more primes remain.
3. For k=2 and z≥5 the one-prime part gives over 99%
   of (4). For k=3 and z≥13 predict over 95%.

Record every failed comparison separately. Disagreement
between implementations or intervals too wide to settle
a decision leaves affected tests unresolved. No numerical
check here establishes the uniform accuracy bound. It
depends on the short-interval theorem, the cube comparison
and the argument for feedback.
