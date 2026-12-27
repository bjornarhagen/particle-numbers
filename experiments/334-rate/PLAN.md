# 334 · How much better than chance?

[331](../331-waits/) showed that a bounded number of noisy
readings leaves the best accuracy tending to 50%, even if
the camera can wait any fixed power of the range. How fast
does the advantage disappear? Can feedback or a longer
polynomial wait slow that decay?

## Predictions

Keep the populations and measurement model of 331. Toss
a fair coin, then choose a uniform prime or a uniform
screened composite from [N,2N). A composite passes if no
prime through z=⌊√(10 log₂ N)⌋ divides it. One reading
returns an angle in turns, modulo one,

    n x − t νₙ(R) + error,
    νₙ(R) = 2R(√(R²+n²)−R).

The count n is hidden. Position x is unrestricted, radius R
can be any positive number, and |t|≤N^a for any fixed a≥0.
Use independent uniform errors on [−ε,ε] with **fixed**
0<ε<1/2. Impose a **fixed cap** of m≥1 reports. Allow
the observer both lists, an independent private seed, the
short block containing n as in 331 and all prior reports.
Use measurable settings, stopping and decisions based on
these alone. The errors are independent of n and the seed.

Predict the best balanced accuracy has the form

    1/2 + Θ(1/z).

The constants can depend on a,m,ε. We claim the same for
an observer using any polynomial phases in n of a fixed
bounded degree ≥1, with unrestricted real coefficients.
Also allow a mix of these and the displayed readings.

For the lower bound even one reading suffices. Let p be
the first prime above z. Take t=0 and x=1/p. Predict
that the best decision from **this angle alone** achieves

    1/2 + (1−2ε+o(1))/(2z).

Predict this is also **optimal to leading order for one
reading**, even with the free block and polynomial phases
above. We do not claim a sharp constant for more readings.
At N=8,192 the
[menu in 327](../327-retune/adaptive.csv) favored 1/13,
exactly the first prime above z=11. But at N=1,024
it favored 1/29 over 1/11. We will test how much these
choices can be explained by one residue missing from
one of the lists.

## Where a gain of order 1/z comes from

Use e(v)=exp(2πiv) and the notation of 331. Each block
has X<n≤X+H with X comparable to N and H comparable to
N^(3/4). On it define

    g_l(n) = l/(l−1) when the prime l does not divide n,
             0 otherwise,
    W = ∏_{l≤z} g_l,    W* = ∏_{l<Y} g_l,    Y=exp((log X)^(1/10)).

Use natural logs unless a base is shown. Eventually Y
exceeds every fixed power of z. Replacing the von Mangoldt
weight Λ by W* in a block mean against any fixed-degree
polynomial phase costs O_A((log N)^(−A)) for every fixed A,
uniform in the coefficients. This is the [short-interval
theorem used in 331](https://arxiv.org/pdf/2204.03754#page=3),
with the same cutoff and interval lengths. We need a
different comparison between W* and W to get a sharp rate.

### A periodic part and a slowly changing part

Write N^o(1) for a bound smaller than N^δ for every fixed
δ>0 eventually. A lower bound N^(−o(1)) has the reverse
meaning with N^(−δ). All such statements here are uniform
in the permitted choices. They also apply along arbitrary
sequences of the data.

Take U to be W or W*. For any positive integer q=N^o(1)
write U_q for just the factors of U at primes dividing q.
Let b(n) be q-periodic and bounded by one in magnitude.
Let f(n) also be bounded by one with sum of absolute
successive changes over the block at most N^o(1). Then

    E_block U(n)b(n)f(n)
      = (E_{r mod q} U_q(r)b(r)) (E_block f(n))
          + O_A((log N)^(−A)).                               (1)

In particular U has mean one to this accuracy. To verify
(1), use the [truncations of 331](../331-waits/PLAN.md#replace-interval-averages-by-local-factors)
on just one form n. Removing the constant multiplier ≤Y,
the product asks for no bad prime divisibilities.
Inclusion-exclusion through J=⌊(log N)^(2/5)⌋ gives
at most (J+1)Y^J=N^o(1) terms 1_{d divides n} with
d≤Y^J. Its pointwise error is bounded by the gap to the
preceding truncation. In the model uniform over a full
period of U and q together, the mean gap after restoring
the multiplier is ≤Y(log Y)^J/J!, smaller than every
fixed inverse power of log N. In the block the same
holds by counting multiples with error ≤1 per term.
These L¹ bounds survive multiplication by b and f.

For each term the periodic factor 1_{d divides n} b(n)
has period dq. Subtracting its period mean gives partial
sums bounded by 2dq. Summation by parts against f costs
N^o(1)/H in the block average, still so after summing
all terms and restoring the multiplier. Return to the
full-period product using the same gap bound. The Chinese
remainder theorem makes each prime outside q independent
of the residue mod q and of the other primes, with
normalized factor of mean one. This proves (1).

### One missing residue

The prime number estimate in [331](../331-waits/PLAN.md#which-terms-survive-the-subtraction)
gives p∼z, since for every fixed c>1 the interval (z,cz)
contains a prime eventually. Use (1) with q=p, b(n)=e(hn/p)
and f=1. Under W the residue mod p is uniform to the stated
error in its Fourier averages. Under W* it is uniform on the
nonzero residues to that accuracy. The latter holds for Λ
as well by the short-interval theorem. In particular Λ has
block mean 1+O_A((log N)^(−A)).

Fourier inversion costs at most p times the uniform bound
on the coefficient errors in total absolute error over the
residues. Take A large before dropping the log weights.
Combine blocks with weights H/N and normalize. Prime
powers with exponent ≥2 cost O(N^(−1/2) log² N) overall.
Replacing log weights on primes by log N **after** inversion
changes the probability law by O(1/log N) in total variation
(TV), since log n differs from log N by at most log 2. Thus
the prime and W laws on residues differ from their respective
ideal laws by o(1/z) in TV. This also bounds the error after
adding angular noise.

The ideal W angle law is a mixture of the ideal prime angle
law with weight 1−1/p and the noise centered at zero with
weight 1/p. The prime angle density tends uniformly to one
up to choices of endpoint values. Any arc of length 2ε
contains 2εp+O(1) nonzero grid points. The TV between the
noise alone and the uniform circle is 1−2ε. Hence the actual
prime and W angle laws have TV (1−2ε+o(1))/p.

Throughout the whole range the normalized W law is exactly

    ρ (prime law) + (1−ρ)(screened composite law).

Indeed all passing counts have equal W weight. The prime
fraction ρ is O(z/log N)=o(1), since W≤z and the block
means are near one. Therefore removing the primes multiplies
the TV from primes by 1/(1−ρ). This identity also holds for
any common observation rule. Under equal priors the best
accuracy is (1+TV)/2. This proves the predicted lower
bound and the one-setting constant.

## Which phases can have a large mean?

We first give a short inverse estimate for ordinary
polynomial sums. On 1,…,L let

    P(u) = α₀ + α₁u + … + α_d u^d.

If the absolute mean of e(P) is at least L^(−o(1)),
there is a common denominator q=L^o(1) with

    α_j = b_j/q + O(L^(−j+o(1))),    1≤j≤d,                  (2)

for integers b_j. Degree d is fixed. Write ‖x‖ for distance
to the nearest integer. For d=1 this follows from the
geometric sum bound min(L,1/‖α₁‖), using L at zero.

### Proof by differences

For d≥2 difference d−1 times. With S the original sum
and β=d! α_d we get

    |S|^(2^(d−1)) ≤ C_d L^(2^(d−1)−d)
        Σ_{|h_i|<L} min(L,1/‖β h₁…h_{d−1}‖).

Indeed square a sum and group pairs by their difference.
Each inner sum is over the intersection of two intervals
and has phase P(u+h)−P(u). Take absolute values. At each
repetition after j differences apply Cauchy–Schwarz before
squaring the inner sums, paying at most (2L)^j terms.
Thus the exponent after j differences is 2^j−j−1.
The last phases are linear with the displayed slopes.

The average minimum on the right is ≥L^(1−o(1)).
Since each term is ≤L, at least L^(d−1−o(1)) tuples
have value at least half this average. Zero products
account for O_d(L^(d−2)) tuples. Each nonzero absolute
product r occurs at most L^o(1) times. In fact a prime
with exponent e contributes binom(e+d−2,d−2) choices
of distribution among factors, and there are at most
2^(d−1) signs. For any δ>0 the binomial is ≤(d−1)^e
and thus ≤l^(δe) for all sufficiently large primes l.
For each remaining prime the same bound holds up to
a fixed factor by polynomial growth in e.

Consequently with R=L^(d−1) we have at least
M=R L^(−o(1)) distinct integers r in [1,R] with
‖βr‖≤η=L^(−1+o(1)). Two of them differ by some
v≤R/(M−1)=L^o(1). Set γ=‖vβ‖≤2η.

Some residue class modulo v contains ≥M/v good integers.
If γ>0 the unwrapped sequence there advances in steps
of ±γ over a distance at most Rγ/v. The count within η
of an integer is at most

    (2+Rγ/v)(1+2η/γ).

All terms after expansion except 4η/γ are o(M/v).
Thus γ≪ηv/M=L^(−d+o(1)), also true if γ=0. This
proves (2) for the leading coefficient with q₀=d!v.

Split into progressions mod q₀ to make the rational
leading phase constant. The remaining degree-d term has
variation L^o(1) or less in its exponential by the error
bound. Summation by parts on a progression carrying at
least |S|/q₀ of the sum in magnitude gives a prefix on
which the sum for the lower-degree terms alone has
magnitude ≥L^(1−o(1)). This prefix has length L^(1−o(1)).
Apply induction in the progression index i starting at one,
with u=s+q₀ i and |s|≤q₀. Replacing i by (u−s)/q₀
multiplies the common denominator by at most q₀^(d−1)
and preserves all the stated error orders by the
binomial formula. Combine denominators with q₀ to
finish (2).

### Apply this to either screen

Fix B>0. Suppose for U=W or W* we have

    |E_block U(n) e(P(n−X))| > z^(−B).

The inclusion-exclusion approximation in (1) has L¹
error o(z^(−B)). The sum of absolute coefficients is
N^o(1), so some progression of multiples in the block
has unweighted sum of magnitude ≥H N^(−o(1)). Its
length is at least this large and its step is N^o(1).
Use (2) and undo this progression just as in the
induction step. This gives a representation

    P(u) = A(u)/q + F(u),     q=N^o(1),

where A has integer coefficients and zero constant.
Reduce q and all its coefficients together. The constant
in F is unrestricted. Its coefficient at u^j for j≥1
is at most H^(−j) N^o(1) in magnitude. In particular
e(F) has variation ≤N^o(1) over the block.

By (1) the complete mean of e(A(n−X)/q) with weights U_q
has magnitude at least z^(−B)/2 eventually. It factors
over the prime powers l^j exactly dividing q. Indeed the
additive character mod q splits into characters mod l^j
with unit multipliers, by the Chinese remainder theorem.
The weight on each factor is either uniform on all
residues or uniform on those indivisible by l. Each
local mean has magnitude ≤1.

For l>z and N large, l>d. At least one nonconstant
coefficient is nonzero modulo l even after translation
and multiplication by the local unit. Call the resulting
polynomial G. Each such factor has magnitude at most
l^(−c_d), say c_d=2^(−d), for large N.

* At j=1, let e₀ be the degree modulo l. For a uniform
  input on the field, difference e₀−1 times as above,
  now with normalized sums over the whole field. The
  2^(e₀−1) power of the magnitude is at most the chance
  of a zero step among e₀−1 independent steps, at most
  (e₀−1)/l. Indeed otherwise the final nonconstant
  linear character averages to zero. This also covers
  e₀=1. Omitting multiples of l costs at most 2/l.
* At j≥2 average first over shifts by multiples of
  l^(j−1). These do not change the weight. All terms
  beyond the linear term in the shift vanish modulo l^j.
  The average vanishes unless G′ is zero mod l. This
  happens on at most d−1 residue classes by the
  polynomial root bound. The magnitude is at most
  (d−1)/(l−1).

Therefore only O_{B,d}(1) distinct primes larger than z
can divide this q. Small primes can occur freely.

## Keep the whole likelihood bounded

As in [331](../331-waits/PLAN.md#return-to-reports),
pad early stops and replace the finite-radius phases by
polynomials on each block. The history TV cost is
O_{a,m,ε}(N^(−1/4)). Let d≥1 bound the resulting degrees
and any other allowed polynomial degrees.

Smooth each box density on the circle by the nonnegative
trigonometric polynomial

    (1/K) |Σ_{j=0}^{K−1} e(jv)|²,      K=z².

It integrates to one. At distance t from an integer its
value is at most min(K,1/(4Kt²)) by the geometric sum.
Its first absolute moment in distance is O(log K/K).
Translating the box by t costs ≤t/ε in L¹, so the total
history cost is O_{m,ε}(log K/K)=o(1/z) by telescoping
conditional densities.

At a fixed block, seed and report vector the smoothed
likelihood is L(P(u)), u=n−X. Here P is the vector of m
phase polynomials determined by this path. L is the product
of the shifted error densities, as a function of the m
ideal angles. It is bounded by (2ε)^(−m) and has only
frequencies h∈ℤ^m with |h_i|<K. Each Fourier coefficient
has magnitude ≤1. We will prove

    |E_block (W*−W)(n) L(P(u))| ≪_{m,d,ε} 1/z.                (3)

Bounding each term separately by O(1/z) would lose too
much when summing the frequencies.

Among frequencies with |h_i|<K call h significant if the
absolute block mean of U(n) e(h·P(u)) exceeds z^(−B)
for either screen, with
B=2m+3. Take independent significant vectors h₁,…,h_r
spanning all significant vectors over the reals. Restrict
L to frequencies in that span, calling the result L₀.
The omitted terms cost at most 2(2K)^m z^(−B)=o(1/z)
in (3). Crucially

    sup |L₀| ≤ sup |L|.

Indeed translate L by linear combinations of a basis of
the perpendicular space, averaging each coefficient of
the translation uniformly over [−T,T]. As T increases,
every frequency outside the span vanishes in the average
by integrating a nonconstant exponential. Frequencies
in the span stay unchanged. This works termwise since
the sum is finite. If r=0 use just the constant term
and (1) with q=1.

### A common denominator for the retained frequencies

For each selected h_i write h_i·P=A_i/q_i+F_i as above.
Choose r columns of the row matrix of these vectors
with a nonzero determinant Δ. Solve for a vector P₀
of rational polynomials, supported on these columns,
such that h_i·P₀=A_i/q_i. A common denominator is

    q = |Δ| ∏ q_i,      |Δ| ≤ r! K^r.

Thus q=N^o(1), with O_{m,d}(1) distinct prime divisors
above z. This last claim uses the size of Δ as well as
the prime bound for each q_i. For any retained h the
coefficients of its expression in the h_i basis have
magnitude ≤r! K^r by the same determinant bound.
Consequently for F=P−P₀ each e(h·F) has variation at
most N^o(1), even if individual coordinates of F need
not have small variation.

Apply (1) to each retained frequency with this common q.
Take A large enough to absorb the (2K)^m terms. Putting
the terms back together gives for either screen

    E_block U(n) L₀(P(n−X))
      = E_block E_{v mod q} U_q(v) L₀(P₀(v−X)+F(n−X))
        + o(1/z).

The two residue laws on the right differ only by
conditioning on avoiding multiples of the primes l
dividing q with z<l<Y. The probability removed is at
most Σ 1/l=O(1/z), since there are boundedly many
such primes. The sup bound on L₀ proves (3). The
estimates are pointwise in the path, so the proof
requires no measurable choice of basis across paths.

### Finish the comparison

By the short-interval theorem one can replace W* in
(3) for the full L by Λ, with o(1/z) error after
summing the (2K)^m Fourier bounds. Integrate over
the report circles and seed, and weight each block by
H/N. The angle domain and seed law have mass one and
the block weights sum to one. Both arithmetic weights
have mean 1+o(1/z) by (1) and the same theorem. Thus
normalization costs o(1/z). Prime powers, log weights
and prime removal are handled as for the single angle.
Including the block in the history keeps the bound
because we estimated each block separately. Restoring
the original angles gives the asserted O(1/z) advantage.

All constants may depend on the fixed cap and the
fixed precision. This proof does not assert the same
sharp rate with only a bound on **expected** cost,
or with a noise width decreasing with N.

## The exact leading constant with one reading

Fix a seed and block. With one reading the polynomial P
is fixed before any angle is observed. The significant
frequencies and any rational approximation selected above
can therefore be held fixed as the reported angle varies.
All transfers to polynomials, two screens and smoothed
densities above cost o(1/z), apart from the final comparison
of the two residue laws. Prime removal multiplies by 1+o(1).

If the significant span is zero, only the equal constant
terms matter, up to o(1/z). Otherwise it is the whole
line, so L₀=L. Reduce P₀ to its least common denominator
q for the nonconstant coefficients, leaving its constant
zero. This only removes prime factors. The same periodic
approximation still holds with F=P−P₀. Thus, up to o(1/z)
in integrated error, we compare two actual circle laws.
For U=W or W*, take an independent uniform n on the
block and v modulo q with normalized weight U_q. Report

    P₀(v−X)+F(n−X) + smoothed error   modulo one.

Only primes l dividing q with z<l<Y differ between
the two residue laws. Call these the active primes.
There are O(1) of them. No active primes gives zero gap.

### A second smoothing applied to the difference

Write J=⌊z^(c_d/2)⌋, with c_d from the complete-mean
bound. Use the same nonnegative kernel as above with
J in place of K. For any arc I of length 2ε, anywhere
on the circle, its normalized indicator changes in L¹
under translation by v by at most ‖v‖/ε. Indeed only
the two swept endpoint arcs of length ‖v‖ can change
membership, including for a wrapped arc. The bound
survives convolution with the first kernel. Integrating
against the second kernel costs at most

    (2/ε) ∫₀^(1/2) t min(J,1/(4Jt²)) dt
       = O_ε((1+log J)/J).

This is uniform over every shift and every mixture of
shifts. The signed difference of the two residue laws
has sum of absolute masses O(1/z) by conditioning.
Consequently smoothing their **difference** of reported
angle densities costs only o(1/z) in L¹. Smoothing
either angle law alone costs o(1).

For every 0<|h|<J, multiplication by h preserves a
nonconstant coefficient modulo each active prime in
the local numerator. Thus each active prime contributes
a factor of magnitude ≤z^(−c_d) to the h-th Fourier
coefficient, under either law. The factors from F,
other primes and both smoothing kernels have magnitude
at most one.

With **at least two** active primes, telescope the
difference of the products over them. Each summand
changes one factor by ≤2/l≤2/z, retaining at least
one other factor ≤z^(−c_d). Summing over <2J frequencies
gives o(1/z), since the constant terms agree. The
gap remains o(1/z) after undoing the second smoothing.

With **one** active prime l, the W* angle law is o(1)
in TV from the uniform circle. Indeed summing <2J
nonconstant coefficients gives O(J z^(−c_d))=o(1)
and undoing the second smoothing costs o(1). Under W
the angle law mixes this law with the law conditional
on l dividing v, giving the latter weight 1/l. The
conditional law is a mixture of translated noise boxes,
including the first smoothing in the translations.
Its TV from uniform is at most 1−2ε by convexity.
Hence the gap is at most

    (1−2ε+o(1))/l ≤ (1−2ε+o(1))/z.

This estimate is uniform in the block and seed. Restoring
the o(1/z) errors and averaging gives the desired upper
bound. The first unchecked prime attains its leading
constant using neither a wait nor the free block index.

## Tests before scoring

Use standard Python with integers and fractions in
`rate.py` and independently in `check.py`. No pilot,
external data or input tables. We test the lower-bound
mechanism and the complete-mean controls. The upper
bound on all histories depends on the proof.

### Why 1/13 could win

For N=2^10, 2^13, 2^16, 2^19 test x=1/q, q=2,…,31,
t=0 with ε=1/64 or 1/16. Use just the angle with no
block index. In this grid the first prime p above z
always belongs to the menu. Check the exact cutoff by
2^(z²)≤N^10<2^((z+1)²). Generate the classroom labels
by crossing off multiples. Independently check by
divisibility. No individual labels need saving.

In `angles.csv` save N,z,p,q,ε, both population sizes
and the following exact quantities.

* TV for the actual populations given the noisy angle.
* The difference in probabilities, screened composite
  minus prime, for falling within ε of angle zero.
  Assigning composite on this arc gives accuracy
  one half plus half this difference.
* TV for the ideal residue laws from W* and W. Use
  uniform residues coprime to q against uniform residues
  avoiding just the prime divisors of q through z,
  then add the same angular noise. This uses the
  complete-period model with the larger cutoff beyond
  31. No numerical size assumption about Y at these N.
* That ideal TV multiplied by (P+C)/C, where P,C are
  the two population sizes. This tests a finite
  approximation motivated by the exact prime removal
  identity. It is a prediction for the actual TV,
  with no guarantee at a particular N.

The driver sweeps the arc endpoints, adding densities
and integrating positive differences. The checker uses
equal cells on an integer mesh containing all endpoints
and integrates the lesser density to obtain overlap.
For ε=1/64 require equality to discrete residue TV
since the arcs are disjoint up to endpoints. When q=p
the zero-arc difference at this width must equal the
fraction of screened composites divisible by p.

Independently require ideal TV zero for q with all
prime factors ≤z. For q=p require

    (1/p) [1 − Σ_{j=1}^{p−1} max(0,1−‖j/p‖/(2ε))/(p−1)].

This is the overlap of the zero noise arc with each
nonzero noise arc subtracted from one, then divided
by p. On the zero arc the single box density is at
least the mixture density. When 2p is in the menu
require the same ideal TV there, since the odd residues
give a rotated p-point grid with one point removed
for the stronger screen.

The two smaller ranges calibrate the comparison. At
ε=1/64 require reproduction of the [327](../327-retune/adaptive.csv)
single-setting linear winners, using the least q in a tie.
They are q=29 with TV 4671/13289 at N=1,024 and q=13
with TV 13/83 at N=8,192. At the latter range test
whether the zero arc accounts for that entire gap.
These menu winners were known before the plan.

Hold out N=2^16 and 2^19 at both widths for three
guesses at each range and width.

1. The first unchecked p attains the largest actual
   TV in the menu, allowing ties.
2. At q=p the zero arc accounts for at least 95%
   of the actual TV.
3. At q=p the adjusted prediction is closer than
   the raw ideal TV and lies within 15% of actual TV.

Even a win in the whole menu says nothing about
optimality over all real positions.

### Complete means at prime powers

In `powers.csv` take l=5,7,11,13,17,19, exponent j=1,2,
degree d=2,3 and c=0,…,l−1. Use G(n)=n^d+c n.
Use either all residues modulo l^j or just those not
divisible by l. Write L for the number used. Save
l,j,d,c, the choice, L, the number r of roots of G′
among the allowed classes modulo l and the mean

    V = E_h |E_n e(h G(n)/l^j)|²

over uniform h not divisible by l, modulo l^j. This
tests average squared size. It cannot establish the
uniform bounds for every frequency.

The driver counts ordered pairs agreeing under G
modulo l^j and l^(j−1), giving counts A and B.
Subtracting multiples of l from a geometric sum gives

    V = (l A−B)/[(l−1)L²].

For j=1 the checker counts the diagonal and off-diagonal
solutions from G(x)−G(y) divided by x−y, using x+y+c
or x²+xy+y²+c. For j=2 the checker keeps only derivative
roots as in the complete-mean proof and sums over those
classes using the character average.

Require 0≤V≤1 and the following controls.

* For j=1 on all residues and d=2 require V=1/l.
  The collision partners satisfy x=y or x+y=−c and
  there is one common solution.
* For j=1 on all residues with d=3 and c=0 require
  V=2/l when l is 1 modulo three and zero otherwise.
  Check directly on each tested field the number of
  cube roots of one. Every nonzero cube has exactly
  that many preimages by division.
* At j=2 require V=r/(l−σ)² with σ=0 for all residues
  and σ=1 when excluding multiples. For each derivative
  root the lifts give the same phase. Cross terms vanish
  after averaging over h. Only the cubic can have two
  such roots, and then they are opposite nonzero numbers
  with images −2x³ distinct modulo l.

As a test of the explanation by complete cancellation,
predict at each l and for both choices of residues that
for the cubic the **maximum** V over all c at exponent
two is less than one half that at exponent one. Also
predict at least one c where V vanishes at exponent
one but is positive at exponent two among all tested
cases. A drop in the maximum need not be pointwise.

Compare all fields and row counts. Keep every miss,
including ties defeating a strict prediction. A
disagreement between implementations leaves affected
tests unresolved.
