# 327 · What if the camera can retune every time?

[318](../318-screen/) fixed the instrument before increasing
the range. Could a different choice of position and time for
**each range and each previous answer** undo its result?

Use the same two populations. Toss a fair coin, then choose n
uniformly from either the primes or the screened composites
in [N,2N). Keep a composite only if none of the primes through
z=⌊√(10 log₂ N)⌋ divides it. Both groups exist for large N.
We compare their entire noisy histories. The total variation
distance TV is the largest gap in probabilities of an event.
With equal prior probabilities the best accuracy is (1+TV)/2.

## Predictions

In [305](../305-movies/) write e(v)=exp(2πiv), x in turns
and t in units of one quadratic revival. A calibrated movie
gives e(nx−tνₙ) with one of two frequency laws.

* **Quadratic** νₙ=n². Predict TV tends to zero uniformly in
  **all** positions and times, even with feedback. In fact
  permit any polynomial phase in n of fixed bounded degree.
* **Finite radius** νₙ=2R(√(R²+n²)−R), 0<R≤R₀ for fixed R₀.
  Predict the same for |t|≤C N with any fixed C. With no
  time limit predict **perfect accuracy in one reading**
  for a suitable single fixed R and noise level. This
  construction takes the desired labels as input before
  scheduling the reading. It should even work with arbitrary
  binary labels changed separately on each range.

Use a common bound on expected report count under either
population and independent angular errors uniform on
[−ε,ε] modulo one with 0<ε≤1/2 fixed for the convergence
claims. The observer knows N and may know both lists.
Allow a private seed independent of n. Each setting, the
stop rule and the final answer use only N, that seed and
previous reports. All rules are measurable. Each new error
is independent of the seed, n and previous errors. No exact
intermediate results are available. We also seek a necessary
trade between report count and precision if they can grow.

Two competing explanations are worth testing. The old
limit might depend on keeping away from settings tuned to
the range. Or the finite-radius movie might act like a
linear phase for *every* choice of time because the error
in approximating each frequency goes to zero.

## A bound for all polynomial phases at once

Let D_d be the supremum over real polynomials P of degree
at most d and prefixes [N,Y] of the block of

    | E_prime 1_{n≤Y} e(P(n)) − E_screened 1_{n≤Y} e(P(n)) |.

Use full population denominators even on short prefixes.
For each fixed d≥1 we claim, with some c>0 that can change
between bounds,

    D_d ≤ C_d (log log N)^(−c),      D₁ ≤ C₁ (log N)^(−c).

Logs are natural unless specified. We give no numerical
starting N. The stronger linear estimate uses a result with
ineffective constants.

Put M=∏_{p≤z}p and let w(n)=∏_{p≤z} p/(p−1) on integers
coprime to M and zero elsewhere. Set Λ(pʲ)=log p for
primes p and positive j, and Λ=0 otherwise. Use
[Tao and Teräväinen, Theorem 1.4](https://arxiv.org/pdf/2107.02158#page=4)
with k=d+1. Their cutoff is strict, so take z+1. For each
integer X in [N−1,2N−1] it lies between 2 and their
Q=exp((log X)^(1/10)) for large N. This gives

    ‖Λ−w‖_{U^k[X]} ≤ C_k ((log log X)^(−c)+(z+1)^(−c)).

For k=2 use [Theorem 1.3(ii)](https://arxiv.org/pdf/2107.02158#page=3)
with log X in place of log log X.

Here is the passage to phases. By
[Definition 1.1](https://arxiv.org/pdf/2107.02158#page=2)
the local norm to power 2^k averages products over cubes
a+Σ_{j∈S} h_j, one vertex for each subset S of {1,…,k},
all vertices in [1,X]. Conjugate the factors for odd |S|.
Multiplying by e(P) leaves each product unchanged. The
alternating sum of the phases vanishes by k differences.

Extend (Λ−w)e(P) by zero to the cyclic group of order
(2k+2)X. Every group cube inside [1,X] lifts uniquely
to an integer cube. Choose each step as the actual
difference from a to its neighbor. Then |h_j|<X and no
sum can land in another copy of the interval. Thus the
group norm, averaging over *all* group cubes with zeros
outside, is no larger than the local norm.

On a finite group the absolute mean of a function is at
most its normalized cube norm. At k=1 this is equality.
For the next order, average the preceding powers of the
norm of f(x) conjugate(f(x+h)) over h. Apply the previous
bound and convexity, since the mean over x,h of this
product is |mean f|². Thus the exponential sum through X
divided by X costs at most 2k+2 times the local norm.

Subtract the estimates through N−1 and Y, using the same
w. Divide the sum by N. The w mass of the entire block is
1+O(M/N) in these units by complete periods, with M≤z!
and z log z=o(log N). The Λ mass from powers of exponent
at least two is O(N^(−1/2) log² N) by counting bases and
exponents. Taking P=0 first shows that prime mass with
log weights tends to one with the claimed error. Replacing
log p by log N then costs O(1/log N) uniformly for every
prefix and phase, since the prime count is O(N/log N).
Removing primes from w costs O(z/log N), as w≤z by the
telescoping product over *all* integers 2,…,z. The two
remaining constant weights each have total mass one up
to the same errors. Normalizing gives the claims for D_d.

## How the observation budget enters

First take a cap m≥1, allowing ε to depend on N. Pad stops
with unused reports from the constant phase zero. At fixed
seed and fixed vector of m reports the settings are fixed.
For given n the joint density against seed law times volume
on the m circles is the product of the error densities at
the reported angles minus their ideal phases.

Smooth each uniform box by convolving with **two** uniform
boxes of half-width ηε for 0<η≤1. This changes one density
by at most η in L¹. A translation by u costs ≤|u|/ε,
and each extra box averages |u| to ηε/2. The path L¹ cost
in each group is at most mη by telescoping the product and
integrating all later reports first. This works even with
discontinuous choices based on earlier reports.

For the smoothed density let b_h be its Fourier coefficients.
We have bounds with an absolute constant C≥2

    Σ |b_h| ≤ A = C log(e/η)/ε,
    Σ |h b_h| ≤ B = C/(η ε²).

Here e inside the log is Euler's number. The zero coefficient
is one. The others have absolute value at most

    min(1,1/(ε|h|)) min(1,1/(ηε|h|))²

by integrating the three boxes. Split the sums at 1/ε and
1/(ηε) to obtain the bounds by harmonic and power sums.
The series represents the continuous smoothed density
everywhere, for instance by the averaging argument below.

Expand the product at this fixed seed and report vector.
Each term in n is a phase of degree at most d times a
constant. The sum of the absolute coefficients is at most
A^m for **every** path. Thus the smoothed density gap is
at most D_d A^m at every path. Integrate over a domain
of total measure one, restore the boxes and strip the
padding to get

    TV ≤ mη + D_d A^m.

Hence to have accuracy at least 1/2+δ for fixed δ>0 take
η=δ/m. This forces

    m log[(C/ε) log(e m/δ)] ≥ c log log log N − O_{d,δ}(1).

For linear phases the right side improves to c log log N
minus a constant. These are only necessary costs. For
expected budget K per group, truncate at m=1+⌈2K/δ⌉.
A decision changes with probability at most K/m≤δ/2 in
each group, so use δ/2 in the cap argument. In particular
fixed positive ε and bounded K force uniform convergence
of TV to zero. One may apply the argument to any event
of the entire stopped history, including the seed.

## How long can the camera wait?

At finite radius,

    νₙ = 2Rn−2R² + rₙ,
    rₙ = 2R³/(√(R²+n²)+n) ≤ R³/n.

The remainder decreases in n. Use the same expansion,
now with |t|≤T. The term at indices h₁,…,hₘ has a linear
phase times a unit factor with total variation along the
block at most

    2π R₀³ (T/N) Σ |h_j|.

Indeed add the successive changes of the residual phases,
using monotonicity for each of the chosen radii. Summation
by parts with the prefix bound D₁ costs at most D₁ times
one plus this variation. Summing gives

    TV ≤ mη + D₁ [A^m + 2π R₀³(T/N) m B A^(m−1)].

For fixed ε,m and a fixed advantage this forces T at least
a constant times N(log N)^c for large N. The same follows
for fixed K by truncation. Thus the prediction covers
every fixed multiple of N with room to spare.

## Other measurements with common bounds

For the qualitative convergence at fixed ε,K we can also
use products, weights and processing as in
[305](../305-movies/PLAN.md#the-class-of-measurements).
Use common finite bounds on the number of integrals per
report, the total variation of each complex weight, the
number of factors per product and any references. Permit
conjugation. Keep unrestricted positions and quadratic
times, and the finite-radius limits above with T≤C N.
Also allow fields of [307](../307-forcing/) with fixed
smooth launch profiles on a common bounded time interval.
Allow a fixed finite list of those profiles.

Use real outputs bounded by a common constant or continuous
unit arrows. Require a common modulus of continuity of
processing on closed input disks covering all allowed
integral values. For angular outputs this can be a pure
unit input itself with the direction rule of 305. Keep its
continuous extension of the smoothed density to the disk
by fading to zero linearly inside the unit circle. The
uniform errors on real channels are unwrapped. All choices
obey the measurability rules of 305 and may depend on N.

Take a fixed cap, then a fixed smoothing as above. Restrict
the reports to a common box containing their supports.
At fixed path the smoothed product density is a bounded,
uniformly equicontinuous family in a bounded number of
real and imaginary integral coordinates. Indeed the
smoothed density is uniformly continuous in its center.
Extend inputs by projection to their disks as in 305.
Approximate uniformly by polynomials with a common degree
and coefficient bound at each accuracy. On a fixed cube
rescaled to [0,1] in each coordinate, the Bernstein
polynomial averages grid values at independent binomial
proportions with the given means and variance at most
1/(4b) at degree b per coordinate. This proves uniform
approximation by the common modulus and the variance
bound. Expanding at fixed b gives the coefficient bound.

For 307 replace each field by the slow field plus two
traveling profiles, uniformly to O(1/N). Their Fourier
series in the fast angles have uniformly bounded absolute
sums by two integrations by parts. Thus they are bounded
mixtures of linear phases in n. In any fixed polynomial
of the integrals we now have products of boundedly many
phases integrated with uniformly bounded total variation.
Errors stay O(1/N) for each fixed approximation. Applying
the prefix estimate D₂ with summation by parts costs
O(D₂) since the finite-radius variations are bounded for
T≤C N. Integrating the path estimate over finite volume
and letting approximation, smoothing and truncation
errors vanish proves the extension. No unbounded gain,
sharp threshold before noise or increasingly narrow
direction test on faint signals is assumed.

## One time can encode an entire list

Fix a single radius for all lengths,

    R = 1 + Σ_{j≥1} 10^(−j!).

This number is transcendental. Its truncations have
denominator q=10^(j!) and error at most 2 q^(−j−1).
If a nonzero integer polynomial of degree D vanished at R,
then at all sufficiently late truncations its absolute
value would be at least q^(−D), since only finitely many
distinct truncations could be roots. The derivative bound
on [1,2] times the truncation error contradicts this.

On any list of L distinct positive counts the numbers
1 and all νₙ are independent over the rationals. Suppose
there is a nontrivial integer relation with coefficients
a₀ and aₙ. Form the product over all independent choices
σₙ=±1 of

    a₀ − 2X² Σ aₙ + 2X Σ σₙ aₙ √(X²+n²).

This is an integer polynomial in X. Before substituting
the radicals the product is invariant under each change
of sign, so each radical occurs to even powers. No factor
vanishes identically near positive infinity. Otherwise
expand √(X²+n²)=X(1+n²/X²)^(1/2) there. The coefficients
of X^(2−2j) for j=2,…,L+1 force

    Σ σₙ aₙ n^(2j) = 0.

After absorbing n⁴ into each unknown, the Vandermonde
determinant is nonzero since the squares are distinct.
This forces all aₙ=0 and then a₀=0. The product is
therefore nonzero as a polynomial. The proposed relation
would make R a root, a contradiction.

Consequently the vector (−tνₙ mod one) on this list is
uniformly distributed for integer t=0,1,2,… in the limit.
Every nonconstant integer harmonic averages to zero by
geometric summation. Continuous functions follow by
convolving on each circle with the trigonometric polynomial

    (1/b) |Σ_{j=0}^{b−1} e(jx)|².

It is nonnegative, has integral one and tends uniformly
to zero outside each neighborhood of zero by the same
geometric sum. These averages converge uniformly by
continuity. Boxes follow by bounding their indicators
above and below by continuous ramps of arbitrarily small
integral difference.

Give every count label P or C **in advance**. At x=0 aim
within strictly 1/8 turn of zero for P or half a turn for
C. Each list has a simultaneous hit, with limiting fraction
4^(−L) of integer times at fixed L. Read once and choose
the nearer target. Even an angular error of 1/16 turn
leaves room for calibration error.

This uses a prepared table of answers and a potentially
very long wait. Testing times in order until a hit requires
the labels first. The limiting fraction gives no bound for
the first hit. Different patterns need disjoint sets of
times, so covering all patterns on one list requires at
least 2^L different times. This is a worst-case observation.
For the specific prime labels on growing screened blocks
the preceding bound already rules out a wait O(N).

The radius here is a **single value**. Let n_max be the
largest count, with all n≥2, and keep the actual radius
in [1,2]. Sufficient absolute tolerances for a hit at t
are

    |δt| ≤ 1/(256 n_max),
    |δR| ≤ 1/[256 n_max (1+t)].

Indeed νₙ≤4n and, writing s=√(R²+n²),

    ∂νₙ/∂R = 2(s−R)²/s ≤ 4n.

Split the phase error into the time error at the actual
radius and t times the frequency change. The total is at
most 1/32 turn. Conversely for n=n_max≥4 we have νₙ≥n
and ∂νₙ/∂R≥n/4 on [1,2] by s−R≥n/2 and s≤2n.
For the *same* target to remain within 1/8 throughout a
connected interval of possible settings, its continuous
phase must stay in one lift of that arc. Thus the time
interval at fixed R has length at most 1/(4n), and the
radius interval at a fixed positive t at most 1/(nt).
These costs are for this code. We infer no computational
saving from counting only the final reading.

## Attempts to break these claims

Use standard Python in `retune.py` and an independent
`check.py`. No pilot or external data. Build ordinary
classroom population labels by crossing off multiples
and independently check by direct divisibility.
Keep exact integer or rational comparisons.

### Choose both settings to favor the given range

In `adaptive.csv` take N=64,128,256,512,1024,4096,8192.
Use the exact cutoff of 318, checking
2^(z²)≤N^10<2^((z+1)²). Use separately two menus with
q=2,…,31 and independent angular error at most 1/64,
uniform on that interval around the true angle.

* Linear reads n/q at t=0.
* Quadratic reads n²/q at x=0, t=1−1/q.

The reading reveals the corresponding residue exactly
since 1/32<1/31. The position within its noise arc is
independent of the count given that residue. Optimize
TV for one reading, two readings fixed together and two
readings with the second q chosen freely for each first
residue. Allow repetitions. Any extra within-arc random
choice can only average the available branch scores.

For populations of sizes P,C give each prime weight C
and each screened composite weight −P. Sum the positive
parts of the cell totals and divide by PC for TV. For
feedback sum over first residues the best second score
in each, with the original weights, then maximize over
the first setting. Independently minimize the overlap
by summing the lesser of the positive and absolute
negative masses in each cell. Resolve all ties with the
smallest q, lexicographically for pairs. Use 2 on empty
branches. Save N, cutoff, menu, both population sizes,
the optimal settings and exact TVs for each rule. Join
the second choices by | in first-residue order from zero.

Require feedback TV ≥ fixed pair TV ≥ single TV, and
linear ≥ quadratic in each comparison because a linear
residue determines its square. Require linear pair TV
one through N=512 since residues modulo 30 and 31
determine the count within a block shorter than 930.
Predict strict feedback improvement over fixed pairs at
N=8192 in both menus. Also predict a strict drop below
one even with feedback in both menus there. These guesses
probe the finite cost of feedback. A large TV on a finite
block is compatible with the limit.

### Try to encode every pattern with one tick

In `times.csv` use the single R above and lists 2,…,7
and 2,…,9. Scan all integer ticks 0≤t<2^17. Use the open
target arcs above. Reflection leaves them unchanged so
we can check positive tνₙ. Record the last count, the
pattern of P and C in increasing order, whether it is
the actual prime pattern, the first hit (blank if none)
and the total hits for each of the 64+256 patterns.

Bound R by its truncation through j=4 and that truncation
plus 10^(−24). At both endpoints bound s by integer square
roots in units of 10^(−24). Use monotonicity of νₙ in R
and the formula 2R(s−R) for outward rational bounds.
For t>0 certify floor(8tνₙ) modulo eight. Values 7,0 give
P and 3,4 give C. The other four miss. At zero use P.
For positive t exact eighths cannot occur by independence.

Independently take the truncation through j=5 with
allowance 10^(−120). Use dyadic square root bounds of
width at most 2^(−128), the expression 2R n²/(s+R) at
each endpoint and distances to integers and half-integers.
Require every single-count decision resolved and agreement
on all patterns. Leave affected results open if a needed
comparison straddles a boundary.

Require the all-P pattern first at zero. Predict all 64
short patterns hit, at least one long pattern misses,
at least one long pattern first hits after 2^14 and both
prime patterns hit. A missing hit here concerns the finite
window only. As controls the same prime targets are
impossible for a pure linear phase αn since twice the P
at 2 contradicts the C at 4, and for βn² since 3²+4²=5²
would require the center discrepancy 1/2 to be less than
3/8. Check both obstructions. They apply only to these
target arcs and phases.

Report each failed guess separately. The finite tests
check costs and the coding mechanism. The uniform limit
and the all-length construction stand or fall by the
arguments above.
