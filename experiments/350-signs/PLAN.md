# 350 · Can perfect brightness comparisons see primes?

[331](../331-waits/) needed a fixed amount of noise.
[348](../348-golden/) compares brightnesses so close that
even a tiny error can hide the distinction. Could a few exact
comparisons like those recognize primes?

We predict that **the best accuracy still tends to 50%**
on the two lists in 331. This time there is **no noise**.
Even equality can have its own answer. We restrict how many
comparisons we make, what they compare and how long we wait.
The proof below gives no rate or starting N.

## What comes back from the camera

Toss a fair coin. Draw n uniformly from the chosen list
in [N,2N), either the primes or the composites left after
crossing out multiples of every prime through
z=⌊√(10 log₂ N)⌋. Split at N+⌊jN/B⌋ for j=0,…,B with
B=⌊N^(1/4)⌋. Give away the block containing n.

Write e(u)=exp(2πiu). At any position y in laps, radius
R>0 and time |t|≤N^a for fixed a≥0, the ideal arrow is
e(θ) with

    θ = ny − 2tR(√(R²+n²)−R).

One comparison gives the sign (−, 0 or +) of a real
trigonometric polynomial in m such angles. Use frequencies
h∈ℤ^m with |h_i|≤D, that is, real linear combinations of
1, cos(2πh·θ), sin(2πh·θ). Coefficients are unrestricted.
This includes comparing two brightnesses such as
|1+e(θ₁)|² and |1+e(θ₂)|². We also allow polynomial angles
in n of any fixed bounded degree, with arbitrary coefficients.
They count toward the same m.

Fix m, D and a bound on the number of comparisons.
Allow new settings, coefficients and decisions at each node
of a decision tree. They may use N, the two entire lists,
the block, prior signs and a private seed independent of n.
Require measurable rules. No other measurement comes back.
In particular an exact angle at an irrational position at
launch would distinguish all counts if arbitrary decoding
of that angle were allowed. [345](../345-unitclock/) lets
a whole list enter the clock setting with unlimited waiting.

Fixing the block and seed leaves a bounded number of nodes
in the entire tree. Collect all their angles. Pad with zero
angles if necessary and write M for the resulting fixed
dimension. It suffices to bound the probability gap for
any event determined by the list of signs, uniformly on
each block. A bounded expected number of comparisons
under each population will then work too. Truncate after
L comparisons, paying at most the expectation divided by
L under each law, then let L grow after N.

## What can be learned from averages of arrows

Write the block as X<n≤X+H and put s=n−X, x=s/H.
Here X is comparable to N and H to N^(3/4). Use

    W_T(n) = ∏_{p prime, p≤T} [p/(p−1)] 1_{p does not divide n}.

For any polynomial P(s) of fixed bounded degree, the
conditional mean of e(P) in **either** population is

    E_{1≤s≤H} W_z(X+s) e(P(s)) + o(1).                       (1)

The error is uniform in all coefficients and blocks.
Also both block probabilities are (H/N)(1+o(1)).
These are [the block estimates in 331](../331-waits/PLAN.md#return-to-reports)
including removal of prime powers, log weights and the
primes among the survivors. Take the constant phase first
to normalize inside a block. The prime input there is
[Matomäki, Shao, Tao and Teräväinen, Theorem 1.1(ii) and (1.1)](https://arxiv.org/pdf/2204.03754#page=3),
with θ=5/8 and interval margin 1/16. The filtered circle
and exponential have fixed complexity for each degree.

### When a mean stays large

Suppose the absolute weighted mean in (1) stays above a
fixed δ>0 along a sequence. For P(s)=Σ α_j s^j of degree
at most d≥1, we claim there are integers q≥1 and b_j with

    q≤C,       H^j |α_j−b_j/q| ≤ C    for j=1,…,d,           (2)

with C independent of the sequence index. The constant
term can do anything.

First replace W_z by W_T for a sufficiently large **fixed**
T. In the [cube argument of 331](../331-waits/PLAN.md#which-terms-survive-the-subtraction)
take k=d+1, lower cutoff T and upper cutoff z inclusive.
The local cube average of W_z−W_T of order k is a product
average over the 2^k vertices, conjugating alternating
vertices. Replacing the interval average by the modular
one costs o(1) directly. The joint period divides z!,
the product is bounded by z^(2^k), and the boundary boxes
of side the period cost O_k(z!/H) in relative volume,
as in 331. Thus even their weighted cost tends to zero.
For primes through T the common multiplier in (4) of 331
is bounded since each factor is 1+O_k(p⁻³). At each
prime above T the sum of absolute contributions of the
nonempty choices there is O_k(p⁻³). At least one such
choice must occur. Dropping the other cover requirements
bounds the absolute average by

    O_k( ∏_{p>T}(1+C_k/p³) − 1 ) + o(1).

This becomes arbitrarily small. The 2^k-th root times
2k+2 bounds the error against e(P) by [327](../327-retune/PLAN.md#a-bound-for-all-polynomial-phases-at-once).
Use T large enough for error below δ/2. The fixed periodic
W_T has a finite Fourier expansion. One unweighted mean,
with a rational linear twist of bounded denominator added
to P, must therefore stay bounded below in magnitude by
a positive constant. The twist may vary within a finite
menu. We can absorb it into (2) at the end.

For clarity we prove (2) for the unweighted mean. Induct
on the degree bound. At degree one the geometric sum gives
distance O(1/H) of the slope to an integer. For d≥2 square
the magnitude of the sum and group pairs by their difference.
Since the diagonal contributes H and each inner sum is
bounded by H, a positive fraction of 1≤u<H satisfy

    |Σ_{s=1}^{H−u} e(P(s+u)−P(s))| ≫ H.

These intervals have length comparable to H. Apply the
induction hypothesis to the coefficient d u α_d of
s^(d−1). Clear all possible bounded denominators with
one factorial Q. Writing ‖ ‖ for distance to an integer,
the good u satisfy

    ‖u β‖ ≤ η = C' H^(1−d),      β=Q d α_d.

Two good u have bounded positive gap v. Then
γ=‖vβ‖≤2η. Some residue class modulo v contains ≫H
good u. In this class the sequence uβ modulo one is a
progression with step ±γ. Unwrap it over the whole
class. It travels O(Hη)=O(1), hence comes within η
of only O(1) integers. If γ>0 the good count is
O(1+η/γ), forcing γ=O(H^(−d)). The same conclusion
holds for γ=0. This gives (2) for the leading term.

Split into progressions modulo its bounded denominator.
One sum still has magnitude ≫H. The rational leading
phase is constant there, and the exponential of the
residual leading term has bounded variation since the
error is O(H^(−d)). Summation by parts gives a prefix
of magnitude ≫H for the lower terms alone. Indeed the
largest prefix sum times one plus the variation bounds
the weighted sum. This prefix has length ≫H. Apply
induction in the progression index i starting at one.
In s=b+qi both b and q are bounded, so substituting
i=(s−b)/q preserves the bounds after enlarging the
common denominator by a bounded factor. This proves (2).

## Separate the angles that can stay close

Suppose uniform convergence of the sign event probabilities
to one another fails. Choose a sequence of offending blocks
and tests with a gap bounded away from zero. By [331](../331-waits/PLAN.md#make-the-frequency-polynomial-within-each-block)
the vector Θ of exact unwrapped angles has a polynomial
approximation P(s) of bounded degree with

    sup_{0≤s≤H} |Θ(s)−P(s)| = o(1)

even for real s and all radii. The Taylor bound there is
uniform. Crucially **we never replace an angle inside a
sign test by this approximation**.

For each integer row h consider the least positive integer
C making (2) true for h·P, ignoring the constant term.
Pass to a diagonal subsequence so each such cost stays
bounded or tends to infinity. This is possible by taking
successive subsequences for countably many rows. Call the
rows of bounded cost L. Adding rational approximations
with a common denominator shows that L is a subgroup of
ℤ^M. If a nonzero integer multiple of h belongs to L,
divide the approximation by that integer to see that h
also belongs to L.

Consequently L has a basis extendible to an integer basis
of ℤ^M. Indeed divide any nonzero row in L by the gcd of
its entries. Integer column operations of determinant ±1
from the Euclidean algorithm take it to the first unit
row. Subtract multiples of that row and repeat on the
remaining coordinates, which retain the divisibility
property. Use the resulting basis in original coordinates
as rows of a fixed matrix U with integer inverse, putting
the r basis rows of L first. Changing coordinates to UΘ
leaves bounded frequencies in the tests since U is fixed
on this subsequence.

For those first r rows take a common **fixed** denominator
q in (2), using a factorial if needed. Take q=1 if r=0.
Fix X modulo q by passing to another subsequence. On each
residue class of s modulo q the rational polynomials
A(s)/q have fixed values modulo one within each block.
Subtract them from the first r **exact** angles and add
back their values modulo one on that class. Reduce the
constant terms of the polynomial remainders by integers.
With s=Hx the resulting real functions a_i(x) on [0,1]
have three properties.

* They agree in turns modulo one with the exact first
  coordinates on the class.
* They are bounded uniformly by (2) and the Taylor bound.
* Each is a polynomial plus a linear combination of a
  bounded number of square roots of positive quadratics
  in x. Degrees are bounded. Individual coefficients
  may be arbitrarily large.

Call these the slow angles. Write w for the remaining
M−r angles of UΘ modulo one.

### The other angles fill their circles

For both populations each allowed residue (X+s coprime
to q) has limiting conditional block probability 1/φ(q),
where φ(q) counts coprime residues. No other residue
occurs eventually. On any allowed class, under either
law,

    (x,w)  →  uniform length on [0,1] × uniform measure
              on the (M−r)-dimensional torus

in distribution, with independent coordinates. To see
the claim about x and the residue alone, test e(λx)
for real fixed λ. Expand the residue indicator in finitely
many characters to apply (1). Under W_z the joint period
of the weight and indicator divides q z! = N^o(1).
The mean over a period follows by the Chinese remainder
theorem and normalization at each prime. Averaging
e(λx) over successive periods gives its integral times
the period mean, since e(λx) changes by o(1) over a
period and the incomplete period has negligible mass.

Now include any fixed nonzero integer frequency in w.
For this continuous exponential the Taylor error is
o(1). The corresponding row of the original angles is
outside L by the choice of basis. A nonvanishing mean
along a subsequence after restricting to the residue
would give, by (1), a large polynomial mean after a
linear twist j s/q + λs/H. By (2) this row belongs to
L, since subtracting the twist preserves bounded cost
and outside L the cost diverges on every subsequence.
This contradiction shows that all these means vanish.
The tests e(λx+h·w) span a dense algebra of continuous
functions by Stone–Weierstrass. Allowing real λ also
distinguishes the two endpoints in x.

## Keep a tiny brightness difference honest

A weak limit alone can lose signs when the whole
population approaches a tie. On one residue, rewrite
each comparison as

    Σ_j c_j(x) b_j(w)

in a fixed real trigonometric basis on the remaining
circles. Use 1 and a sine and cosine for one of each
pair of opposite nonzero frequencies. Each c_j is a
bounded-degree trigonometric polynomial in the slow
angles a_i. Its size can be arbitrarily small or large.

### A bound on the number of zeroes

Any real linear combination of these coefficients is
identically zero or has a bounded number of distinct
zeroes in [0,1]. The bound may depend on the subsequence
through U and the slow angle bounds. It is independent
of the index and the real multipliers.

To prove this choose a fixed positive integer J so
|πa_i/J|<π/4 throughout. Put z_i=tan(πa_i/J). Then

    e(a_i) = [(1+i z_i)/(1−i z_i)]^J,
    z_i' = (π/J) a_i' (1+z_i²).

Clear the positive denominators from the trigonometric
expressions. We need a zero bound for a polynomial of
bounded degree in x, the square roots and the z_i, on
their real analytic branches. Differentiation uses
only these variables and divisors from square roots,
which are positive. All functions are analytic on an
open interval containing [0,1].

Without tangent variables let f be such a polynomial
in x and the radicals. Form the monic polynomial in T
given by multiplying T−f over all sign choices of the
radicals. The coefficients are polynomials in x of
bounded degree by symmetry. Strip all factors T common
to the polynomial, leaving a nonzero constant coefficient
as a polynomial in x. If f is not identically zero the
remaining equation still holds at T=f by continuity
from its nonzero set. Every zero of f therefore lies
among the roots of that constant coefficient. This
works even if several radicals are identical.

Induct on the number of tangent variables, and within
that on degree in the last one z. Write F as a polynomial
in z, dropping coefficients identically zero on the
earlier branches. The zero polynomial is allowed as a
separate case. Degree zero reduces to the outer induction.
For positive degree, let b be the leading coefficient.
Form the derivative along the branches by the displayed
rule and clear the positive radical denominators with D₀.
Polynomial division in z, multiplying by b before each
cancellation to avoid division by functions, gives

    D₀ b^k F' = Q F + S,       degree_z S < degree_z F.

All new degrees are bounded in terms of the old bounds,
since each differentiation and division uses only a
bounded number of polynomial operations. The outer
induction bounds the zeroes of b. On each intervening
interval multiply F by a positive integrating factor
with logarithmic derivative −Q/(D₀ b^k). The derivative
of that product vanishes precisely at zeroes of S.
If S is identically zero, the product is constant there
and a zero forces F identically zero by analyticity.
Otherwise Rolle's theorem bounds the number of zeroes
on the interval by one plus the number for S, bounded
by the inner induction. Count cut points separately.
This proves the claimed dichotomy.

### Freeze only the direction of the coefficients

Fix 0<η<1. For each comparison cut [0,1] at the
isolated zeroes of c_i and of c_i−u c_j for a finite
symmetric grid u from −1 to 1 containing both endpoints
and zero, with mesh at most η. Ignore identities. The
number of pieces is bounded for each fixed η. On each
open piece either the coefficient vector is zero
throughout, or some index attains the largest absolute
coefficient throughout with a fixed nonzero sign.
In the latter case divide by that absolute value.
Every normalized entry stays in a grid cell or equals
a grid value.

Round each vector to a fixed grid vector there, keeping
the largest entry ±1. If the basis size is b, the
sign, including an equality answer, can differ only
where the resulting trigonometric polynomial G(w)
satisfies |G(w)|≤bη. Keep identically zero comparisons
exactly zero. Take the common refinement for all tests.

Every nonzero polynomial in this basis has a zero set
of uniform measure zero. In one circle clear negative
powers to get an ordinary polynomial in e(w). In
higher dimensions use the same argument in the last
coordinate except where all its coefficients vanish,
a null set by induction and Fubini. With no circles
there is just a nonzero constant. Uniformly over
vectors of maximum absolute entry one, the measure
of |G|≤bη tends to zero with η. Otherwise take a
convergent subsequence of vectors as η tends to zero.
The polynomials converge uniformly to a nonzero one
and the exceptional sets lie in arbitrarily small
sublevels of that limit, a contradiction.

For fixed η pass to a further subsequence on which
all finitely many cut locations converge, the number
of pieces is fixed and the rounded vectors and sign
decision table on each piece are fixed. The product
limit above applies on these moving intervals too.
Strips of arbitrarily small width around limiting
endpoints have arbitrarily small limiting mass,
including when a piece collapses. The rounded decisions
have only null boundaries away from these endpoints.
Hence the two laws agree up to o(1) on them.

The closed exceptional sublevels on each limiting
interval cost at most its **length times** the uniform
sublevel bound per comparison in the limit superior.
The lengths sum to one. Thus the growing number of cuts
as η decreases brings no extra factor. The same argument
applies on every allowed residue. Taking η sufficiently
small contradicts the original fixed gap. This proves
the conditional claim. Averaging over the seed and the
asymptotically equal block weights proves the accuracy
limit, since guessing already gives 50%.

## A finite challenge before scoring

Use standard Python, integers and fractions. No pilots
or input tables. Test N=2^10, 2^13, 2^16 and 2^19 as
in [334](../334-rate/). Let p be the first prime above z.
Write v(u)=√(u²+1)−u=1/(√(u²+1)+u).

Launch at 1/p. Compare that arrow A with an arrow B'
half a cycle later at radius one and at a position a
little farther around the circle. For each calibration
c=N,N+1/2,…,2N use

    A = e(n/p),       B' = e(n/p + h),
    position = 1/p + v(c)/c,       h = n v(c)/c − v(n).

Read sign(Re B'−Re A). This is also the sign of
|1+B'|²−|1+A|². Every real-part difference is smaller
than 2π/N in magnitude, since |h|<1/N. Rounding them
all to zero would throw away the measurement.

The function v(u)/u strictly decreases for u>0. Thus
h has the sign of n−c and **equality occurs at n=c**.
Here 1/N<1/(2p), so a nonzero h never crosses a maximum
or minimum of cosine from a nonzero residue of n mod p.
At n≠c the sign of the comparison is

* negative at residue zero,
* sign(c−n) for residues 1 through (p−1)/2,
* sign(n−c) for the other residues.

Test five observations. For each, use the best assignment
of observed outcomes to the two labels. Compare an observer
using one setting for the whole range without the block
with one who sees the block and may tune separately in
each. Tuning is allowed to see both lists, including the
ones on which it is scored. This measures a best possible
score in a menu, with no claim about training or prediction
on unseen lists.

1. No reading.
2. Direct equality Re A=1.
3. The half-cycle comparison at the original position
   1/p, so h=−v(n).
4. The best comparison using only noninteger half steps
   c, giving two possible signs.
5. The best comparison with the entire menu, including
   the third answer at a tie.

Let P and C be the full list sizes. For a cell with
u primes and v composites, the contribution to accuracy
is max(u C,v P)/(2PC). Sum over all cells, including
the block if seen. Save [gates.csv](gates.csv) with
N, z, p, the number of observed groups (1 or B), P,
C and the five accuracies as exact fractions. Save
[blocks.csv](blocks.csv) with N, zero-based block index,
the two local totals and the five integer numerators
for that block over the same denominator 2PC. Save no
individual labels or winning calibrations.

The driver crosses out multiples and sweeps c upward
through the observations. The checker uses separate
classroom divisibility tests and cumulative signed
weights over the half circles. For each sign it can
count the excess prime mass directly. It also checks
the phase ordering by integer square-root bounds at
the adjacent half steps around every eligible n, and
the tie by substitution. Monotonicity covers all
farther settings. Check all fields and row counts.

Require at each N, with and without the block, that
each reading can match or beat no reading and that
the binary menu can match or beat the original position
(c=2N−1/2 gives h<0 for all n). The full menu must match or
beat the binary menu. Its advantage over that menu
is at most the number of observed groups divided by
2 min(P,C). Indeed moving an integer c to the adjacent
higher half step changes the outcome for at most one
eligible count in the group. At 2N move down instead.
Without the block, direct equality must give exactly
one half plus half the fraction of composites on
residue zero.

For **each** of the four ranges predict that learning
the block and retuning strictly improves on the global
full menu. At each of the two larger ranges predict
that direct equality beats even the full menu, both
with and without block information. A tie defeats a
strict prediction. Preserve misses and treat results
affected by disagreements as unresolved. These tests
probe nearly identical arrows and literal ties.
The limit for all settings rests on the proof above.
