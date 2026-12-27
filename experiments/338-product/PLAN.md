# 338 · Can one comparison tell whether ab=c?

Give us three unit waves A,B,C making unknown positive
integer numbers of steady turns a,b,c. Each starts at
an arbitrary phase. Compare two operations.

* Play the three movies of [305](../305-movies/) separately.
  Combine their arrows in the detector, even across places
  and times. Predict **no** fixed rule with uniformly bounded
  expected readings and fixed independent measurement noise
  can guarantee 51% accuracy on every triple.
* Multiply arrows point by point **before** playing the
  quadratic movie. Predict one fixed comparison with ideal
  score one for ab=c and zero otherwise, on the same
  unbounded set. With just one noisy direction in a
  specified channel predict exact optimal confidence
  1/(1+2ε) for uniform error up to ε turn.

With a known finite range we will try to defeat the
first prediction by preparing a camera from a table of
answers. To challenge the second, restrict the clock to
equally spaced marks or change the propagation law.
In particular we predict a sharp radius threshold and
a gain from **one common frequency adjustment**.

[58](../58-multiplication/) distinguishes composition,
pointwise multiplication and a sum fed to a nonlinear
equation. Composing z↦zᵃ with z↦zᵇ already gives ab
turns. We do not feed the output of one function into
the argument of the other. We seek a yes or no reading.
We assume ideal preparations and coherent fields. This
is a comparison of mathematical observation models.

## Why separate movies lose

Write e(y)=exp(2πiy) and measure position x in laps.
After a fixed starting phase the movie for count n gives

    e(nx−t νₙ),    νₙ=n²   or   νₙ=2R(√(R²+n²)−R).

Allow both laws and still pictures. Use exactly the
[observations of 305](../305-movies/PLAN.md#the-class-of-measurements)
on these three inputs. Each reading can integrate products
of any arrows, conjugates and references against finite
complex measures. Use finitely many such integrals with
continuous processing on their closed product of disks
to obtain a real reading. Also allow a direction for
a unit arrow. Each final report has fresh independent
uniform error of fixed positive half-width, wrapped
for angles where the half-width is below 1/2. The seed,
settings and earlier reports follow the measurability
and independence conditions there. No exact intermediate
report, growing range or input-dependent setup is given.
Feedback, gains, radii, waiting and stopping are free.

It suffices to use starting phases zero. Draw a,b
independently and uniformly in 1,…,H. Compare c=ab with
c=ab+j! for positive integer j. **First** let H grow for
fixed j, **then** let j grow. We claim that in this order
the upper limit of the gap in probabilities of a yes
tends to zero for each fixed program of bounded expected
cost. The two tests would need a gap of at least 0.02
if the program had the claimed guarantee. This rules
out any fixed advantage over one half.

### Which phases survive?

Consider a single exponential with phase

    u a + v b + w c + U a² + V b² + W c².

If all coefficients are rational, the two tests agree
pointwise for large enough j since their denominators
divide j!. Otherwise, after substituting c=ab+d, an
irrational nonconstant coefficient remains for every
integer d. Indeed W multiplies a²b² and w+2dW multiplies
ab. The other four coefficients keep distinct monomials.

The average of this exponential then tends to zero as
H grows. Here is a proof for any polynomial phase in
two variables with an irrational nonconstant coefficient.
Pass to residue classes modulo a common denominator of
the rational terms. These terms now contribute just
a constant modulo one. A term of highest irrational
degree still has an irrational coefficient at that
degree after substitution. At degree one use geometric
summation along a coordinate with irrational coefficient.
For degree k>1 choose a coordinate appearing in one such
top monomial. Replace the sum by the average of J shifts
along that coordinate, costing O(J/H) for fixed modulus.
By Cauchy–Schwarz the limiting upper bound for the squared
magnitude is 1/J. Each cross term averages to zero by
induction since the difference along any nonzero integer
shift has degree k−1 with an irrational coefficient
there. Only that monomial contributes to its specified
top difference monomial. Let J grow.

The same iterated limit for the gap holds for any finite
complex measure of these exponentials by bounded convergence,
first at each j then over j. Products and conjugates just
add and negate phases. For finite radii replace νₙ by
2Rn−2R². The error is at most R³/n by [305](../305-movies/).
All three counts go to infinity in probability at fixed j.
For each fixed time and radius the mean arrow error goes
to zero. Domination by two permits the same conclusion
inside any one of the fixed integrals. Products of finitely
many arrows work by the same argument.

### What about decisions made on the fly?

Cap the number of reports at K, padding early stops
with dummy reports. This costs at most the uniform
expected cost divided by K in each probability. Smooth
each noise box to a bounded continuous density with
compact support, periodic on the circle for angles,
with L¹ error at most η. Integrate later readings first
in a telescoping sum. The cost per test is at most Kη.
Let B bound all these densities.

Fix the seed and a vector of K reports. The likelihood
is now a continuous function of finitely many integrals
at these fixed settings, bounded by B^K. For wrapped
angles use the periodic density on the circle. One can
extend it to the disk by multiplying its value in the
radial direction by the radius and setting zero at zero.
Use real report coordinates throughout, restricting
angles to [0,1) with a fixed indicator at this history.
On the product of closed disks approximate uniformly
by real polynomials in the real and imaginary parts,
as in [305](../305-movies/PLAN.md#why-random-choices-and-adaptive-settings-still-fit).
For instance project a surrounding box to the disks
and use Bernstein polynomials there. Expanding these
polynomials gives precisely the finite products handled
above. Thus the likelihood gap averaged over inputs
has the required iterated limit, path by path. For
fixed j each likelihood average also has a limit by
uniform approximation.

To integrate, first restrict the reports to a finite
box losing arbitrarily little probability uniformly in
the inputs. Indeed each answer before noise is bounded
over all triples at fixed history. Its supremum in
absolute value is measurable by countability. Bound
the first report outside a small set of seeds, allowing
for noise support. At step i the chosen prefix box
times seed law has finite measure, and prefix density
is at most B^(i−1). Again an arbitrarily small tail
can be discarded by taking a large enough next cutoff.
Induct finitely. On the box, bounded convergence in
the same order applies even after multiplication by
the measurable decision. This proves the claim by
making all three losses arbitrarily small.

## Combine before playing the movie

Prepare **two** new waves at launch

    U = AB,     V = A conjugate(B).

At each position these products add and subtract
directions. The turn counts are a+b and a−b. Allow
zero and negative modes with the same even rate law.
Play both movies. For 0≤s≤1 compare

    P(s) = U(0,s/4) conjugate(V(0,s/4)),
    Q(s) = C(−s)    from a backward scan of the still wave.

Up to a constant phase, P is e(−αs) where

    α = (ν_{a+b}−ν_{a−b})/4 = ab     in the quadratic movie.

Q is e(−cs) up to its own constant phase. With a
common correction κ, put Pₖ(s)=P(s)e(−κs). Take

    X = |∫₀¹ Pₖ(s) conjugate(Q(s)) ds|
      = |sin(πx)/(πx)|,    x=α+κ−c,     X=1 at x=0.

Set κ=0 for the quadratic movie. The rate difference
is an integer. A whole number of nonzero turns cancels,
so this single real reading gives the promised scores
even with unknown starting directions. An additive error
strictly below 1/2 in X is safe at the midpoint threshold.
As in [297](../297-square/) one implementation uses four
integrated brightnesses I(q)=∫|Pₖ+qQ|². The complex
overlap is

    [I(1)−I(−1)+i(I(i)−I(−i))]/4.

If each brightness error is at most η, the length
changes by at most η/√2. Thus one comparison can
require four channels or four repeatable passes.
It uses the full continuous scan and two propagators
on the chosen rotating branch of [27](../27-revivals/).
Preparation of that branch is assumed. In particular
we allow the corresponding initial velocity. The
finite-radius model takes πR² original time units for
this quarter cycle. Pointwise multiplications, a
steady scan and phase stability are extra resources.
At a,b≤M, c≤M², the new launch waves can turn 2M
times and the scanned wave M² times. Give the ideal
quadratic relative arrow a common scan error of ρ
in s. Its phase changes by at most (M²−1)|ρ| turns.
No fixed nonzero timing tolerance is promised over
unbounded counts.

## One noisy direction

In the quadratic movie retain the initial relative arrow
as a reference. Choose just one setting s in [0,1]
before seeing any report. Read the direction of

    P(s) conjugate(Q(s)) conjugate(P(0)) Q(0) = e(ds),
    d=c−ab,

with independent uniform angular error in [−ε,ε],
0<ε<1/2, on this final product. This presumes exact
combination including the reference. With uniform s
the report for d≠0 is uniform on the circle. Say yes
only within ε of zero, and there with probability
1/(1+2ε). This gives the claimed accuracy on every
input. Alternatively, keeping every report within the
arc as a yes, repeat J times independently and require
all yes. A true match always passes and a false one
passes with probability (2ε)^J.

To prove optimality for the **single direction** allow
any random choice of s and decision. Let p be the
probability of yes on a match. Try positive differences
d=j! h, averaging h=1,…,H, then let H grow and then j.
Every d occurs already at a=b=1. For each fixed seed
with irrational s the ideal angles become uniform
in the limit over h. Indeed every nonconstant integer
harmonic vanishes by geometric summation, and continuous
functions follow by trigonometric polynomial approximation
as in [300](../300-aperture/). The probability of yes
as a function of ideal angle is continuous, even for
measurable decisions, since the noise box moves
continuously in L¹. The resulting uniform angular law
gives at least 2ε times the conditional probability of
yes on a match. For rational s the inner limit exists
by periodicity and eventually every d gives the match
law. Integrate by bounded convergence. Some false inputs
must have yes probability arbitrarily close to or above
2εp. Thus worst accuracy is at most min(p,1−2εp), giving
the stated optimum. A finite set of rational settings
can even have exact false matches for every setting
simultaneously, by taking a common denominator.

### What if we only have L clock marks?

For the quadratic scan take s=0,1/L,…,(L−1)/L.
Promise a,b≤M, c≤D=M² with M≥2. Every absolute
difference 1,…,D−1 is possible. Averaging the relative
arrow over these marks gives length one when L divides d
and zero otherwise. Thus D marks are necessary and
sufficient for the first perfect equally spaced scan.

For one random mark use ε=1/8. Test the simple rule
accepting every report within 1/8 of zero. For false
difference d the ideal angles visit r=L/gcd(L,d)
equally spaced values equally often. An ideal angle y
is accepted with probability max(1−4||y||,0), where
||y|| denotes distance to a whole turn. With
t=⌊r/4⌋ the average is

    F(r) = (1+2t)/r − 4t(t+1)/r².

Thus F is 1/4 for r divisible by four. Otherwise
it exceeds 1/4 by 1/r² for even r or 3/(4r²) for
odd r. Let S be the least power of two at least D.
We predict **2S** is the first L matching the continuous
false acceptance 1/4 in every case. Indeed for odd L
use d=1. If L<2S and its largest power-of-two divisor
is 2^k with k≥1, take d=2^(k−1)≤S/2<D. Then r is
even but indivisible by four. At 2S all d<D leave
r divisible by four. This claim concerns the specified
acceptance rule and uniform grid sampling.

## How much radius does the movie need?

Keep a,b≤M, c≤D=M² and the continuous comparison X.
For finite R set w_n=√(R²+n²). The product falls
behind by

    Δ(a,b)=ab−α=ab [1−2R/(w_{a+b}+w_{a−b})].

This is positive and strictly increasing in each
positive input. Indeed the denominator increases
because w′ is odd and strictly increasing. The least
lag l occurs at (1,1), the greatest lag G at (M,M).
On the diagonal write Δ(u,u)=d_u. The identity
νₙ+νₙ²/(4R²)=n² gives

    0<d_u<u²,      d_u=(u²−d_u)²/R².

At κ=0 predict a high-score threshold can work
exactly when G<1/2, or equivalently

    R>√2 (D−1/2).

More generally the corrected rate error is κ−Δ.
If |κ−Δ|<1/2 on all inputs then **X>2/π** accepts
exactly the matches by the [sine bound of 297](../297-square/PLAN.md#replacing-the-integral-by-equally-spaced-samples).
Indeed |sin(πx)/(πx)| decreases from one to zero
on [0,1] and beyond one is at most 1/π.

Conversely for strict separation by any high threshold,
at (1,1) we need κ−l<1/2, and at (M,M) we need
κ−G>−1/2. Otherwise compare the true score with c=2
or c=D−1 respectively. Moving the rate mismatch one
unit towards zero keeps the absolute numerator and
makes the absolute denominator smaller or equal.
A nonzero whole number of turns gives zero true score
and cannot win either. These comparisons also prove
the uncorrected criterion. Hence some common κ works
**if and only if G−l<1**. Use κ=(G+l)/2. The remaining
tolerance to either sign of frequency error is then
strictly below (1−G+l)/2 in magnitude, sufficient
at every input. The adjustment uses only the range
and the radius.

The gap G−l decreases strictly with R. Indeed
∂νₙ/∂R=2(w_n+R²/w_n−2R) increases with n>0.
At R=D−1, G=1 so the midpoint adjustment works.
At R=D−2 we have G>1+l. To verify it, subtract
R²(1+l) from (D−1−l)² and use l<1/R². The result is

    2D−3 − [R²+2(D−1)] l + l²
      > 2D−4 − 2(D−1)/(D−2)² > 0.

Thus **D−1 is the smallest working integer radius**
with the correction. At that radius the tolerance l/2
shrinks like 1/(2M⁴). At R=2D we have
G<1/4, so even κ=0 allows a fixed tolerance. These
limits concern this particular overlap and decision.

### Why propagate the difference too?

One might play just AB, A and B at time s/2, using
(ν_{a+b}−ν_a−ν_b)/2 to get the product. This also works
in the quadratic limit. But for finite R put
δ(n)=n²−νₙ. This alternative falls behind by

    Δ₀(a,b)=[δ(a+b)−δ(a)−δ(b)]/2 > Δ(a,b).

Indeed four times the difference is
δ(a+b)+δ(a−b)−2δ(a)−2δ(b), zero on the axes. Its
mixed derivative is strictly positive in the positive
quadrant since δ″(x)=2−2R³/(R²+x²)^(3/2) increases
in |x|. At a=b=M and R proportional to M², the ratio
of the two lags tends to 7/4 since δ(n)=νₙ²/(4R²)
and νₙ/n² tends to one at M and 2M. The alternative
also uses half a cycle instead of a quarter.

## A control supplied with the range

When M is given, even the separate still pictures can
work with weights prepared from the answers. Put
u=i/M, v=j/M, w=k/L on the full grid with indices
starting at zero. Take the length of the average of
A(u) B(v) C(w) times

    H(u,v,w)=Σ_{r,t=1}^M e(−ru−tv−rtw).

The first two averages select r=a,t=b. The third
returns one in magnitude if c−ab is divisible by L
and zero otherwise. Taking L=D gives the right answer
throughout the promised range at cost M⁴ grid points.
The mean squared magnitude of H is D by the same
orthogonality in u,v, giving average absolute weight
at most M by Cauchy–Schwarz. This implementation uses
D supplied product labels. At any fixed L it fails
on c=ab+L. A growing preparation is outside the
first impossibility claim.

## Tests before scoring

Use standard Python with integer and rational bounds
in `product.py` and independently in `check.py`. No
input files or numerical pilots. Check every field,
including all predicted failures of limited designs.
Keep disproved guesses separate. A straddled comparison
or disagreement leaves the affected result open.

### Radius and lag

Take M=2,3,4,5,7,8,16,31,32,64,127,128. Use the sorted
distinct radii

    D−2, D−1, D, F, F+1, 2D,    F=⌊√2 (D−1/2)⌋.

For each M,R in `lag.csv` save M,R,l,G,Δ₀(M,M),
the ratio Δ₀(M,M)/G, number of ordered true pairs
missed by the uncorrected X>2/π rule, and indicators
of perfect separation without and with the midpoint
correction. Round the four noninteger quantities down
in trillionths. Test every a,b from 1 to M for positive
lag, strict increase in each variable and the strict
improvement over Δ₀. Verify both separation indicators
by the endpoint criteria, uncorrected misses by counting
lags at least 1/2, and the radius thresholds above.
Check the diagonal relation and the quarter-cycle and
half-cycle factors against direct rate differences.

The driver uses the sum of the two square roots in
Δ and νₙ²/(4R²) for δ. The checker uses direct rate
differences. Bound square roots with scaled integer
roots with at least 96 bits after the binary point.
Treat perfect squares exactly. A possible half-turn
tie for Δ can also be decided by comparing
4Rab with (2ab−1)(w_{a+b}+w_{a−b}), squaring twice
with signs checked. In all other comparisons require
both endpoint bounds to settle every decision and
rounding or use exact arithmetic.

Predict that for M≥8 at every tested R the alternative
lag ratio exceeds 1.74 and stays below 1.75. Also
predict for these M at R=D−1 that D² l/2 lies between
0.50 and 0.55, and that at least one tenth of true
pairs fail without correction. These last two checks
test whether a small correction matters to many inputs.

### Finite clocks

For every M=2,…,32 test L=1,…,2S and d=1,…,D−1.
In `aliases.csv` save one row per M with M,D,S,
the first perfect equally spaced scan, the first L
with single-mark false acceptance at most 1/4 throughout,
the largest false acceptance at L=D and its least
positive attaining difference, and the largest false
acceptance at L=2D−1. Use exact fractions.

The driver uses F(r) above. The checker counts interval
lengths on each angular grid. For an angle j/r, multiply
its noisy arc and the decision arc by 8r to get integer
endpoints, intersecting also with adjacent translates.
Compute a table through the largest r once. Identify
which r occur for each L by grouping d with the same
gcd or by enumerating reduced fractions. Check the
two sharp first values, including all smaller L.
Require the direct arc averages and the formula to
agree at each r. At L=D predict the maximum is 1/2
for even M and at most 1/3 for odd M. At L=2D−1
predict strictly below 26% for each M≥8. The last
bet asks if one mark less can already be close.

### Separate cameras

Use M=2,…,8 and L=⌊D/2⌋, D−1,D,D+1. Take every triple
in the promised range. Save M,L, grid size, mean
squared weight, true hits and false hits in
`controls.csv`. Require all true hits, false hits
exactly at nonzero multiples of L and mean squared
weight D. In particular L=D−1 should give exactly
two false hits, at the two opposite endpoints.
At L=⌊D/2⌋ predict D false hits for even M and more
for odd M.

The driver uses orthogonality to sum over H's terms
and over pairs of terms for the mean square. The checker
uses direct counts of matching positions in each
congruence class, also testing c=ab+L outside the range
when applicable. For M=2,3 additionally construct the
full complex weights and integrate both the products
and squared lengths directly. Use exact polynomials
in the q-th root of unity with q=lcm(M,L). To check
a proposed value, subtract it and require zero remainder
on division by Φ_q. Compute these monic polynomials by
removing Φ_d for every proper divisor d from x^q−1,
starting with Φ₁=x−1. This works by grouping roots by
their exact order. Set starting phases zero for this
check. Arbitrary starts rotate all terms by one common
phase.

None of the finite tests proves a bound against all
adaptive rules. The two unbounded claims require the
arguments above.
