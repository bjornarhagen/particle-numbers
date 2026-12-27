# 342 · Can extra waves shorten the wait for a product?

The product check in [338](../338-product/) works
perfectly in a quadratic movie. With the actual rate
law on a ring of radius R, the faster waves fall behind.
For a,b≤M and c≤M² one comparison needs radius of
order M² and time of order M⁴ in the original units.

Try to get some of that time back by running more
movies at once. We will deliberately **subtract** some
of their turning rates. A small cancellation error in
a sum of large rates might make this more expensive.

## Predictions

Use the same unit waves A,B,C and high-score threshold
as in 338. Input counts are positive integers a,b,c.
A layer uses two propagated waves. For a positive
integer j use the j-th powers of AB and A conjugate(B)
at launch. The counts are j(a+b) and j(a−b). Keep
the assumed rotating branch of [27](../27-revivals/),
so a count n gives clockwise rate

    νₙ=2R(√(R²+n²)−R)       in turns per scaled cycle.

* With K layers chosen below, predict that the
  unadjusted radius threshold grows like a constant
  times M^(1+1/K) for fixed K.
* With K of order log M we predict radius of order
  **M log M** suffices. Even arbitrarily many layers
  of this design cannot beat its leading constant
  4/π with natural logs, in the sense made precise
  below. We predict a second threshold on the **number
  of layers** for a radius close to the best possible.
* More layers require finer timing. At a working
  radius of order M log M with a fixed clearance,
  predict the tolerance to independent fractional
  errors of the clocks has order 1/(M² log M) when
  K has order (log M)².

The optimality claims concern a specified cancellation
rule. An explicit attempt to beat it follows below.
We count ideal resources. Wave preparation, growth of
the spatial frequencies and phase stability all matter.
No pilot computations or input files.

## One common comparison

Choose K distinct positive integers j. Put

    w_j = ∏_{i≠j} i²/(i²−j²).

Multiply each pair of movie arrows at the origin,
conjugating the second as in 338. At scan coordinate
s in [0,1] read layer j at time |w_j|s/(4j²). Conjugate
the entire result for w_j<0. Multiply all these results
and compare with C(−s) using the same continuous scan
and optional rate shift κ as in 338. The product rate is

    α = Σ_j w_j (ν_{j(a+b)}−ν_{j(a−b)})/(4j²).

Unknown starting phases only rotate the full answer.
The absolute length of the comparison average is
|sin(πx)/(πx)| with x=α+κ−c and the value one at
zero. Accept above 2/π. As [proved in 338](../338-product/PLAN.md#how-much-radius-does-the-movie-need),
this accepts precisely |x|<1/2. With κ=0 we call
this the raw comparison. We assume exact integration.

These weights are the unique ones taking every
polynomial in j² of degree below K to its value at
zero. Indeed the product of (i²−v)/(i²−j²) over
i≠j takes value one at v=j² and zero at the other
nodes. Such polynomials give a basis by evaluation.
In particular the weights sum to one. Each layer in
the quadratic limit gives exactly ab before weighting.
At finite R expand ν_{jn}/j² as a power series in
j² near zero. We cancel its first K−1 corrections.
The series need not converge at the chosen nodes.

### An exact remainder of one sign

Write g(x)=2/(1+√(1+x)) for x≥0. Then

    ν_{jn}/j² = n² g(j² n²/R²),
    g(x) = ∫₀¹ 1/(1+xu) dμ(u),     dμ(u)=(2/π)√((1−u)/u) du.

Put u=sin²θ. The integral becomes (4/π) times
the integral of cos²θ/(1+x sin²θ) from 0 to π/2.
The integral of 1/(1+x sin²θ) there is π/(2√(1+x))
by substituting tan θ. Writing cos²θ=1−sin²θ gives
the formula. At zero μ has total mass one.

The interpolation error for each reciprocal is

    1−Σ_j w_j/(1+j²v) = ∏_j j²v/(1+j²v),    v≥0.

Multiply by the common denominator. The left numerator
vanishes through degree K−1 by the weight identities,
and the leading terms agree. Put

    E(x) = ∫ ∏_j j²xu/(1+j²xu) dμ(u),      H(y)=y² E(y²/R²).

The product lag is

    Δ(a,b) = ab−α = [H(a+b)−H(a−b)]/4.

H is even and strictly convex. For fixed u>0 and
y>0 the integrand f(y) including y² is positive.
Set s_j=R²/(R²+j²y²u) and S=Σ s_j. Differentiate
the logarithm to get

    yf′/f=2+2S,   y²f″/f=2+2S+4S²+4Σ s_j² > 0.

Each integrand extends evenly with zero slope at
zero. Thus Δ increases strictly in each positive
input, with least and greatest values

    l=E(4/R²),     G=M² E(4M²/R²).

By the endpoint argument of 338, raw separation
requires and suffices that G<1/2. Some common
correction works exactly when G−l<1. Use the
midpoint κ=(G+l)/2 then. Both G and G−l decrease
strictly as R increases. For the difference observe
that −R∂f/∂R=2f S strictly increases in y>0 since
each y² s_j does and the product multiplying y²
in f does. Integrate this comparison, valid for
every u>0. At R→0 the lags approach 1,M² and at
R→∞ both approach zero. Each threshold radius
therefore exists and is unique for M≥2. The strict
test works above the corresponding radius.

The best K integer nodes **for G** are 1,…,K.
Each factor in E increases with its index for xu>0.
This also minimizes G−l. Indeed when one index j
is replaced by a larger one h, the increase in the
integrand of H(y) includes, apart from unchanged
factors, the product

    y² (h²−j²)y²u/R² / [(1+h²y²u/R²)(1+j²y²u/R²)],

strictly increasing in y>0. Integrate at y=2M versus
y=2. From here on take the consecutive nodes.

For fixed K, E(x)∼(K!)² x^K ∫u^K dμ as x→0 by
bounded convergence. Substitution of sin²θ and
integration by parts give

    ∫u^K dμ = binom(2K,K)/[4^K(K+1)].

Indeed consecutive moments have ratio (K−1/2)/(K+1)
by integrating the derivative of u^(K−1/2)(1−u)^(3/2).
Thus a given limiting G=θ>0 uses

    R ∼ [(2K)!/((K+1)θ)]^(1/(2K)) M^(1+1/K).

Here and below use θ=1/2 for the raw threshold or
θ=1 for the corrected one. At growing radius l tends
to zero even for growing K, by keeping just the first
factor in E.

## The largest possible improvement

Put t=R/(2M), and write

    P_K(t)=∏_{j=1}^K 1/(1+t²/j²),
    G=M² ∫ P_K(t/√u) dμ(u).

The limit as K grows at fixed t gives a lower bound
on every finite design here. To evaluate it recall

    P_∞(t) = πt/sinh(πt).

Here is a derivation for t>0. For odd n=2m+1,

    sinh(nx)/(n sinh x) = ∏_{j=1}^m [1+sinh²x/sin²(πj/n)].

Expand the left side by the binomial formula on
cosh x ± sinh x. It is a polynomial of degree m
in sinh²x with constant one. Substitute x=iπj/n
to see m distinct roots. Now set x=πt/n. Each
factor tends to 1+t²/j² for fixed j. Their log
tails are uniformly summable since sin(πj/n)≥2j/n
and n sinh(πt/n) stays bounded. This proves the limit.

### How close to this lower bound can we get?

Let M grow and use natural logs. Consider the narrow
range

    πt=2 log M − (1/2) log log M + b,     b fixed.

Suppose K/t² tends to λ in [0,∞]. Our key prediction is

    G → 4 exp(1/λ−b)/√π,                                    (1)

with infinity for λ=0 and 1/λ=0 at λ=∞. This last
answer applies to P_∞ as well. In particular even
with arbitrarily many layers, at R=(4/π−η)M log M
for fixed 0<η<4/π, no raw or corrected comparison
of this design succeeds eventually. Indeed take b
a large negative constant in (1) for P_∞, use
monotonicity in R and l≤1. A constant larger than
4/π suffices with enough layers by the same reasoning.

To prove (1) first take 0<λ≤∞. For 1≤v≤2,

    log[P_K(tv)/P_∞(tv)] = Σ_{j>K} log(1+t²v²/j²)
                         = t²v²/K + O(t²/K²+t⁴/K³).

Use 0≤x−log(1+x)≤x²/2 and compare the sums with
integrals. Thus the ratio tends uniformly to exp(v²/λ).
Put v=1/√u in the average. Its density is

    (4/π) √(v²−1)/v³     for v≥1.

The contribution from v≥2 before multiplication by M²
is at most P_K(2t)=O(t exp(−2πt)) by monotonicity.
On the remaining interval put v=1+y/t. Substituting
the formula for P_∞ gives

    √t exp(πt) G/M² → 8 exp(1/λ) ∫₀^∞ √(2y) exp(−πy) dy
                      = (4√2/π) exp(1/λ).

Indeed the scaled density after the change of variable
including P_∞ is

    8 √(2y+y²/t) exp(−πy) / [v² (1−exp(−2πtv))].

For 0≤y≤t this is dominated by a constant times
√y exp(−πy), and the omitted ratio stays bounded.
The integral uses the Gaussian integral, obtained by
squaring and passing to polar coordinates, followed by
integration by parts. This proves (1) for λ>0.
For λ=0 compare with ⌈ηt²⌉ layers for any fixed η>0,
then let η decrease to zero.

For K=⌈(log₂ M)²⌉ the threshold prediction in terms
of b is therefore

    b → log(4/(θ√π)) + 4(log 2)²/π².                         (2)

Indeed K/t² has the same limit at every fixed b.
Take b on either side of the predicted value and
use strict monotonicity in R. Rounding the required
radius up to the first working integer costs at most
π/(2M) in b. Layers growing faster than (log M)²
remove the last constant in (2). Fewer than order
(log M)² cannot reach any fixed b along a subsequence
where K/(log M)² vanishes.

### Can a simpler design get the right order?

Let m=log₂ M. Suppose t/m→β>0 and K/m→γ>0, both
finite. The same product gives

    log G / m → 2 log 2 − I(γ,β),
    I(γ,β)=γ log(1+β²/γ²) + 2β arctan(γ/β).                 (3)

Indeed −log P_K(t)/m tends to ∫₀^γ log(1+β²/x²) dx.
Bound t/m by nearby constants and use left and right
integral bounds for a decreasing function, integrable
even at zero. Integration by parts gives I. To pass to
the average bound it above by P_K(t) and below by
P_K(t/√(1−η)) times the fixed μ mass of u≥1−η.
Let η decrease to zero. This argument also works for
K=o(m) with I=0, giving failure for every such β.

Take K=m at powers of two. With R=Mm we have
I(1,1/2)=log(5/4)+arctan 2<2 log 2. The comparison
eventually fails. With R=3Mm/2, I(1,3/4)>2 log 2,
so even the raw comparison works eventually.
The finite checks will certify these constant signs.
At K=m² either of these radii eventually works by (1).
The rate of convergence can depend heavily on the
chosen radius.

## What do the extra waves cost?

For consecutive nodes the product formula simplifies
by multiplying (i−j)(i+j). We get

    w_j = 2(−1)^(j+1) (K!)²/[(K−j)!(K+j)!].

Hence |w₁|=2K/(K+1) and the absolute weights decrease.
The largest time is K/[2(K+1)] scaled cycles. The sum
of the times, counting simultaneous members of each
pair once, is at most (1/2) Σ_{j≥1} 1/j² < 1 by an
integral bound. Parallel operation needs synchronized
signals or accurate storage and replay. Original times
multiply by 4πR². We prepare 2K rotating waves with
up to 2KM turns, scan up to M² turns and assume ideal
products even when many contributions cancel.

### Timing tolerance

Allow a fixed fractional error of either sign up to
ρ<1 in each layer's clock rate. Use one clock for
the two waves in each layer and keep the scan and κ
exact. The errors can be different in every layer.
Their combined effect on α is at most ρ times

    A = Σ |w_j| ν_{2Mj}/(4j²).

Indeed each individual rate difference increases in
both inputs by strict convexity of ν. The bound can
be attained with either sign at M,M by the choice of
clock errors. Thus for a working design the necessary
and sufficient guarantees under this error model are

    ρ < (1/2−G)/A        for raw,
    ρ < (1−G+l)/(2A)     for the midpoint.

In both cases the true product at M,M already has
the worst absolute mismatch. At equality an allowed
error can bring that match exactly to the rejected
half turn.

If t has order log M and K grows with M while
K=O((log M)²), then A has order M²√K.
Indeed |w_j|/2 is the product for i=0,…,j−1 of

    (K−i)/(K+i+1) = 1−(2i+1)/(K+i+1).

It is at most exp(−j²/(2K)) and bounded below by
a positive constant for j≤√K, using log(1−x)≥−2x
for 0≤x≤1/2 and large K. Also ν_{2Mj}/(4j²)
is M² g(j²/t²), bounded below by a positive multiple
of M² up to √K. Summing gives the assertion by the
Gaussian integral bound. The timing prediction follows
when the ideal mismatch stays a fixed distance below
half a turn.

### Can we break the optimum by changing gain?

Only the specified moments force these weights.
At M=2,R=1,K=1 try multiplying the layer time by
23/10, leaving the scan unchanged. This deliberately
fails the condition that the weights sum to one.
At (1,1), (1,2), (2,2) the unscaled rates are

    (√5−1)/2,    (√10−√2)/2,    (√17−1)/2.

Check that with this extra gain **all three** rates
are within half a turn of the desired product, while
with the specified weight even the common correction
fails. Symmetry covers (2,1). This tests a stronger
claim than the one proved. We have no general optimum
for freely chosen weights, times or mode preparation.

## Tests before scoring

Use standard Python with integer and rational bounds
in `layers.py` and independently in `check.py`. Test
the signed rate sum directly in both. The driver
uses rationalized rates and the recurrence for |w_j|.
The checker uses the original square root minus the
carrier, and weights from binomial coefficients

    |w_j|=2 binom(2K,K−j)/binom(2K,K).

These integers may be generated by exact adjacent
ratios. Allow outward rounding to a binary grid of at
least 200+6⌈log₂ M⌉ fractional bits, integer square
roots with exact checks of perfect squares, and exact
rational arithmetic. Require interval agreement to
within 10⁻³⁰ for lags in the sense that both enclosures
have width below this tolerance and certify all saved
fields. A straddled decision or rounding in either
implementation or any disagreement leaves the affected
test open. Keep all misses separate.

### Small ranges and the competing layers

At M=2,3,5,8,16,32,64 use R=2M and
K=1,2,3,4,8,16. In `lag.csv` save M,R,K, then l,G
and G for the alternative nodes 2,…,K+1 rounded down
in trillionths. Save the number of ordered true pairs
missed at κ=0 and two flags for perfect separation at
κ=0 and κ=(G+l)/2, using consecutive nodes 1,…,K.

Check every a,b=1,…,M for each design for positive
lag and strict increase in both inputs. Require reduction
of G and G−l using 1,…,K at each K, and strict decrease
of G for consecutive nodes as K increases in the table.
Check the two flags using extreme lags and directly
compare each true product with the half-turn test for
both choices of κ. Also check the gain control at M=2,
R=1 above, and verify all K moment identities exactly
for these two node sets at each tested K. For shifted
nodes the checker may use the weights of 1,…,K+1
at j≥2 times 1−j² by removing the first node.

At K=16 predict raw success throughout M=2,3 and
failure at M≥5, and failure even with correction for
M≥8. This tests the limit when the radius grows
only linearly with the largest count.

### Find both threshold radii

Take m=4,8,16,32,64 and M=2^m. Use K=m². For each
m and for raw then midpoint, in `transition.csv` save
m, K, design name, least working integer R and

    b=πR/(2M)−2m log 2 + (1/2) log(m log 2),

then the limit from (2) and b minus that limit.
Round the last three down in millionths, also for
negative numbers. Bisect in the driver. Independently
compare both R and R−1 to the required lag thresholds.
Require the corrected radius to be smaller in every
case. Predict that both b values at m=64 are within
0.05 of the limits. Test the stronger guess that the
two errors in absolute value each strictly decrease
at every step through this grid, and that the gap
between raw and midpoint b is always below log 2.

For π use alternating arctangent sums at 1/2 and
1/3, adding to π/4 by the tangent addition law.
Take at least 64 terms and the next term for a bound.
For log 2, log π and log(log 2), the driver can sum
twice the odd-power series for the inverse hyperbolic
tangent at (x−1)/(x+1) and the checker the series
Σ v^j/j with v=(x−1)/x for log x. Both follow by
integrating geometric sums. Use rational intervals
with absolute tails bounded by the corresponding
geometric tail to below 10⁻²⁰. For the log of a
bounded input use monotonicity at the endpoints.
Use log m as a multiple of log 2. Also verify the
two strict comparisons with 2 log 2 following (3).
For arctan 2 use π/2−arctan(1/2), for arctan(4/3)
use π/4+arctan(1/7).

### Price in timing precision

Take the same five m. In order K=m,m² and for each
of these R=Mm,3Mm/2, save in `cost.csv`

* m,K,R, largest clock time and sum of clock times
  in scaled cycles, counting each layer once,
* G as e=⌊log₂ G⌋ followed by G/2^e,
* A/(M²√K), then the raw and midpoint tolerances
  multiplied by M²√K, using zero for an already
  failing comparison.

Keep the largest time as an exact fraction. Round the
sum of times, normalized lag and last three values
down in billionths. Verify the largest time and sum
bound, 1≤G/2^e<2, both success conditions and that
the midpoint tolerance is at least the raw one.
In each working case also evaluate the rates at M,M
with all clocks shifted by fractional magnitude
1/(4M²√K) **against** each weight sign. Check that
the resulting product is accepted exactly when the
corresponding scaled tolerance exceeds 1/4. This
uses the worst allowed error directions.

Predict raw failure at R=Mm,K=m and raw success
in the other three combinations from m=16 on.
At these m predict the same three pass the adverse
timing test even without correction. Predict the sum
of clock times increases strictly toward a number
below one as K increases on this grid.
These calculations test the bounds and costs in the
ideal models. They do not measure implementation
errors or prove the limits.
