# 354 · How long a block can several clocks cover?

[353](../353-root/) uses one rotating wave to follow
the root of an unknown count. Try several radii, still
making a single comparison. What do we gain by setting
the radii as well as the times? Could extremely close
radii with large opposite weights do even better?

## Predictions and scope

Fix integers r≥2 and k≥1. Put

    β=1/r,       γ=β(1−β),       d=2k+2.

Give the camera a center X and tell it that the positive
integer count n satisfies |n−X|≤δX. Write y=n/X.
As in 353 use the branch of the movie with direction
at position x and scaled time t given in turns by

    nx − 2tR(√(R²+n²)−R).

Start pointing right at the origin. Multiply k such
arrows together and include a fixed reference. Use radii
R_j=X a_j with a_j>0 and times X^(β−2) U_j/(2a_j).
Conjugation at the origin allows a negative time.
Put the first position at L X^(β−1) in laps, the
others at zero. For a conjugated first arrow reverse
its position too. With reference angle X^β(C−Σ U_j a_j)
the phase is

    Φ(n)=X^β g(y),       g(y)=C+L y−Σ U_j √(y²+a_j²).

Choose all settings from the known block and exponent.
We allow arbitrary real C,L,U_j and positive a_j,
including choices changing with X or δ. The **unwrapped**
comparison below uses these real phases before reduction
modulo one, with a specified lift of the positions.

1. Predict the least possible maximum of |g(y)−y^β|
   over the real interval |y−1|≤δ has leading term
   **D δ^d**, with the explicit D below, as δ→0.
   Use an infimum. Predict the same on just the
   integer counts in the block if Xδ→∞.
2. Predict that matching as many derivatives as
   possible at the center instead gives **2^(d−1) D δ^d**.
   Both constructions use positive times of order
   X^(β−2) with radii of order X.
3. Predict a single brightness threshold recognizes
   all r-th powers in the block for large X if its
   half-width is λ X^(1−1/d), for every fixed
   0<λ<(β/(2D))^(1/d). This uses the first construction.

The sharp constant concerns approximation by the displayed
family. A classifier could succeed despite large errors in
the lifted phase. We give no converse about all decisions
using wrapped angles. The extra information on the block
matters in comparing with [352](../352-powers/). No pilot
computations or input tables.

## How close must the root be?

If n is a power, n^β is an integer. Otherwise its
distance from **any** integer is at least

    β(n+1)^(β−1) ≥ β X^(β−1)/(1+δ+1/X).

Indeed the neighboring integer roots give powers at
most n−1 and at least n+1. Integrate the decreasing
derivative over the last unit below n and the first
unit above it. The last inequality uses 0<1−β<1.
Thus there is no collision of the two labels when
the root error is strictly below

    τ = β X^(β−1)/[2(1+δ+1/X)].

Say yes for distance strictly below τ from an integer.
For X≥1 this is less than half a turn. Mix the product
arrow with a right arrow and compare the squared length
to 2+2 cos(2πτ), accepting above it. The sufficient test
on an upper bound E for the normalized error is

    2X(1+δ+1/X) E < β.                                      (1)

This proves prediction 3 given the upper bound in 1.
For λ strictly above the stated cutoff no such uniform
approximation reaches (1) eventually, even on the integers,
by the lower bound. We make no assertion at equality.

## Curvature is a mixture

Put α=1−β/2 and b=(1+β)/2, so α+b=3/2.
Use the probability measure μ on (0,1) proportional
to t^(α−1)(1−t)^(b−1) dt. Denote its moments by m_i.
Integrating the derivative of t^(α+i)(1−t)^b gives

    m₀=1,           m_{i+1}=m_i (α+i)/(3/2+i).

Write (a)_i for a(a+1)…(a+i−1), equal to one at i=0.
For |y²−1|<1 the binomial expansion gives

    y^(β−2) = ∫ φ_t(y) dμ(t),
    φ_t(y)  = [1+t(y²−1)]^(−3/2).

Indeed the coefficient of (y²−1)^i on the right is
(−1)^i (3/2)_i m_i / i! = (−1)^i (α)_i / i!.
The series converges absolutely and uniformly in t
on each smaller closed interval of the expansion.

The target has second derivative −γ y^(β−2). For one
movie take t=1/(1+a²), now a node rather than a time.
The second derivative of √(y²+a²) is √t (1−t) φ_t(y).
Thus any g above has second derivative −γ η(φ_t(y))
for a signed evaluation rule

    η(f)=Σ w_i f(t_i),      U_i=γ w_i/[√t_i (1−t_i)].

Conversely any such rule on at most k interior nodes
can be used, with g(1) and g′(1) set independently
by C,L. Denote η(t^i) by s_i. For z=y−1 let P_j(t)
be the coefficient of z^(j+2) when integrating φ_t(1+z)
twice with zero value and derivative at z=0. Then

    P_j(t) = Σ_{i=⌈j/2⌉}^j (−1)^i (3/2)_i t^i
                 · binom(i,j−i) 2^(2i−j) / [i! (j+1)(j+2)].

This follows by expanding (2z+z²)^i. Its degree is
j and its leading coefficient is (−2)^j (3/2)_j/(j+2)!.
The error g(1+z)−(1+z)^β therefore has coefficient

    γ (μ−η)(P_j)                                           (2)

at degree j+2, writing μ(f) for the integral.

## Pick k radii and k times

Let q be the monic polynomial of degree k orthogonal
to degrees 0,…,k−1 under μ. Solve the k linear equations
for its lower coefficients. The matrix (m_{i+j}) for
0≤i,j<k is positive definite since the integral of
the square of a nonzero polynomial is positive. The
solution exists and is unique. Put

    e=μ(q²),         A=γ 2^(2k) (3/2)_{2k} e / d!,
    D=A/2^(d−1).

For any monic polynomial p of degree k, μ(p²) is
e+μ((p−q)²) by orthogonality.

### Match derivatives at the center

The k roots of q are distinct and in (0,1). Otherwise
multiply q by the product of t minus each interior
sign-changing root. This product has degree below k,
yet its product with q has one sign and nonzero integral.
Use these roots as nodes and integrate the Lagrange
interpolation polynomials there to obtain the weights.
This is Gaussian quadrature. It integrates all degrees
through 2k−1 exactly. Divide by q and use orthogonality
on the quotient and interpolation on the remainder.
Each weight is positive by applying exactness to the
square of the corresponding Lagrange polynomial.

The first missed moment m_{2k}−s_{2k} is e, by applying
μ−η to q². Set g(1)=1 and g′(1)=β. By (2) the error is

    A z^d + O(|z|^(d+1)).

No rule on k nodes can match one more derivative. Indeed
let p be the monic product over the nodes, adding roots
at zero if needed to reach degree k. Then η(p²)=0.
Even arbitrary signed weights leave the finite gap

    max_{0≤i≤2k} |m_i−s_i| ≥ e/4^k,                         (3)

since μ(p²)≥e and the sum of absolute coefficients of
p² is at most 4^k. Matching derivatives through d−1
forces s_i=m_i for i<2k by the triangular formula (2).
Then μ(t^i p)=0 for i<k, so p=q and the weights are
the unique interpolation weights. This proves prediction 2.

### Tilt the error to fit the whole block

Set x=z/δ and Q(x)=2^(1−d)T_d(x), where T_d(cos θ)=cos(dθ).
The recurrence T_{j+1}=2xT_j−T_{j−1} from T₀=1, T₁=x
makes Q monic. Its maximum absolute value is 2^(1−d).
Every monic degree-d polynomial has at least that maximum
on [−1,1], since a strictly better one would differ
from Q with alternating signs at the d+1 extrema, too
many roots for their difference of degree ≤d−1.

Prescribe the coefficients of g(1+z)−(1+z)^β through
degree d−1 to agree with

    A δ^d Q(z/δ).

The first two fix the free value and derivative. Solve (2)
in increasing order for s₀,…,s_{2k−1}. Each approaches
its original moment as δ decreases to zero. The solution
for the monic polynomial using the new moments therefore
approaches q by the nonzero determinant. Its roots stay
simple and interior by the strict sign changes around
the original roots. Compute interpolation weights from
the new moments instead of μ. They approach the original
positive weights and match all prescribed moments by the
same division argument, treating the moment list as a
linear functional on polynomials of degree at most 2k−1.
Hence the degree-d coefficient tends to A. The remainder
is O(δ^(d+1)) uniformly on the block since the weights
stay bounded and the kernels have bounded derivatives
there for all t∈[0,1]. The leading uniform error is D δ^d.
The nodes and weights have interior and positive limits,
respectively, giving the claimed orders for R_j and times.

## Could huge signed weights evade this limit?

Suppose a sequence of candidate errors is O(δ^d) on
the real interval or just at the integer counts with
Xδ→∞. We may combine coincident nodes. Put

    M=1+max_{0≤i<k} |s_i|.

For any smooth f on [0,1], |η(f)| is bounded by a
constant depending only on k times M times the largest
absolute derivative of f through order k−1, including
order zero. Interpolate at the distinct nodes in Newton
form. Each coefficient of order j is bounded by the
j-th derivative supremum divided by j!, by subtracting
the interpolating polynomial on the first j+1 nodes
and applying Rolle's theorem j times. The Newton products
have sums of absolute coefficients ≤2^j. Apply η to
the polynomial, which agrees at its nodes. This bound
has no inverse powers of the distances between nodes.

First expand the error in z through degree k+1. Its
remainder is O(M δ^(k+2)) uniformly for |z|≤δ. Indeed
the integrated kernel has the same Taylor bound without
M after any number up to k−1 of derivatives in t, by
smoothness on a compact neighborhood of y=1 times
[0,1]. Apply the preceding interpolation bound to the
remainder. The affine terms have no remainder.

In the coordinate x the polynomial part has all
coefficients O(M δ^(k+2)). Take k+2 fixed distinct
sample points in [−1,1], or nearest available points
on the rescaled count grid. The grid spacing 1/(Xδ)
tends to zero, so the interpolation matrices have
uniformly bounded inverses by continuity. At these
points use the assumed error and the remainder bound.
Consequently

    (μ−η)(P_j) = O(M δ^(k−j))    for j<k.

Solve triangularly to obtain m_i−s_i=O(Mδ) for i<k.
Thus M≤2+O(Mδ), forcing M bounded. Individual weights
were never assumed bounded.

Now expand through degree d. The same proof using d+1
sample points gives remainder O(δ^(d+1)) and coefficients
in x of size O(δ^d), so m_i−s_i=O(δ^(2k−i)) for i<2k.
With p the node product above, its bounded coefficients give

    m_{2k}−s_{2k} = (μ−η)(p²)+O(δ) ≥ e−O(δ).

By (2) the leading coefficient in x after division by
δ^d is at least A−O(δ). Pass to a subsequence on which
all the divided coefficients converge. The remainder
tends uniformly to zero after division, so the limiting
polynomial has leading coefficient at least A. Its
maximum magnitude is at least D by the alternating
extrema argument. On the grid use points tending to
its maximizer. Any fixed improvement along a subsequence
would contradict this, proving prediction 1.

In fact the nodes of any O(δ^d) family must approach
the Gaussian nodes in increasing order. The k values
μ(t^i p) for i<k tend to zero by the moment bounds
and η(t^i p)=0. The same invertible moment matrix
forces p→q coefficient by coefficient. Thus the nodes
eventually stay separated and away from the endpoints.
The weights converge as well by interpolation. This
rules out both collisions and radii escaping the scale X.

## A square example before testing

For β=1/2 one centered movie gives

    g(y) = 1+y−√((1+y²)/2).

Rationalizing the difference from √y gives exactly

    (√y−1)^4 / [2(1+y−√y+√((1+y²)/2))].

At X=1,000,000 this already covers **950,000 through
1,050,000**. Here √y>0.97, √y<1.03, so |√y−1|≤0.05/1.97.
The sum in parentheses exceeds 1.8. Thus E is below
0.00000012, enough in (1). The constants A,D are
1/64 and 1/512. With two centered movies the nodes
are 1/2±√(1/10) and the constants are 7/3200 and
7/102400. These examples are algebraic predictions.

## Checks before scoring

Use standard Python integers and fractions, without
input files. Compare every field and row count in
`quadrature.py` and independently in `check.py`.
An unresolved comparison or disagreement leaves the
affected result open. Report missed forecasts separately.
Use r=2,3,4,8 and k=1,2,3,4.

### Constants and attempts at cancellation

For each r,k in `constants.csv` save r,k,d, the k
lower coefficients of q in increasing order separated
by a vertical bar, e,A,D, and the next two diagnostics
as exact fractions.

Try three sets of k distinct nodes

    i/2²⁴,     1/2+i/2²⁴,     1−i/2²⁴,      1≤i≤k.

For each use signed weights matching m₀,…,m_{k−1}.
Save the largest absolute weight on the first list
and the smallest over the three lists of the left
side of (3). Require (3) separately on each list.
For k≥2 predict that the largest weight on the first
list exceeds 2^(20(k−1)). Use Lagrange polynomials
in the driver and solve linear equations in the checker.
Require for k=1 that A=γ(2−β)(1+β)/36 as in 353.
Verify the example above including the constants for
two movies, their nodes by q, and the rational error
inequality used for one.

### Exact bounds without rounding the radii

Test both `center` and `tilt`. For every requested
δ compute the first 2k moments of the design above,
indexed 0,…,2k−1. Require a positive definite moment
matrix (s_{i+j}) for 0≤i,j<k by positive leading
pivots or principal minors. Find the monic node
polynomial by orthogonality. Require k strict sign
changes on the grid 0,1/64,…,1 after ignoring zeros,
with both endpoints nonzero. This certifies k distinct
interior roots. As above division gives exactness and
positivity follows from the squares of the Lagrange
polynomials by positive definiteness. A failed matrix
or root requirement **rejects this setting** in the
finite search. A rejection by these sufficient checks
does not prove that the setting is impossible.

Extend the moments through index 18 by the recurrence
from the monic polynomial in the driver. In the checker
use the remainders of powers modulo this polynomial.
Use elimination in the driver and determinants in
the checker to obtain the orthogonal polynomial.
Verify all moment equations and the centered moment
defect at index 2k. Form a polynomial P(x) by using
the calibrated constant and linear terms of the error
and all kernel terms through i=18 in powers of y²−1.
Integrate twice with y=1+δx. Keep all resulting powers
through 38. Use (2) with i truncated at 18 in the
driver. In the checker build successive powers of
2z+z² and integrate their ordinary coefficients.
Require the prescribed low coefficients in both.

With ρ=2δ+δ², a uniform error allowance for replacing
the true difference by P is

    J = γ(1+s₀) δ² ρ^19 (20−19ρ) / [2(1−ρ)²].

Indeed (3/2)_i/i!≤i+1 by induction. Sum the resulting
geometric tail and integrate twice, using the positive
masses of both measures. For the ideal polynomial I(x)
take A δ^d x^d or A δ^d Q(x) respectively. Enclose the
maximum error on the real interval by

    low  = max(0, |P(−1)|−J, |P(1)|−J),
    high = max|I| + sum of absolute coefficients of P−I + J.

At δ=2⁻²⁴ require both designs to pass the matrix and
node tests. Predict separately for each design that
both bounds are within 1% of max|I|. Append the lower
and upper ratios to max|I| for each design to the
16 rows of `constants.csv`, in millionths rounded
outwards.

### Concrete windows

For X=10⁶,10¹²,10²⁴ take δ=2^(−j) with j=3,…,24
in order. Choose the first passing the matrix and
node tests and (1) with E=high. Require success
somewhere for every r,k,design,X. Check every earlier
failure, retaining the immediately preceding reason
as `matrix`, `nodes` or `error` in that priority,
or `cap` for success on the first trial. Save in
`windows.csv` r,k,design,X,j, the integer half-width
⌊δX⌋, this reason, and the lower and upper ratios
2X(1+δ+1/X)·(low or high)/β in billionths rounded
outwards. Check the strict comparison before rounding.
These 96 rows certify sufficient windows on a fixed
menu. They need no list of answers for the counts.

At each r,k,X predict that tilt certifies at least
as large a half-width as center. Separately predict
a **strict** improvement at each X=10²⁴. For each
r,design,X predict the two-movie window is strictly
larger than the one-movie window. A tie defeats a
strict forecast. The upper bounds may be loose for
the wider windows. The minimax result is asymptotic
and depends on the proof above.
