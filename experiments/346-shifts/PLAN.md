# 346 · How long must a fixed number of wave pairs run?

[344](../344-carriers/) checked a product at radius one.
It took order M pairs of movies at bounded time, or
just two pairs running for order M⁶ cycles. Could a
better choice of two pairs be much faster? What if
we have three, four or any other fixed number?

## Predictions

Use precisely the comparison of 344. The two input
waves carry positive integer counts a,b≤M. The proposed
product c ranges from 1 to M². Before playing the
movies add and subtract the input directions, then
add a known integer count j to both waves. Use any
list of at most k such shifts with signed real
coefficients C_i. Put

    g(x)=√(1+x²)−1,              F(n)=Σ C_i g(j_i+n),
    α(a,b)=[F(a+b)−F(a−b)]/4.

Each shifted pair runs for |C_i|/8 scaled cycles with
its own clock. Conjugation reverses the signed rate.
We assume the rotating branch of 344, stable phases,
exact positions, an exact scan of the third wave,
and one optional common adjustment κ. All settings
may depend on M and k but never on the inputs. The
continuous comparison averages as in 344. Accepting
above 2/π works on every triple exactly when

    |α(a,b)+κ−ab|<1/2      for every a,b.                     (1)

Allow arbitrary fractional errors η_i in the pair clocks,
|η_i|≤ρ<1, with both movies in a pair sharing the same
error. Thus the actual coefficient becomes C_i(1+η_i).

For each **fixed k≥2**, as M grows predict these orders
of the best possible costs in this model.

| Resource | Order |
| --- | --- |
| Largest absolute carrier count | M^(1+2/k) |
| Longest time in parallel, also total time | M^(3+6/k) |
| Largest safe fractional clock error | M^(−4−6/k) |

The first two are minima in the sense of infima. The
third is a supremum. We expect one construction to
attain all three orders, **including odd k**. With
two pairs we also predict the least longest time is

    (1+o(1)) M⁶/(16√2) cycles.

One pair fails at M≥5 by 344. No bound here is
uniform in growing k. No claims for different
preparations or measurements. No pilots or imported
tables.

## Lower bound with arbitrary signed clocks

Combine repeated shifts algebraically for the proof.
If a combined coefficient must be large, some original
coefficient has at least 1/k of its magnitude. Use l≤k
distinct shifts. There must be at least one.

The diagonal inputs a=b show that on the even integers
n=2,4,…,2M,

    |F(n)−n²−B|<2,      B=F(0)−4κ.                          (2)

Take an interval of length at least a fixed positive
multiple of M in [M/2,3M/2] that stays this far, up
to a constant, from all −j_i. Indeed cut there at
the at most k points, take the longest piece and
keep its middle half. All constants in this argument
may depend on k.

Take u an even integer near its midpoint. Choose
a small fixed ε>0 and positive even h with h/M→ε.
Make ε small enough that every u+rh for
r=−1,0,…,k+1 lies inside the interval. Write

    t_i=M/(u+j_i),        A_i=C_i/|u+j_i|³.

These t_i are in a fixed compact interval [−K,K]
depending only on k. Some may be very close to each
other or to zero. We will prove the uniform estimate

    Σ A_i P(t_i) = 2P(0) + O(M⁻²)                            (3)

for every polynomial P of degree at most k with
bounded coefficients. Cancellation of large coefficients
makes it unsafe to approximate each term separately
without controlling the resulting errors.

### Extract the moments even when shifts nearly coincide

Put d=h/M. Taking second differences in (2) and
using g″(x)=(1+x²)^(−3/2) gives, for r=0,…,k,

    Σ A_i φ_r(t_i) = 2 + O(M⁻²),
    φ_r(t) = ∫₋₁¹ (1−|s|) H(t,(r+s)d) ds,
    H(t,v) = [(1+tv)²+(t/M)²]^(−3/2).

Indeed the second difference divided by h² averages
F″ with this triangular weight, by two integrations.
The error bound is 8/h². At t=0 each φ_r equals one.

Form new functions ψ_r by applying the r-th forward
difference to φ₀,…,φ_r and dividing by

    d^r (−1)^r r! binom(r+2,2).

They approach the monomials t^r as closely as desired
on [−K,K], including all derivatives through order k,
by choosing ε small and then M sufficiently large.
To see this, after division by d^r the difference is
an average of ∂_v^r H at arguments v between −d and
(r+1)d. Use the fundamental theorem of calculus r
times and the original triangular average. Take
K(k+1)d≤1/2. On this compact region all required
mixed derivatives depend continuously on t,v,1/M.
At v=0 and 1/M=0 the derivative is that of
(1+tv)⁻³, giving the claimed normalization.

Any P in (3) agrees on the l+1 distinct nodes
0,t₁,…,t_l with a linear combination of ψ₀,…,ψ_l
having uniformly bounded coefficients. To see the
uniformity, replace evaluations at these nodes by
successive divided differences on the first one,
first two, and so on. Each divided difference of
order r is bounded by the maximum absolute r-th
derivative divided by r!. Indeed the leading
coefficient of the interpolating polynomial on
those nodes is that difference. Subtract the
polynomial and apply Rolle's theorem r times.
For the monomial columns this new matrix is upper
triangular with diagonal one and bounded entries.
The ψ matrix is as close as desired entry by entry.
Its determinant thus stays away from zero and all
cofactors stay bounded. The divided differences of
P stay bounded too. Equality of the divided differences
gives equality at every node by triangular substitution.

For fixed ε the ψ functions are bounded combinations
of the φ functions. Apply their weighted identities
at the nodes to prove (3), with no dependence on
the sizes or signs of the A_i.

### One distant shift must do substantial work

Choose a large constant D and put τ=D M^(−2/k). In
(3) take

    P(t)=∏_{|t_i|>τ} (t−t_i),

using one for the empty product. Its coefficients are
bounded independently of D. For large M, τ<1 and
|P(0)|≥τ^k=D^k M⁻². Divide (3) by P(0), taking D
large enough that the absolute error is at most one.
On the small nodes |P(t_i)/P(0)|≤2^k. It follows
that **some** node has |t_i|≤τ and |A_i| bounded
below by a positive constant. Consequently

    |j_i| ≳ M^(1+2/k),       |C_i| ≳ M^(3+6/k).

Here ≳ means bounded below by a fixed positive multiple
for all sufficiently large M. These give both time
lower bounds. At input M,M the corresponding g
difference has magnitude at least M by the derivative
bound on the distant interval. Varying just this
clock in both directions, or varying all clocks for
that shift together, requires

    ρ |C_i| M/4 < 1/2.

This proves the upper bound on the permissible error.

## Match the orders using k pairs

Choose an integer R asymptotic to B M^(1+2/k) with
a sufficiently large fixed B. We now use B for this
scale factor only. We want distinct shifts with
|j_i| of order R. Put

    b_i=j_i/R,       r_i=1/b_i,       C_i=2w_i |j_i|³.

The desired curvature is two. If the w_i sum to one
and the moments Σ w_i r_i^p vanish through p=k−1
starting at p=1, the first k−1 corrections to that
curvature cancel in the leading expansion. But the
first derivative can still be huge. We need a way
to cancel it too.

### Choose the shifts before the weights

Let H_p(b) be the sum of all products of p entries
with nondecreasing indices, allowing repeats, and
H₀=1. Equivalently its generating function is
∏(1−b_i x)⁻¹ by multiplying geometric series. For
nodes r_i put

    d_i=1/∏_{j≠i}(r_i−r_j),      L_i=∏_{j≠i} r_j/(r_j−r_i).

Polynomial interpolation as in [342](../342-layers/)
gives

    Σ L_i r_i^p = 1 for p=0 and 0 for p=1,…,k−1,
    Σ d_i r_i^p = 0 for p=0,…,k−2 and 1 for p=k−1.

Indeed the first evaluates at zero and the second
takes the leading coefficient. We also have

    Σ L_i b_i³ = H₃(b),
    Σ d_i b_i³ = (−1)^(k−1) (∏ b_i) H₂(b).

For the first identity expand ∑ L_i/(1−b_i x),
which equals ∏(1−b_i x)⁻¹. Multiply by the denominator
and evaluate at each x=1/b_i to verify it. For the
second use d_i=(−1)^(k−1)(∏ b_j)L_i/b_i.
Here H₂(b)=[(Σ b_i)²+Σ b_i²]/2 is strictly positive.

Take the first k−1 entries to be 1,2,…,k−1. For
a last entry −x the full H₃ is

    H₃ − xH₂ + x² H₁ − x³,

where on the right the H values use just the positive
list. There is a unique positive root x₀. The cubic
starts positive, tends to negative infinity and
its derivative is strictly negative since H₁²<3H₂.
Set j_i=iR for i<k and j_k=−⌊x₀ R⌋. Thus all nodes
have distinct nonzero limits and H₃(b)=O(1/R).
For k=2 the two shifts are opposite. The cubic
condition also works with an odd number of shifts.

### Remove the linear error

Use the rational approximation to g′ at the shifts

    p_i = sign(j_i)[1−1/(2j_i²)+3/(8j_i⁴)].

Its error is at most 5/(16|j_i|⁶) by Taylor's theorem
on (1+x)^(−1/2) at x=1/j_i². Choose

    w_i = L_i + λd_i,       λ = −Σ L_i |b_i|³ p_i / Σ d_i |b_i|³ p_i.

The denominator has a nonzero limit by the H₂ formula.
The numerator is H₃(b)+O(R⁻²), so λ=O(1/R).
The weights stay bounded, all moments through k−2
remain exact, and the moment at k−1 is λ. We get
Σ C_i p_i=0 and thus F′(0)=O(R⁻³).

For |n|≤2M the exact second derivative is

    F″(n) = 2 Σ w_i [(1+r_i n/R)²+1/j_i²]^(−3/2).

Uniformly replace each bracketed power by
(1+r_i n/R)⁻³ at cost O(R⁻²) by the mean value
theorem. Expand through degree k−1 in n/R. All
remainders are bounded by a constant times (M/R)^k
since the nodes stay bounded and M/R→0. Hence

    F″(n) = 2 + O(R⁻² + (M/R)^(k−1)/R + (M/R)^k),
    F(n)−F(0)−n² = O(M/R³ + M²/R² + M^(k+1)/R^k + M^(k+2)/R^k).

The last term is of order B^(−k), with constants
independent of B≥1 for large M. The others tend to
zero. Take B large enough for a strict fixed margin
in (1) with κ=0. All shifts are O(R) and all clocks
O(R³). The rate error from clock errors is bounded by
ρM Σ |C_i|/2 since |g′|≤1. Thus we can tolerate a
positive constant times 1/(M R³), proving the three
predicted orders.

## The fastest two-pair comparison

Suppose k=2 and max |C_i|=O(M⁶) along a sequence
of successful designs. Use (3) again with its local
coordinates t_i,A_i. The two shifts are distinct by
344. We first show both shifts have size of order M².

If one or both have |j_i|/M² unbounded, pass to a
subsequence with each such ratio tending to infinity
and the others bounded. Kill the bounded-ratio shifts
with P in (3) using the product of the corresponding
linear factors. Its degree is at most one, with
|P(0)| bounded below by a constant times 1/M.
For the omitted shifts t_i=o(1/M), A_i=o(1), so
division by P(0) gives a contradiction. Now both
ratios are bounded and |t_i| is at least a constant
times 1/M. Taking P with both factors gives
|t₁t₂|=O(M⁻²) by (3). Thus both shifts have the
claimed size.

Pass again with j_i/M²→b_i≠0 and A_i→a_i. By (3)
on the first two powers, including the constant,

    a₁+a₂=2,         a₁/b₁+a₂/b₂=0.

A diagonal first difference from (2) gives F′=O(M)
at some point of [0,2M] by the mean value theorem.
Divide by M⁶ and use the limiting signs of g′ there.
We obtain a₁ b₁³+a₂ b₂³=0. Neither a_i can vanish.
Thus b₁⁴=b₂⁴. The first two equations force opposite
b_i with common magnitude r>0 and a₁=a₂=1. Consequently
max |C_i|/M⁶→r³.

### A quartic obstruction

For |x|≤2 put n=Mx. Then F(n)−F(0)−n² is a polynomial
in x of degree at most four up to uniform o(1). Its
fourth coefficient tends to 1/r². Indeed on these
distant intervals use

    g(y)=|y|−1+1/(2|y|)+O(|y|⁻³).

The remainder has derivative O(|y|⁻⁴) by the same
expansion of g′. Thus after subtracting the value at
zero in the n variable the weighted remainder costs
O(M⁶ M/M⁸)=o(1). Expand the reciprocal in n/j_i
through degree four. Its weighted tail is O(1/M),
and its fourth coefficient in x is
Σ C_i M⁴/(2|j_i|⁵)→1/r².

Add 4κ to this polynomial. By (2) its values stay
bounded at five even-grid inputs tending to distinct
x in (0,2]. Interpolation bounds every coefficient.
Pass to a subsequence so the original polynomial
converges to P and κ has a finite limit κ₀, using the
original zero constant coefficient. Taking limits
in (1) along dense input grids gives

    |[P(x+y)−P(x−y)]/4 + κ₀| ≤ 1/2,      x,y in [0,1].

Here x=a/M,y=b/M. Replacing P(v) by P(1−v) and
κ₀ by −κ₀ gives the negative of the original residual
at 1−x,y. Average these two valid inequalities by
convexity. The common shift drops out and the new
polynomial is symmetric about 1/2, thus of the form

    [(v−1/2)⁴ − q(v−1/2)²]/r² + constant.

Putting X=x−1/2, the residual times r² becomes

    X y (2X²+2y²−q).

At X=1/2 take y=1 and 1/2. The values are
(5/2−q)/2 and (1−q)/4. At least one has magnitude
≥1/4, so r≥1/√2. Equality in this last bound is
possible for the polynomial test. At q=2 the positive
maximum for X≥0 is 1/4 at the upper corner. For
the negative part use 2Xy≤X²+y² to bound it by
(X²+y²)(1−X²−y²)≤1/4 where X²+y²≤1. Reflect for X<0.

### Match the constant

For fixed r>1/√2 put J=⌊rM²⌋ and p=⌊M/2⌋.
Take the two shifts and coefficients

    j_±=±J−p,      C_±=J³−2M²J±p.

Use κ=0. Write v=n−p. As above, expanding the two
reciprocals about J gives, up to an additive constant,

    F(n)=v²+2pv + (v⁴−2M²v²)/J² + o(1).

Indeed the even pair contributes the quadratic and
quartic terms. The imbalance p gives 2pv from the
absolute values and o(1) variation from the reciprocal
terms. The same remainder bounds apply through |v|≤3M.
Thus the limiting residual is exactly the q=2 example
divided by r², with a fixed positive margin. Letting
r decrease to 1/√2 proves the claimed time constant
since the largest time is asymptotic to r³ M⁶/8.

## Checks before scoring

Use standard Python with integers and fractions in
`shifts.py` and independently in `check.py`. No inputs.
Check every saved field and row count. A missed bet
is separate from a straddled comparison or disagreement,
which leaves the affected result open. Use integer
square roots with interval bounds, recognizing perfect
squares exactly.

### Can a fixed set of shifts be ruled out?

Take k=2,…,6 and M=2^m for m=4,8,12,16,20.
Use three synthetic lists of k distinct shifts with
indices i=0,…,k−1.

    near:       j_i=i
    split:      j_i= M+i for i even, −3M−i for i odd
    distant:    j_i=M²+i

With u=M, h=M/8 and r=0,…,k, form the matrix

    Q_{ri}=g(x+h)−2g(x)+g(x−h),       x=j_i+u+rh.

All the diagonal sample positions u+rh and their
two neighbors are even and between 2 and 2M. Let
λ_r be (−1)^r times the determinant with row r
removed. Then λ annihilates every column, by expansion
of a determinant with one repeated column. If
Σ |λ_r|>0, condition (2) requires

    V = h² |Σ λ_r|/(4 Σ |λ_r|) < 1.

Indeed each second difference of F would be within
eight of 2h². This gives a finite exclusion test
even for arbitrarily large coefficients and κ.

In `moments.csv` save k,m,list, the exponent
e=⌊log₂ V⌋, V/2^e rounded down in billionths and
whether V≥1. Require strictly positive V and all
cofactor signs resolved. The driver expands signed
minors by recursion and checks annihilation against
each column by interval overlap with zero. The checker
independently uses permutations for the minors and
a determinant with a column of ones for |Σ λ_r|.

Use at least 1536 binary fractional bits for these
roots. For a square matrix with entries approximated
to within η and all interval endpoints bounded in
absolute value by D, permit determinant error at most
k! k η D^(k−1) for dimension k. Expand by permutations
and telescope each product. Exact integer determinants
on a common scale suffice. Require unique e, rounding
and classification.

Predict every near and split case at m=20 is excluded,
and the distant cases are never excluded throughout
the grid. As a stronger test predict exclusion at
m=12 for all near and split cases. At each k predict
the tested V increases with m for the first two
lists. Score each successive comparison separately.
A list passing this test still has to work
on every input.

### Build the clocks

For each M=8,16,32,64 take k=2,…,6 with B=1,2,4.
Use the general construction with R=⌊B M^(1+2/k)⌋.
Also test the special two-pair construction for each
such M at r=2/3,3/4,1. All coefficients are rational.
In the driver use the interpolation formulas. In
the checker solve the moment equations through degree
k−2 and the approximate derivative equation by exact
elimination. In both check all these equations and
the H₂,H₃ formulas. Verify R by integer k-th powers,
and the integer part of x₀R by the signs of the
cubic at two consecutive multiples of 1/R. Include
the exact root at k=2. In the special design verify
the two shifts and both coefficient formulas directly.

Use κ=0 and evaluate every ordered a,b in range.
Put

    e(a,b) = α(a,b)−ab,
    A(a,b) = Σ |C_i| |g(j_i+a+b)−g(j_i+a−b)|/4.

Require A>0 everywhere. For a successful design the
sharp error threshold is the minimum over inputs of

    (1/2−|e(a,b)|)/A(a,b),

since every value in [−ρA,ρA] is an attainable clock
shift, and equality can move a true match to a
rejected endpoint. For an unsuccessful design record
zero instead. Use at least 192 binary fractional bits
for these roots. In the driver evaluate the shifted
rate difference for each pair using the raw square roots,
summing signed and absolute contributions. The checker
forms F first using rationalized g and uses the sign
of j_i+a for each rate difference in A. Check the
threshold on both sides by bounding all ordered inputs.

In `designs.csv` save M,k, design name (`moment`
or `quartic`), B or r, the scale R or J, the least
signed shift and the following four numbers rounded
down in billionths, using S=R or J respectively.

* Maximum |C_i| divided by S³.
* Maximum |e(a,b)|.
* Maximum A divided by M S³.
* The sharp clock threshold multiplied by M S³.

Save also whether the design succeeds. Require all
decisions resolved before rounding. For the general
design predict success at B=4 in every case. Predict
success at B=2 precisely from k=3 and at B=1 from
k=4, testing each case separately. For each special
design predict success exactly for r>1/√2 at these
finite M as well. At M=64 predict all three special
maximum errors within .01 of 1/(4r²).

The finite tests check formulas, steep clock costs
and possible early failures. The bounds for arbitrary
lists over growing ranges require the proofs above.
