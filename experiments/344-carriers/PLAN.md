# 344 · Can we check the product at radius one?

In [342](../342-layers/) we multiplied each count
by a succession of integers before playing the movies.
Even that method needed the radius to grow with the
range. Here we **add** known turns. We want one
comparison at fixed radius and fixed maximum time.

## Model and bets

Use the product test in [338](../338-product/) with
positive integer counts a,b≤M and c≤M², M≥2. At
launch form the two waves of counts a+b and a−b.
For any integer j multiply each by the known carrier
exp(2πijx) at position x in laps. A shifted pair now
has counts a+b+j and a−b+j. At radius one the
movie rate for any integer argument n is 2g(n), with

    g(x)=√(1+x²)−1.

For each shifted pair use a signed coefficient c_j.
At scan coordinate s in [0,1] play it through time
|c_j|s/8 cycles. At the origin multiply the first
wave by the complex conjugate of the second. For
c_j<0 conjugate this entire product. Sum the phase
differences by multiplying the comparison arrows.
Thus we use the rate

    α(a,b)=[F(a+b)−F(a−b)]/4,    F(n)=Σ_j c_j g(n+j).

Scan the third still wave once backwards as in 338.
Allow a common rate adjustment κ. Accept if the length
of the continuous comparison average exceeds 2/π.
This is equivalent to |α+κ−c|<1/2 and removes the
unknown starting phases. Consequently the test is
perfect exactly when

    |α(a,b)+κ−ab| < 1/2    for every a,b in range.             (1)

We count shifted pairs with nonzero coefficient. A
repeated shift can be combined algebraically, though
the time cost of that combined coefficient still
applies. We keep the assumptions on the rotating
branch, continuous comparison and phase stability of
338. Use arbitrary real coefficients fixed before
seeing the input. The third scan is the only scan.
We assume exact positions. No choices based on a,b,c
are allowed.

* Predict an **exact** solution with shifts only
  from −(2M−1) to 2M−1 and all |c_j|≤21. At bounded
  time at least order M pairs are necessary. Even the
  total absolute coefficient will have the best leading
  constant, 4M+O(1) for the solution.
* For that solution predict the sharp tolerance to
  independent fractional clock errors in the worst
  directions is asymptotic to 1/(3M²). No design in
  this model can improve the order in M.
* Test equal weights to see how much the adjustment
  at the edges matters. Predict failure eventually
  with a bounded number of extra carriers at each end.
* Remove the limit on waiting. Predict **two** shifted
  pairs are enough and for M≥5 even an unlimited
  time with one shifted pair cannot work.

These claims concern this channel and threshold.
In particular all constructions still supply the
pointwise products at launch. We use no pilot or
external data.

## A finite system that sets every rate

Put N=2M and use indices −N+1,…,N−1. Let

    h_j = [g(j+1)+g(j−1)−2g(j)]/2,
    H_{ij} = h_{i−j}.

The aim is to solve Hc=1, with every component of
the right side equal to one. A unique solution must
be symmetric by reflection. Then F is even, and
its second difference at each interior index is two.
Consequently F(n)−n² is affine over **all integers**
from −N to N, and therefore constant. This includes
both a+b and a−b. We get α=ab with κ=0.

### Can the coefficients blow up?

The sequence h is even and strictly positive by strict
convexity of g. Its sum is one by telescoping, since
g(k+1)−g(k) tends to one on the positive side.
Also

    Σ_{j∈ℤ} |j| h_j = 1.

Indeed twice the sum of j h_j for 1≤j≤k is
k[g(k+1)−g(k)]−g(k), tending to one since
g(k)=k−1+O(1/k) and g′(x)=1+O(x⁻²) for x>1.

The sequence h₀,h₁,… is strictly convex. For j≥1 put

    d_j = h_{j−1}−2h_j+h_{j+1}.

By substitution d₁>1/20 and d₂>1/10. For j≥3,
2d_j is a fourth difference starting at j−2.
It is the integral of g⁽⁴⁾(j−2+u₁+⋯+u₄) over
the unit cube by four applications of the fundamental
theorem of calculus. This is positive because

    g⁽⁴⁾(x)=(12x²−3)/(1+x²)^(7/2) > 0   for x≥1.

As h_j=O(j⁻³) by g″(x)=(1+x²)^(−3/2), two telescoping
sums give

    h_k = Σ_{j>|k|} d_j (j−|k|).

Each triangular sequence max(0,j−|k|) gives a
nonnegative quadratic form. Extend a test vector by
zero on the other integers. The form sums the squares
of the sums on consecutive blocks of length j. At
j=1 it is just the squared norm. Thus H has eigenvalues
above 1/20. They are at most one by the row sums.
This proves existence and uniqueness.

Write c=1+v. The right side for Hv is the vector r
of missing row sums, nonnegative and with sum at
most one. Indeed shift k misses at most |k| entries,
costing at most |k| h_k. Thus

    ‖v‖₂≤20 ‖r‖₂ ≤20,      |c_j|≤21.

These are uniform bounds even at the two edges.
Also the sum of v is c·r by symmetry of H, hence
at most 21 in magnitude. For c_j negative,
4|c_j|≤v_j². Consequently

    W=Σ |c_j| ≤ 4M−1 + 21 + 200 = 4M+220.

At most 400 coefficients can be zero since each
would require v_j=−1. All movies together use up to
4M−1 shifted pairs. The largest individual count
in a pair is at most 4M−1 in absolute value. Total
time counting simultaneous members of each pair once
is W/8 in scaled cycles. In parallel no pair needs
more than 21/8, or 21π/2 in the original time units
at radius one.

## Could a cheaper list work?

Subtract (1) along two consecutive diagonal entries
a=b=r and a=b=r+1. The common adjustment cancels,
giving

    8r < F(2r+2)−F(2r) < 8(r+1),     1≤r<M.                   (2)

Each shifted g changes by less than two since |g′|<1.
At r=M−1 this proves W>4M−4 for **any** successful
design. Thus our absolute sum is sharp to leading
order. If each |c_j| is bounded by a constant C,
more than (4M−4)/C pairs are necessary. Counting
repeated shifts separately still gives this conclusion
because their absolute sums cannot decrease by
separating them.

### How far out must the carriers go?

Suppose each **combined** coefficient has magnitude
at most C. For M≥5 put n=2M−4. By (1) at the three
diagonal counts M−4,M−2,M we have

    F(n+4)+F(n−4)−2F(n) > 32−8=24.

Suppose every |j|≤2M−D with D≥10. Then n+j≥D−4.
The corresponding second difference of g at integer
x≥D−4 is positive and at most 16/(x−4)³. Integrate
g″ twice on intervals of length four. Therefore the
sum is at most

    16 C Σ_{k≥D−8} k⁻³ ≤ 8 C/(D−9)².

This bounds D in terms of C alone, forcing at least
one shift of size 2M−O_C(1) or larger. With repeats
the statement requires the combined bound.

## Clock errors

Let the actual pair times have fractional errors
η_j with |η_j|≤ρ<1, independent in the sense that
all choices are allowed. Both movies in a pair
share one fractional error throughout the scan.
Keep the scan and κ exact.
At a fixed input the extra rate error fills the
interval [−ρA,ρA] with

    A(a,b) = (1/4) Σ |c_j| |g(j+a+b)−g(j+a−b)|.

For any successful design, applying the same signed
fraction to every clock is allowed. Two values of
α at (M,M),(1,1) differ by more than M²−2 by (1).
Some |α| therefore exceeds (M²−2)/2. To stay within
the half-turn tolerance against both error signs
requires ρ<1/(M²−2).

For our exact solution with κ=0 the precise threshold
is ρ<1/(2 max A). We can evaluate its leading term
without solving for every weight. Replacing |c_j|
by one changes A by O(M^(3/2)) uniformly since
Σ |v_j|≤20√(4M−1) and each difference is at most
2M. Replacing g(x) by |x| costs O(M) in this sum.
Then

    ||j+a+b|−|j+a−b|| = 2 min(b,|j+a|).

The deficits max(0,b−|j+a|) sum to b² since all
positive entries are within the chosen index set.
The resulting A is [(4M−1)b−b²]/2. Its maximum is
at b=M, so max A∼(3/2)M² as claimed. This argument
does not identify the maximizing a at finite M.

## Try every coefficient equal to one

Take |j|≤K with K≥2M−1. This symmetric design has
greatest lag at (M,M). To see why set

    e(x) = √(1+x²)−x,    B(n)=n²−F(n)+F(0).

On 0≤n≤K telescoping gives

    B(n+1)−B(n)=e(K−n)−e(K+1+n).

This holds at n=K too, with e(0)=1. Since e strictly
decreases, B is even and strictly convex on the
integer interval from −K−1 to K+1. Thus the lag
[B(a+b)−B(a−b)]/4 increases strictly in each input.
Its minimum l=B(2)/4 and maximum G=B(2M)/4 suffice
for the decisions G<1/2 at κ=0 or G−l<1 at
κ=(G+l)/2. Both G and G−l decrease strictly with
K since e is strictly convex. Indeed G−l uses just
the positive increments starting at n=2.

For x≥1 we have e(x)=1/(2x)+O(x⁻³) by rationalizing.
If K/M tends to λ>2 finite then l→0 and

    G → (1/8) log[λ²/(λ²−4)].

Sum the reciprocals from K−2M+1 to K and subtract
those from K+1 to K+2M. Integral bounds give the
logarithm. Thus the least K in this equal-weight family
divided by M tends to

    2/√(1−exp(−8θ)),       θ=1/2 raw or θ=1 adjusted.

Use λ on either side of the stated value and strict
monotonicity. At K=2M+O(1) the first sum instead gives
G=(log M)/8+O(1), counting the possible endpoint at
zero separately. Hence a bounded number of extra
carriers cannot close the gap for these uniform
weights. The edge adjustment in the exact solution
has bounded squared size and changes this conclusion.

## Just two pairs if the clocks can run long enough

One pair cannot work for M≥5. For any integer x
the difference g(x+2)−g(x) is either zero or has
absolute value at least √5−1, since it increases in
x and vanishes at −1. At r=1 in (2) the zero is
impossible. We need |c_j|<16/(√5−1) there but
|c_j|>4M−4 at the last pair.

Take just j=±J with J=8M². Use the same coefficient

    C=(1+J²)^(3/2) = 1/g″(J)

on both, with κ=0. Subtract F(0) and the two linear
terms in the Taylor expansion about J cancel.
The quadratic term is exactly n². On |n|≤2M write

    F(n)−F(0) = n² + R(n).

The fourth derivative formula and Taylor's theorem give

    0≤R(n)≤ C n⁴/(J−2M)⁵.

Indeed the two cubic terms also cancel, and g⁽⁴⁾
is bounded by 12/(J−2M)⁵ on the whole interval.
Hence |α−ab|≤4CM⁴/(J−2M)⁵<1/8 since
C≤1.01J³ and J−2M≥7J/8. This suffices at every input.
The two clocks run for order M⁶ scaled cycles.

For timing errors, A≤CM by the bound on |g′|.
At (M,M) each absolute difference is at least M
since |g′|≥1/2 on these two distant intervals.
So A there is at least CM/2. The exact safe threshold
for the two clocks is

    min_{a,b} (1/2−|α−ab|)/A(a,b),

with strictly smaller errors required. It has order
M⁻⁷. Using only two shifted pairs is therefore
possible at a very different price.

## Tests before scoring

Use standard Python in `carriers.py` and independently
in `check.py`. No input files. Check every field and
count. Use integer square roots and rational bounds
with at least 144 fractional bits in the working
binary grids. Treat square roots of perfect squares
exactly. Round all noninteger outputs down in
billionths. Unresolved signs, roundings or disagreement
leave the affected checks open. Keep all misses separate.

### Equal weights

Take M=2^k for k=1,…,14. In `edges.csv` save M,
the greatest lag with K=2M−1,2M,3M and the least
working integer K≥2M−1 with no correction and with
the midpoint respectively. Use the telescoping
formula with prefix sums and bisection in the driver.
The checker sums g directly for F at 0,2,2M. For
each minimum verify the test there and failure at
the preceding K if in range. Require both to work
at 3M and G to decrease strictly at the three
sampled K in each row.

At K=3M the first sum of 2M terms in 4G has each
term at most 1/[2(M+1)] since e(x)≤1/(2x) for
x>0. The second sum is positive. Thus G<1/4, a
valid endpoint for the search.

For K=2M predict the first failure of the unadjusted
comparison at M=64 on this grid. For the midpoint
predict M=2,048. Predict persistent failure at all
later rows in each case. These are finite guesses
about near-edge effects.

### The clock settings

Use M=2,3,4,5,8,12,16,24,32. Solve Hc=1. In
`clocks.csv` save M, number of indices 4M−1, least
and greatest **signed** coefficients, W, sum of
squared deviations from one, the largest A over
all ordered inputs and M²/(2 max A).

The driver may exploit symmetry and iterate the
residual update v↦v+1−Hv on trial coefficient
vectors. The checker instead uses elimination with
nonzero pivots. Either may round trial solutions
on a fixed binary grid. Verify each independently
by bounding the residual under the true H by root
intervals. If its largest absolute component is
at most r, pad every coefficient by 20(4M−1)r on
each side by the eigenvalue proof. Require the
padding below 10⁻²⁰ and use the resulting enclosures
for all conclusions. Check d₁ and d₂ strictly above
the stated constants. Require all |c_j|≤21, sum
of squared deviations at most 400, 4M−4<W≤4M+220
and enclosures of F(n)−F(0) containing n² within
10⁻¹² throughout |n|≤2M.

Check the signed and absolute rate sums by direct
evaluation for every ordered pair. For the checker
the sign of each g difference is determined by j+a.
Confirm the desired product is enclosed and A is
bounded above by MW/2. For a common fractional error
budget 1/(3M²) compare the sharp threshold with
choosing the adverse signs in each sum. Set each
error to increase the rate as much as possible,
then reverse all of them. Require agreement on
whether the largest absolute deviation from ab
over these choices and all inputs is strictly
below 1/2.

Predict all coefficients strictly positive, the
outermost strictly larger than every interior one,
and the smallest next to the outermost, on either
side by symmetry. Predict that M²/(2 max A) lies
between 0.32 and 0.35 for M≥16. As a separate bet
predict A(1,M)>A(M,M) in every tested case.

### Two distant carriers

Use the same M, adding 64,128,256. At J=8M² use
the coefficient C above. In `distant.csv` save
M,J, clock time C/8, maximum absolute mismatch,
maximum A divided by CM, and the sharp tolerance
multiplied by M⁷. Check every ordered pair. The
driver sums the two shifted comparisons and the
checker may use F at the absolute sum and difference,
with the absolute contributions separated by their
known signs. Require all A positive and at most CM,
A(M,M)≥CM/2 and errors under the Taylor bound below
1/8. Check the constants of that bound and the
contradiction between the two one-pair requirements
at M≥5.

The fourth derivative estimate suggests a maximum
error near 1/16 and a scaled tolerance near 7/8192.
At each M≥5 predict the former lies between 0.060
and 0.065 and the latter between 0.00084 and 0.00087.
Also predict the two-pair design has a strictly
smaller fractional error tolerance than the exact
solution at every shared M.

These finite comparisons test signs, margins and
bounds. The all-range claims require the arguments
above, including for arbitrary real signed weights
and adversarial choices of the allowed clock errors.
