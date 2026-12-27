# 363 · Can one fixed look recognize Fibonacci numbers?

[348](../348-golden/) gives a brightness rule with
two looks at an unknown wave. Could one look do it
with a better choice of radius, position and time?
Even with perfect angle comparisons, we predict a
sharp limit of **half the list** if the instrument
says yes on a vanishing fraction of all counts.

## The observation and predictions

Let the hidden count n be any positive integer. Read
one arrow at radius R>0, position x in laps and time
t in scaled cycles, using the [movie of 345](../345-unitclock/).
The angle in turns modulo one is

    θ(n) = xn − 2tR(√(n²+R²)−R).

Use any finite collection of signs of real
trigonometric polynomials in that angle. These
are finite sums of constants, sines and cosines
with integer frequencies. Coefficients may be
arbitrary. Allow separate answers for ties, and
any decision from the signs. Fix **all** settings
and the decision once, for all counts. This also
allows any fixed finite decision tree using this
same angle throughout. We do not give an unrestricted
decoder the exact angle. For instance an irrational
position at launch already codes n in that model.

Fix a positive integer h. Take the list

    P₀=0,    P₁=1,    P_{i+2}=h P_{i+1}+P_i,    D=h²+4.

This includes Fibonacci at h=1 and Pell at h=2.
The positive terms tend to infinity exponentially.
Count accepted indices among 1 through J. Counting
distinct terms changes the tally by at most one
because of the two ones for Fibonacci. Assume the
number of yes answers among n=1,…,M is o(M).
An exact recognizer would satisfy this assumption.

* Predict at most O(log J) accepted **odd indices**,
  and the same bound for even indices unless
  R=2/√D. The constants can depend on the detector
  and h. All logarithms are natural. With an
  additional theorem on integer solutions we
  predict only finitely many hits in each of
  these cases.
* At that exceptional radius predict limiting
  accepted fraction at most 1/2. A single exact
  brightness tie can accept **precisely the set
  of positive even-index terms**. Thus two looks
  are necessary and sufficient for the whole
  list in the fixed finite sign model of 348,
  where the two-angle test may combine the arrows.
* Predict that every fixed positive angular tolerance
  on our tie accepts a positive fraction of all
  counts. We give the sharp lower limit on the
  scaled tolerance for five choices of h.

No pilots or input tables. The finite challenges
below test the settings and numerical estimates.
The bounds for arbitrary fixed detectors use proof.

## A sparse answer must come from individual angles

An identically zero polynomial gives a constant
answer. Every other polynomial has finitely many
zeroes on the circle. In the variable exp(2πiθ)
multiply by a sufficiently high power to obtain
a nonzero ordinary polynomial. Consequently the
accepted set is a finite union of arcs and points.

Write c=−2tR and

    θ(n) = (x+c)n − cR + c(√(n²+R²)−n).

The last term tends monotonically to zero or is
identically zero. If x+c is rational, then on
each residue class modulo a denominator the angle
approaches a fixed point from one side, or stays
there. Each decision eventually stays constant
on the class. Sparsity thus implies finitely many
yes answers.

If x+c is irrational then the angles fill the circle
uniformly. Indeed at every nonzero integer frequency
the average exponential tends to zero by the geometric
sum for the linear part and the vanishing perturbation.
This gives the circle mean for trigonometric polynomials
and then for continuous functions. To see the approximation
directly, convolve with

    (1/q) |Σ_{j=0}^{q−1} exp(2πijθ)|².

This polynomial has integral one by orthogonality.
It is nonnegative and uniformly O(1/q) away from
any neighborhood of zero by the same geometric sum.
Uniform continuity gives uniform approximation.
Continuous upper and lower bounds with linear ramps
near endpoints now give each arc its length as
limiting frequency. Single points have frequency zero.

Thus a sparse detector in this case accepts only
finitely many individual target angles. If c=0 each
target occurs at most once by irrationality. Otherwise
for one target write the hit condition as

    k = xn+b+c√(n²+R²) ∈ ℤ,                                (1)

where b is the constant −cR minus the target in turns.

### Five hits force a rational constant

Five different hits of (1) force b rational. To see
this, their integer pairs (n,k) lie on

    (k−xn−b)² − c²(n²+R²) = 0.

This quadratic has coefficient one on k². Its other
five coefficients solve a linear system with integer
entries and right side. If the solution were not
unique, a nonzero difference of two candidates
would give

    H(n) k + T(n) = 0

at all five hits with degrees at most one and two.
Substitute (1) and square. The polynomial

    [H(n)(xn+b)+T(n)]² − c² H(n)² (n²+R²)

has degree at most four and five distinct roots.
It must vanish identically. A nonzero H is impossible
since c²H(n)²(n²+R²) would have odd multiplicity
at iR. Thus H and then T vanish. This proves
uniqueness, hence rationality of the coefficients,
in particular −2b on k.

## Three hits cannot stay close together

Write

    r=(h+√D)/2,     λ=r²,      λ+λ⁻¹=h²+2.

The two roots of the recurrence are r and −1/r.
Substitution and the initial values give
P_i=(r^i−(−1/r)^i)/√D. For either parity δ=0,1
consider j≥1 and write

    n_j=P_{2j+δ}=A λ^j + B λ^(−j),
    A=r^δ/√D,       B=−(−1)^δ r^(−δ)/√D.

With y_j=λ^(−2j) set

    G(y)=√((A+By)²+R²y),
    √(n_j²+R²)=λ^j G(y_j),
    G″(y)=−R²(4AB+R²)/(4G(y)³).

The curvature is strictly negative on the odd
branch. On the even branch it has constant nonzero
sign except at R²=4/D. Exclude this one case for
the next argument.

For offsets 0<s<t write

    U_i=(λ^i−λ^(−i))/(λ−λ⁻¹),     w=(U_{t−s},−U_t,U_s).

Here t denotes an integer gap only. These U_i are
integers since they start at 0,1 and satisfy the
recurrence with coefficients h²+2 and −1. At
indices i=j,j+s,j+t in that order, the weighted
sum with w annihilates both λ^i and λ^(−i) by
substitution. Write

    W   = Σ_i w_i √(n_i²+R²),
    W₃  = Σ_i w_i λ^(−3i).

The weights w_i λ^i annihilate both 1 and y_i,
with positive ends and negative middle. Thus
W₃>0 by strict convexity of y². Interpolate G by
a quadratic at the three y_i. Its leading coefficient
is exactly W/W₃ since the lower terms cancel. The
difference between G and the interpolant has three
zeroes. Two applications of Rolle's theorem give

    W/W₃ = G″(ξ)/2,       y_{j+t}<ξ<y_j.                    (2)

In particular W never vanishes. The curvature
is bounded on [0,y₁] for either parity, since G
is continuous and positive there. Using U_i=O(λ^i)
on the two positive terms of W₃ gives, uniformly
over all j,s,t here,

    0 < |W| ≤ C λ^(t−s−3j).                               (3)

Consider a target with at least five hits in all,
so that b has a fixed denominator q. On any triple
of hits of this parity,

    c W = Σ_i w_i (k_i−b)

since n_i is also annihilated. Its absolute value
is at least 1/q. By (3) we must have t−s≥3j−O(1).
For three successive hit indices along this branch
the last must therefore be at least twice the first
once the first is sufficiently large. Taking every
other hit proves O(log J) hits through index J.
Targets with fewer than five hits and the omitted
first odd index cost only a constant. Sum over the
finitely many targets.

### A stronger conclusion using Siegel's theorem

For any target with five hits, the same quadratic
argument shows x,b,c² and c²R² rational by comparing
the coefficients of nk, k, n² and the constant.
Take a common positive denominator d. At each hit,

    Z = d(k−xn−b) ∈ ℤ,    Z² = q n²+s,
    q=d²c²,    s=d²c²R²,

where q,s are positive integers. At any list term
n=P_i with preceding term m=P_{i−1} we also have

    (hn+2m)² = Dn²+4(−1)^i

by the signed identity in [348](../348-golden/PLAN.md#which-pairs-give-one).
So for fixed parity δ the integer polynomial

    f(X)=(qX²+s)(DX²+4(−1)^δ)

must take the square value [Z(hn+2m)]² at n.
Each factor has two simple roots. They can share
a root only if s/q=4(−1)^δ/D, precisely the
exceptional even case.

In every other case apply the finiteness theorem
for polynomial values that are powers, as stated
in [Paulo Ribenboim, 13 Lectures on Fermat's Last
Theorem, XI §3 (3D)](https://staff.math.su.se/shapiro/ProblemSolving/13%20Lectures%20on%20Fermat%27s%20Last%20Theorem.pdf#page=125).
Here the degree is four, all roots are simple,
the exponent is two and the multiplier is one.
It follows that f(n) is a square at only finitely
many integers n. This gives finiteness for each
of the finitely many targets. We use no bound on
the last hit. The gap estimate (3) and the half
limit are independent of this additional result.

## The exceptional radius

Take R=2/√D and let L(n)=√(Dn²+4). At x=0 and
time t=D/4 the angle is

    θ(n)=2−L(n).

Accept exactly at full brightness with a right-pointing
unit reference. Equivalently require cos(2πθ)=1.
This happens precisely when L(n) is an integer.

In that case L(n) and hn have the same parity
by squaring modulo four. Put m=(L(n)−hn)/2. Then
0≤m≤n since 4≤4hn², and

    m²+h mn−n²=1.

By [348's descent](../348-golden/PLAN.md#which-pairs-give-one)
the solutions with absolute value one are precisely
the consecutive pairs (P_i,P_{i−1}). The sign starts
at −1 for (1,0) and reverses at every step. Hence
the positive sign gives precisely the even-index
terms. Conversely each such pair gives L(n)=hn+2m.
This proves attainment of the fraction 1/2. The
duplicated one at h=1 causes no ambiguity in the
set of accepted counts.

### What else can a fixed setting do here?

At this radius with general x,t the angle is

    θ(n) = xn + 8t/D − (4t/D)L(n).

In the irrational-slope case with t nonzero, suppose
one target has three different even-index hits.
Since L is strictly convex, the three rows
(n,L(n),1) are linearly independent. They have
integer entries. Using the target equations with
integer right sides shows that x,t and the target
are all rational.

For such x,t, the directions on the even branch
are periodic in its index. Indeed L(n)=hn+2m
there and the consecutive pairs evolve by an
invertible integer matrix. Reducing modulo a common
denominator gives a permutation of a finite set.
All even directions are rational in turns. Off this
branch L(n) is irrational and all the directions
are distinct. Equality would give a rational
nonzero difference of two square roots of integers.
Their sum would then be rational too, by subtracting
the squares, a contradiction.

Thus the sparse answer accepts a periodic subset
of even indices and at most finitely many counts
outside the corresponding even-index list. If no
target has three even hits, there are only finitely
many even hits. Together with the odd bound this
proves existence of a limiting fraction in every
case. As a second setting take x=1/7 and t=D/4.
An exact tie now gives just the even-index terms
divisible by seven, since rational L(n) is integral.

## Angular tolerance on the exact tie

Return to x=0 and t=D/4. Write ‖u‖ for distance
to the nearest integer. For a fixed tolerance
0<η<1/2, accepting ‖θ‖<η gives limiting frequency
2η by the irrational slope −√D. Indeed D is
strictly between h² and (h+1)² for h≥2 and is
five at h=1. The fraction of these acceptances
coming from outside the even-index list tends
to one.

For a known range through M define the first
false acceptance distance

    E(M)=min ‖L(n)‖

over counts n≤M outside the even-index list, when
nonempty. The strict test accepts only the intended
terms for 0<η≤E(M). With independent angular
errors of magnitude strictly below E(M)/2, the
test η=E(M)/2 still works. Larger error budgets
allow an intended and an unintended reading to
coincide at a midpoint, once both classes occur.
This budget concerns reading errors with exact
settings. The exact tie itself has no positive
error guarantee.

For five choices of h predict

    liminf M E(M) = g/(2√D),      E(M)=Θ(1/M).

Use the following seeds. The column g is the
smallest possible positive |k²−Dn²−4| for integer
k and positive n.

| h | D | g | (k,n) |
| ---: | ---: | ---: | ---: |
| 1 | 5 | 1 | (5,2) |
| 2 | 8 | 3 | (3,1) |
| 3 | 13 | 1 | (4,1) |
| 4 | 20 | 1 | (5,1) |
| 8 | 68 | 3 | (33,4) |

The seeds attain g by substitution. To exclude
g=1,2 at D=8 the possible values 2,3,5,6 of
k²−Dn² are all impossible modulo eight. At D=68
exclude 2,3,6 modulo four and 5 modulo seventeen.

For k nearest to L(n), off the list,

    ‖L(n)‖ = |k²−Dn²−4|/(k+L(n)) ≥ g/(2L(M)+1/2).

To see sharpness write λ³=u+v√D with positive
integer coefficients. Indeed λ=(h²+2+h√D)/2,
and with H=h²+2 we have λ³=(H²−1)λ−H. For even h
the first formula is integral in these coordinates.
For odd h use that H²−1 is even. Also u²−Dv²=1
by conjugation. Starting with any seed, multiply
k+n√D repeatedly by u+v√D. This takes

    (k,n) ↦ (u k+D v n, v k+u n)

and preserves k²−Dn². The counts tend to infinity
with bounded successive ratios, and k/n tends to
√D. Thus |k−L(n)|→0, eventually k is nearest
and these counts are outside the even-index list.
Taking M at these counts gives the lower limit.
Using the last such count up to M gives the
upper order bound for all large M.

## Checks before scoring

Use standard Python integers and fractions only.
Compare every field independently. Use integer
square roots for rational enclosures. For radical
expressions use at least 1024 fractional bits,
rounding bounds outward when limiting denominators.
Increase precision for unresolved comparisons.
Identify zeros algebraically. Leave any remaining
uncertainty or disagreement open. Keep all misses.

### Through each range

Take h=1,2,3,4,8 in order and M=64,256,1024,4096,
16384,65536 in increasing order at each h. For
every count from 1 through M require exact agreement
of both tie settings with the stated labels. Use
the ordinary recurrence in the driver and the
even subsequence with multiplier h²+2 and
subtraction of the preceding term in the checker.
Check the seed identities, residue exclusions,
unit coefficients and preservation under the
first three unit steps. For each seed and its
three successors require k nearest and the
count outside the even list.

For the first setting save in `ranges.csv` the
values h,M, number of exact hits, number of exact
hits at the second setting, number of extra
acceptances at tolerance 1/256, the smallest n
attaining E(M), its nearest integer k, the gap
|k²−Dn²−4| and M E(M) rounded down in trillionths.
Require 30 rows.

For speed one may compare distances by squaring
against rational thresholds before enclosing the
minimum. Use direct distance to the nearest integer
in the driver and the integer gap divided by
k+L(n) in the checker. Verify the lower bound
g/(2L(M)+1/2). Distinct nonzero distances cannot
tie. Such a tie would make a sum or nonzero
difference of two irrational roots an integer.

At each range predict the winner has gap g.
At every M≥4096 also predict the number of extra
acceptances differs from M/128 by less than 25%
of M/128. The limiting results need neither of
these finite predictions.

### Triples on each side of the exceptional radius

In order nest h as above, δ=0,1, κ=1,4,9 with
R²=κ/D, j=1,2,4,8,16 and gap pairs
(s,t)=(1,2),(2,5),(1,8). In `triples.csv` save
h,δ,κ,j,s,t, the sign of W, W/W₃ rounded down
in trillionths and a flag for agreement with

    C=G″(0)/2=−R²(4AB+R²)/(8A³)

to within 1% of its magnitude, using the strict
test |W/W₃−C|<|C|/100 on unrounded bounds. For
C=0 require exact zero and set the flag to one.
Use 0 or 1 for the flag. Require 450 rows.

* Driver. Build n_i and U_i by recurrence and
  evaluate W as a weighted sum of the three
  roots. At δ=0, κ=4 use L(n_i)/√D and verify
  the integer cancellation. Use the three terms
  of W₃ directly.
* Checker. Build n_i from the root formula and
  verify the integers by unique enclosure. Use
  (2) through the leading coefficient of the
  interpolant. Put y₁,y₂,y₃ at the three tested
  arguments in decreasing order and G_i=G(y_i).
  Form the secant slopes

      d_ab = [2AB+R²+B²(y_a+y_b)]/(G_a+G_b).

  Then W/W₃=(B²−d₂₃ d₁₃)/(G₁+G₂). Indeed subtract
  the identities for d₁₂(G₁+G₂) and d₂₃(G₂+G₃),
  then divide by y₁−y₃. At zero curvature use
  the positive linear square root A−By exactly.

Require the predicted sign from (2) including
the zero case. Predict the 1% test passes at
every j≥4. As an earlier challenge at j=1, h=1
predict failure of that test at every nonzero
curvature. These comparisons test how quickly
the curvature at zero represents three finite
readings.
