# 409 · How steady must the turning be?

The [four-square lamp](../406-shells/)
cancels exactly on every prime when the
arrows turn at a steady rate. Keep the
same winding and let the rate vary, but
always turn forward. How much of the
test survives?

We predict that **arbitrarily small
variations can destroy every exact
zero at once**. With a positive threshold,
the lamp should tolerate a definite
speed error. We give the leading constants
for four ways to measure that error.

## What we keep

Use the [finite reference](../406-shells/PLAN.md#what-is-fixed-before-seeing-a-wave)
at radius one. For integer M≥4 put
N=M², J=4N, K=⌊(N−1)/2⌋. Write

    R(z)=(Σ_{m=−M}^M z^(m²))⁴ − 16z(Σ_{j=0}^K z^(2j))² − 24z²
        =Σ_{k=0}^J h_k z^k,
    C=(2M+1)^4 + 16(K+1)² + 24,
    e(x)=exp(2πix).

The unknown ring now has arrows

    u(x)=e(nx+φ+f(x)),      1≤n≤N.

Use any initial phase φ and any real
periodic C¹ function f of period one
with n+f′(x)>0 everywhere. Speed means
turns of the arrow per lap in space.
The ring is frozen during the scan.
Use either the integral over one lap
or the arithmetic mean at j/J for
j=0,…,J−1. Write brackets for that
average. The instrument makes one
brightness comparison. For convenience
report its amplitude in units of 1/C,

    A=⟨conj(u(x)) R(e(x))⟩,
    brightness = |A|²/C².

The exact rule reports prime at A=0.
The fixed positive threshold from 406
reports prime at |A|≤4. Also allow a
threshold chosen in advance for the
whole range. Use exact preparation,
positions and detector here, with no
uncertainty except the input shape.

For f=0 the amplitude is e(−φ) h_n.
By [Jacobi's theorem](https://web.maths.unsw.edu.au/~mikeh/webpapers/paper18.pdf#page=1)
as used in 406,

    h₁=−8,      h_n=0 on primes,
    h_n≥24 on composites through N.                           (1)

In a sampled scan use the coefficients

    H₀=h₀+h_J=17,       H_k=h_k for 1≤k<J,

extended periodically modulo J. Indeed
the constant term and the sixteen corners
of the box agree at these samples.

## Predictions for a positive threshold

Use one of two speed errors,

    peak = max |f′|,       RMS = (∫₀¹ |f′|²)^(1/2).

The second is the root mean square.
Measure these on the whole ring even
when using the sampled scan. For either
norm require the error to be at most

    δ_n = w_n δ,
    w_n = 1 for absolute error,    n for relative error.

Require correctness for every allowed
input. Take the supremum of δ permitting
this guarantee. For the free threshold
we may choose a different threshold for
each M and δ. For either scan and either
weight we predict, as M tends to infinity,

    P=∏_{3≤p≤log N prime} p/(p−1),
    κ=2/π for peak,        1/√2 for RMS,

    fixed threshold limit ∼ 1/(3κ N P w_N),
    free threshold limit  ∼ 2/(3κ N P w_N).                 (2)

Use natural logs. P grows like a positive
constant times log log N by [380](../380-grids/PLAN.md#how-many-counts-survive-a-longer-screen).
We predict the second limit even if we
allow any decision from that brightness.
Count **one is part of the guarantee**.
It gives the factor of two. Its amplitude
stays near eight, twice the fixed threshold.
Just above the second limit a prime
can reach that same brightness.
We give no claim of an optimal reference.
At any fixed M, sufficiently small δ is
safe by continuity. Indeed after absorbing
f(0) into φ we have |f|≤δ_n by integrating
its derivative. This changes the amplitude
by at most 2π C δ_n.

## A small change that spoils exact darkness

Set X=e(x). For 0<a<1 real, use

    u_a(x)=X^(n−1) (X−a)/(1−aX).

The last factor has length one. It has
winding one by continuous change from a=0.
Differentiating its argument in turns
gives speed (1−a²)/|1−aX|². Thus this
is an allowed wave, with peak speed error
2a/(1−a). The additive change of phase
is the same for every n. These errors
can tend to zero even relative to the
budgets in (2).

The expansion on the circle is

    u_a(x)=−a X^(n−1)+(1−a²) Σ_{j≥0} a^j X^(n+j).

It converges absolutely. For the integral,

    A=−a h_{n−1}+(1−a²) Σ_{j=0}^{J−n} a^j h_{n+j}.          (3)

This polynomial in a has integer coefficients
and leading coefficient −h_J=−16.
Any rational root in lowest terms has
denominator dividing 16 by clearing
denominators and reducing modulo that
denominator. Thus **every prime lights
up** whenever the reduced denominator
of a exceeds 16.

For the J samples sum the geometric
tails at each residue to get

    A=−a H_{n−1}+
        [Σ_{j=0}^{J−1} a^j H_{n+j}]/[Σ_{l=0}^{J/2−1} a^(2l)]. (4)

Upon clearing the positive denominator,
each coefficient has magnitude at most
2C. The even powers retain the H entries
of the same parity as n. Among these
one equals h₁=−8 for odd n or h₄=24
for even n. Thus this polynomial too
is nonzero. Taking a=1/q for any integer
q>2C makes the exact lamp light on every
count in either scan.

### Why changing a linear reference cannot save the exact rule

Fix a count. Suppose a continuous complex
reference gave zero amplitude on every
sufficiently small monotone deformation
of that count. Use f=t g for arbitrary
smooth periodic real g and let t→0.
The speed stays positive for small t.
Differentiating at zero shows that the
reference times e(−nx) has zero integral
against every such g. If its real or
imaginary part were nonzero somewhere,
a nonnegative smooth bump inside a
neighborhood of strict sign would give
a contradiction. The reference is zero
everywhere, so it cannot light on another
count. At finitely many fixed locations
the same argument isolates each location
by a bump, after combining any repeats.
This obstruction concerns exact zeros
of a linear comparison followed by
brightness. A positive threshold avoids
that requirement.

## How large can neighboring coefficients be?

Take D a fixed positive integer. Use
h_k on [0,J] for the integral and H_k
modulo J for the samples. In either
case denote the coefficient by b_k.
Fix 1≤n≤N. Uniformly for |k−n|≤D
in the respective index range we claim

    |b_k| ≤ (12+o(1)) N P,                                  (5)

and all but at most one such coefficient
are o(N P). All coefficients everywhere
are O(N P). These estimates include even
the case of a small n where the sampled
indices wrap around.

### Bound the peaks

Write a positive k as 2^l m for odd m
and put

    Q(m)=∏_{p|m prime} p/(p−1).

The complete shell size by (2) of 406
is 8 times the sum of divisors of m if
l=0 and 24 times this sum if l≥1.
Expanding the finite geometric sums over
the prime powers shows that the divisor
sum is at most m Q(m). In particular
the shell size is at most 12 k Q(m).
Truncating to the box cannot increase
this size. Both subtractions in R have
coefficients O(N) since each coefficient
of the squared second sum counts at most
K+1 pairs.

For any odd m≤(4N)²,

    Q(m)≤(1+o(1))P.

Indeed at most 2 log(4N)/log log N primes
above log N divide m. Their contribution
to log Q(m) is O(1/log log N). This gives
the global estimate. At positive indices
through N+D it gives (5). For two different
such indices k,k′ in the window, a prime
common to their odd parts m,m′ divides
the nonzero difference of size at most
2D. Thus Q(m)Q(m′)≤O_D(1)Q(mm′)=O_D(P).
The smaller of the two coefficient
magnitudes is O_D(N√P)=o(N P).

The constant term is bounded. In the
sampled case a negative index can use
the top D frequencies of R. For large M
all of h_{J−D},…,h_{J−1} vanish, since
the next shell below the sixteen corners
has squared length at most J−(2M−1).
The subtractions stop below 2N. The
folded constant H₀=17 is harmless as
well. This proves the claims.

### A peak next to a prime

For every sufficiently large N there
exists a prime n with n/N→1 and

    h_{n−1}=(12+o(1)) N P.                                 (6)

We spell out the prime input because a
large coefficient somewhere on the ring
would not suffice. Let L=log N, Y=L/log L
and put

    q=4 ∏_{3≤p≤Y prime} p^{a_p},
    a_p=⌊log Y/log p⌋.

By the bound O(Y/log Y) for the number
of these primes in 380, log q=O(Y)=o(L).
Take the reduced class equal to 3
modulo 4 and 1 modulo q/4.

Apply [Thorner and Zaman, Theorem 1.1,
v2](https://arxiv.org/pdf/2108.10878v2#page=1)
with x=N, interval length N/L and
ε=1/20. Their λ is 1 without an
exceptional zero. Even with one it is
at least a constant times q^(−1/2) by
[their (1.2) and (1.7)](https://arxiv.org/pdf/2108.10878v2#page=2),
using exponent 1/2. Thus the main term
is N^(1−o(1)), exceeding N^(32/37+1/20)
for large N. The denominator in the
error exponent is o(L) since log q=o(L)
and log(x/(N/L))=log L. The relative
error tends to zero. This supplies a
prime n in the class in (N−N/L,N].
No assumption excluding real zeros is
needed.

Now n−1=2m with m odd and divisible
by q/4. The full shell is present and
there is no subtraction here. The sum
of divisors of m divided by m is at least

    ∏_{3≤p≤Y prime} (1−p^(−1−a_p))/(1−1/p) ∼ P.

Indeed each loss p^(−1−a_p) is less
than 1/Y. Their sum is O(1/log Y).
The product of the denominator factors
inverted is asymptotic to P by 380
since log Y ∼ log L. Multiplication by
24m proves (6).

## What the distortion moves into the reading

Absorb f(0) into φ and drop this constant
phase, which only rotates A. Write

    v=e(−f),       V_j=⟨v(x) e(jx)⟩,
    A=Σ_j b_{n+j} V_j.

In the integral include j with 0≤n+j≤J.
In the sampled case use −J/2<j≤J/2,
one representative of each residue.
Set b_k=0 outside the integral's range
when needed.

Both norms give ‖f′‖₂≤δ_n and |f|≤δ_n.
For the integral, orthogonality applied
to v′ and integration by parts give

    Σ_j j² |V_j|² ≤ δ_n².                                  (7)

Indeed ‖v′‖₂=2π‖f′‖₂. We only need
the sum of squares of the projections
onto finitely many orthonormal vectors,
bounded by the squared norm by subtracting
those projections. In the sampled case
write v_i=v(i/J) and v_J=v₀. Integrate
v′ over each sampling interval, then
use Cauchy–Schwarz to get

    Σ_j 4 sin²(πj/J) |V_j|²
       = J⁻¹ Σ_i |v_{i+1}−v_i|² ≤ (2πδ_n/J)².

Here the finite exponentials are a full
orthonormal basis under the sample mean.
Using sin(π|j|/J)≥2|j|/J proves (7)
with the extra factor π²/4 on its right.

For either scan these inequalities and
Cauchy–Schwarz show that for fixed D

    |Σ_{|j|>D} b_{n+j} V_j| = O(N P δ_n /√D),                (8)

since Σ_{|j|>D} j^(−2)≤2/D. The constant
is independent of D.

### The best single frequency

For each fixed nonzero j, as δ_n→0 and
M→∞,

    |V_j| ≤ κ δ_n/|j| + O_j(δ_n²+δ_n/J).                  (9)

To see this, replace v by 1−2πi f
with pointwise error at most 2π²δ_n².
The constant makes no contribution.
For the sampled scan replace the average
of f e(jx) by its integral. The error
is at most (1+2π|j|)δ_n/J by integrating
the absolute derivative over each cell.
This applies also when f′ has high
narrow peaks. Integrate by parts. The
remaining magnitude is

    |∫₀¹ f′(x) e(jx) dx|/|j|.

Rotate inside the absolute value so
the integral is real and nonnegative.
For real f′ this tests it against a
cosine of frequency j with some phase.
The absolute cosine has integral 2/π
and its square integrates to 1/2. This
proves both versions of (9).

At j=−1 either constant can be approached
with monotone smooth turning. Under the
RMS cap use f′=δ_n√2 cos(2πx).
Under the peak cap take

    f′(x) = δ_n cos(2πx) / √(cos²(2πx)+1/M).

Each has mean zero by a half turn. The
second choice approaches the sign of
the cosine after dividing by δ_n, away
from its two zeros, with magnitude at
most one. Thus its normalized projection
tends to 2/π by bounded convergence.
Both keep positive total speed for
small δ_n. Their normalized shapes are
the same for every n.

### Finish the comparison

Take any fixed t>0 and set

    δ=t/(N P w_N).

Then δ_n≤t/(N P) for every count. By
(5) and (9) the sum over 0<|j|≤D has
magnitude at most 12κ t+o(1) for fixed D.
Only one coefficient in this window
can contribute at leading order. Use
(8), taking M→∞ first and then D→∞.
We obtain, uniformly over counts and
allowed shapes,

    |A−h_n V₀| ≤ 12κ t + o(1).                              (10)

The zero frequency has |V₀|=1+o(1)
uniformly by |f|≤δ_n. At n=1 all
the coefficients in a fixed window are
bounded for large M, including the
sampled wraparound. So |A|=8+o(1)
there, by the same two limits.

For the prime of (6) choose the shapes
after (9). At j=−1 the product has
magnitude 12κ t+o(1), since w_n/w_N→1.
Every other term in a fixed window is
o(1) by (5) and h_n=0. The tails again
obey (8). Thus the supremum of |A| over
all primes and shapes is exactly
12κ t+o(1).

If 12κ t<4 the fixed threshold is
therefore safe for large M, using (1)
and (10) on nonprimes. Above 4 the prime
witness defeats it. When 12κ t<8 we
may still choose a threshold strictly
between 12κ t and 8. One stays above
it, and every composite has magnitude
at least 24−12κ t−o(1).

If 12κ t>8, use the same normalized
shape at that prime and at one. Start
with zero deformation and continuously
increase the strength to its chosen
value. The prime goes from dimmer than
one to brighter. Somewhere the two
brightnesses agree exactly, with both
waves still turning forward. No decision
from that brightness alone can always
be right. These examples even use the
same additive phase change on both waves
in the absolute test, or the same change
of position on both in the relative test.
This proves (2) by monotonicity in the
permitted error. No claim on equality
at a given finite M is needed.

## Finite checks before scoring

Use the reference and scoring ranges of
406. All positions, arithmetic and turns
are exact. Here shape variation is the
only change. The 406 results are known.
There are no new pilots, inputs or random
draws. Use standard Python integers and
reduced fractions, with integers for
denominator one. The analytic claims
need separate review.

### When do exact and threshold reports differ?

For M=10 test every n=1,…,100 under
the common deformations (3) and (4).
Use a=0 then 2^(−k) for k=20,14,10,7,5
in that order. In `distortions.csv`
give 600 rows by a then n. Record a,
n, prime label (1 for prime), then for
the integral followed by the samples

* floor of 10⁸ |A|,
* exact dark flag (1 iff A=0),
* threshold dark flag (1 iff |A|≤4).

Decide both flags before rounding.
Require 0≤|A|≤C, and both rules correct
at zero deformation. Require no exact
zeros in the integral at any nonzero
setting or in the samples at 2⁻²⁰.
Require both threshold rules to stay
correct at 2⁻²⁰, since

    |u_a−X^n| ≤ 2a/(1−a)

by direct subtraction, costing less
than four in amplitude after multiplying
by C. Check this last inequality only
at that setting.

Predict

* No exact zeros in the samples at any
  of the other nonzero settings either.
* For each scan the first threshold
  mistake in this order occurs at 2⁻⁷.
* Both scans give identical threshold
  decisions on every tested count at
  each setting. Their amplitudes at one
  differ by more than 1/4 at 2⁻⁵.

### Certify both sides of a speed limit

Use M=4,7,8,10, and every count from
one through N for each. Test the integral
and the J samples, absolute and relative
speed error, and the peak and RMS norms.
Use the fixed threshold 4, then give a
bound for allowing any threshold.

For the lower bounds put

    D_n = c Σ_{j≠0} b_{n+j}²/j²,

in the respective index ranges of (7).
Use c=1 for the integral and c=121/49
for J samples, bounding π²/4 by this
rational. Then

    |A−h_n V₀| ≤ δ_n √D_n,
    |V₀| ≥ 1−5δ_n²/4.

The first inequality follows as for (8).
For the second, the total variation of
f over the lap is at most δ_n. Since
f is periodic its range has length at
most δ_n/2 by considering both arcs
between extreme values. Subtract the
midpoint to leave |f|≤δ_n/4. The real
part of the average of e(−f) is then
at least 1−π²δ_n²/8 by the quadratic
cosine bound, and π²<10.

A threshold T is certified if for
every count

    δ_n √D_n < T                                 on primes,
    |h_n| (1−5δ_n²/4) − δ_n √D_n > T             otherwise.

Include one with |h₁|=8. For the fixed
case use T=4. In the free case try
T=4 and T=6. One common choice must
work for the entire range.

For the opposite bound try each prime n
with f(x)=g cos(2πx)/(2π), φ=0. Choose
g=δ_n in the peak case and g=√2 δ_n
in the RMS case. Require g<n. The
imaginary part alone proves

    |A| ≥ g |h_{n−1}+h_{n+1}|/2 − C g³/6.                  (11)

Indeed the two adjacent frequencies
supply the linear term, with no alias
there since 1≤n−1<n+1≤N+1<J. The
quadratic term is real since the average
of R(e(x)) e(−nx) times any real even
function is real in either scan. Expand
exp(−i g cos(2πx)) through degree two,
bounding the remainder by g³/6 pointwise.

Require (11) strictly above 4 to defeat
the fixed rule. Require it strictly above
8 in the free case. A smaller multiple
of this distortion then gives brightness
exactly matching the **undistorted** one.
Here we allow different shapes per input.
The stronger common-shape conclusion in
the limiting proof is separate.

Try δ=2⁻ᵏ for k=1,…,24 in each case.
Save the largest certified δ and the
smallest δ with a defeating example.
Prefer the smaller threshold on a lower
bound tie and the smallest prime on an
upper bound tie. In `margins.csv`
give 64 rows in nested order

* M increasing,
* sampled flag 0,1,
* relative flag 0,1,
* RMS flag 0,1,
* free threshold flag 0,1.

After those five fields give lower k,
chosen T, upper k and defeating n.
Require both bounds to exist with lower
δ strictly below upper δ. Use two zeros
in place of a missing bound, marking
that comparison unresolved. Require the
free bounds to be at least the fixed
bounds in δ, and the RMS lower
δ to equal the peak lower δ since the
lower certificate is independent of
the norm. The cubic in (11) could in
principle decrease as g increases.

Predict

* At every setting the upper δ is at
  most sixteen times the lower δ.
* In the fixed comparison for M=10
  each upper example has n>50.
* For every setting the RMS upper δ is
  at most the peak upper δ.
* For each M at least one upper δ
  strictly improves (decreases) under
  RMS versus peak. Require the other
  flags in such a comparison to match.

These comparisons bound the finite
optima. Their exact values remain open.

### Independent calculations

The driver uses the same signed point
count and ordered-pair subtraction as
406, with the same classroom labels.
Evaluate (3) and (4) by direct integer
polynomial sums after clearing denominators.
Build D_n by summing over signed distances.
Use exact squares after checking signs
to decide the strict tests.

The checker squares the signed mode
polynomial twice and uses the triangular
coefficient list for the subtraction.
Obtain labels by crossing out the
ordinary multiplication table with both
entries from two to 100. For (3) solve
backward

    A_n − a A_{n+1}=h_n−a h_{n−1},

starting at A_{J+1}=−a h_J. For (4)
use H in place of h, imposing the
periodic boundary A_{J+1}=A₁. The same
recurrence follows by subtracting the
two series. Solve with an affine function
of the unknown A₁. Test the rounded
magnitudes between adjacent grid values.
Rebuild D_n over the original frequencies
by absolute distances or circular distances
after merging the two end coefficients.
Use rational intervals from integer square
roots for the strict tests. Refine from 64
to 1,024 fractional bits by doubling if
needed, checking equality directly by
squaring. Leave any unresolved comparison
open.

Compare every field, header and row order.
Keep all forecast misses including ties
on strict tests. A failed control or
replay leaves affected conclusions open.
The largest polynomial has degree 400.
The driver counts at most 21⁴ signed
points for each M. Each of the 64 settings
uses at most 24 speeds and 100 counts.
Aim for seconds per program on one CPU.
