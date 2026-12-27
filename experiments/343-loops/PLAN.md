# 343 · How much do several changes cost near a tick?

Near every late tick the first change has the price
in [339](../339-neartick/). Near alternate ticks
[326](../326-uniform/) allows **any negative integer**
on the clock. How much more must we spend to get it?

Three possibilities are worth distinguishing.

* Several loops can cost the same as one to leading
  order at special times in [330](../330-energy/).
* If the loops use separate pulses, they still have
  to share one size allowance. This can make the cost
  grow faster than the number of loops.
* The two copies of a pulse may land at other proposed
  crossings. An otherwise optimal arrangement may then
  need extra space or even fail.

## Predictions

Keep the damped wave of 339 on the 8π ring. Launch
from u=1 with velocity

    i [2 sin(x/4) + sin(x/2) + P_x(x)].

Use smooth real periodic P with mean |P|³≤δ³,
0<δ≤2⁻⁴². Keep the initial coefficients through any
fixed finite index d≥2 unchanged. Measure **extra**
energy B=(1/2)∫ |P_x|². At time T let p near 2π be
the upper real-part crossing of the original wave
U with P=0. Put

    b = Im U(T,p),    A = exp(T/4)b,
    ℓ = 8π δ³/A³,     Δ = 2|T−T₀|,     z = Δ/ℓ.

T₀ is a tick 4πk and T approaches it from either
side, **never at the tick itself**. Define

    W = Bℓ/A²,        D_m(z) = m² F(mz),

with the exact bridge cost F of 339.

1. **Even k.** The infimum of W/D₂(z) for winding +1
   tends to one. Fix any sufficiently
   late such tick, then take δ and Δ to zero. There
   is no other way to change by two or more turns.
2. **Odd k.** For each fixed positive integer m the
   infimum of W/D_m(z) for winding −1−m tends
   to one, with the following order of
   limits. Given any relative tolerance, take k
   sufficiently large. For each such k take δ and Δ
   sufficiently small, allowing any relative speed.
   A zero does not count as a defined winding.
3. For every m>1 predict D_m(z)/F(z) strictly increases
   from **m to m²** as z increases from zero to infinity.

The second prediction does not assert an exact limit
at each fixed tick. There can be a price for resetting
the real part between successive crossings. We aim to
make that price arbitrarily small by choosing a late
enough tick. No uniform claim in m or d. No new wave
trajectory, pilot or input tables.

## The cost function

For any z>0 the formulas of
[339](../339-neartick/PLAN.md#a-bridge-between-the-two-heights)
give a unique t>0 decreasing continuously with z. Put

    J₀ = ∫₀¹ 1/√(s³+t²) ds,     J₃ = ∫₀¹ s³/√(s³+t²) ds,
    c = 4/5+2J₃,                z = 2J₀/c,
    F(z) = c²(1+zt²)/2,        F′(z) = −c²t²/2.

A single profile joining heights 1 and −1 with cube
integral one achieves this energy on the line. For m
profiles each using 1/m of that allowance, compress
each length by m. The single bridge must then have
had length mz and compression multiplies the energy
by m. Summing gives the proposed D_m.

The logarithmic slope −zF′/F is zt²/(1+zt²). Here
zt²=2t²J₀/c strictly increases with t since t²J₀
increases by the integrand and c decreases. Thus the
logarithmic slope with its minus sign strictly decreases
with z. It follows that log(F(mz)/F(z)) has strictly
positive derivative in log z for m>1. The two limits
follow from F(z)∼2/z at zero and F(z)→32/25 at
infinity. Also D_{m+1}/D_m>(m+1)/m because zF(z)
strictly increases.

## What counts as a change?

Use 339 and [(1) of 306](../306-pair/PLAN.md#allow-arbitrary-tall-peaks).
Write α=1/4, S=exp(αT₀) and

    f(x)=exp(−αT) P(x+T)/2,    h(x)=−exp(−αT) P(x−T)/2.

Near the upper crossing p and lower crossing −p we have

    Re u = Re U + O(δ),
    Im u = Im U + f+h + O(δ),
    Re u_x = Re U_x + L₊ f + L₋ h + Q₊ f² + Q₋ h²
                           + O(δ)(1+f²+h²).                  (1)

These estimates hold uniformly in P and in a compact
time neighborhood of each fixed tick. The constants in
O(δ) may depend on that tick. By [299](../299-transient/)
a=Re U_x(T,p) tends to a positive limit a∞, b to a
positive limit b∞ and |L_±|=O(T). At the upper crossing
the two Q values divided by S tend to nonzero limits
of the same sign, positive at even k and negative at
odd k. This uses the signed integrals at the ticks
as in 330. The convergence also holds at positions
approaching p, by uniform convergence of the integrals.
The lower crossing exchanges the two Q values and
reverses both signs.

A candidate is a point with Re u=0 and Im u≤0 in
the upper window or Im u≥0 in the lower. All zeros
are candidates. They approach the respective original
crossings. At an upper candidate

    P(x−T)/A − P(x+T)/A ≥ 2−o(1),

with the inequality after swapping the two terms at
a lower one. This is the height test in 339. If u
never vanishes, each candidate contributes exactly
one unit of winding change with sign + for even k
and − for odd k. Indeed the real slope is strict by
(1), with its sign reversed below, and we count the
negative imaginary ray above and positive ray below.
For even k the strict slope holds throughout each
window by the square completion of 306. Hence at
most one candidate per window is possible then.

**Using the order of limits.** In arguments at odd
ticks we can reason by contradiction. A failure at
some fixed tolerance gives arbitrarily late odd ticks
with counterexamples for arbitrarily small positive
δ and Δ. Along such a sequence indexed by n we can
demand all errors O(δ) in (1) before the displayed
peak factors are o(1/n), and Sℓ,Δ=o(1/n). Take
subsequences so the side of the tick is fixed and
all indicated ratios have limits in [0,∞]. Thus all
uses of (1) first allow its fixed-tick constants.
The upper bounds will also use trials moving the
first center by up to 1/n. For even k we can simply
hold T₀ fixed throughout the corresponding argument.

## Lower bound for many candidates

Scale the position by ℓ and the primitive by A as
in 339. Denote the scaled function by P₀. Then

    ∫ |P₀|³ ≤ 1,       ∫ |P₀′|² = 2W.

Select m candidates. For a lower bound we may assume
W≤2D_m(z), since larger values already suffice. Each
candidate uses two positions of P₀ joined by an arc of
length z. Call that arc a bridge. Below we also use
the same argument with m+1 candidates to exclude
unintended crossings.

### Are the bridges disjoint?

For even k the two candidates must be in different
windows. Their bridges are disjoint since Δ tends to
zero and the two windows are separated on the ring.
This applies even if z→∞.

At odd ticks suppose first that z stays bounded.
Between two candidates of the same window separated
by physical distance s, integrating (1) gives

    ∫ (f²+h²) dx ≤ C s/S                                     (2)

on the interval between them with a common constant C.
Indeed the real endpoints agree, the Q terms have
common sign and magnitude at least a fixed multiple
of S, and each linear term costs at most half the
corresponding quadratic magnitude plus O(T²/S).
The original slope stays bounded. The allowed errors
are absorbed, including for arbitrarily large peaks.

At one end either |f| or |h| is bounded below by a
positive constant. By Cauchy–Schwarz on P₀ that
arrival stays at least half as large in magnitude on
a length min(s,c₀ℓ/W) for a common c₀>0. Indeed over
length v in physical units the change in either is
bounded by (b/2)√(2Wv/ℓ). Comparing with (2) gives

    s ≥ c₁ Sℓ/W

for a common c₁>0 and S large. Since zD_m(z) stays
bounded for bounded z, s/Δ tends to infinity. Thus
all the selected bridges are disjoint.

### Charge each bridge once

Take these disjoint cases. Put 2H equal to the smallest
absolute difference of scaled heights at any bridge,
so H≥1−o(1). The weighted square completion of 339
gives for every c>0 and r≥0

    W ≥ m [4c H^(5/2)/5 + 2 ∫₀ᴴ √(c²v³+r) dv]
                         − c²/2 − mzr/2.                     (3)

Here the weight for the absolute variation is
√(c²|v|³+r) on each bridge and c|v|^(3/2) elsewhere.
Each bridge must pay at least its centered traversal
from −H to H. To justify the **complement** charge,
all bridges belonging to one window traverse in the
same net direction when going around the circle. The
signed changes of a primitive with derivative c|v|^(3/2)
on the remaining portions must undo those net changes.
This proves the charge for a single window. When both
windows are used, cut at a point with P₀=o(1) in
each of the two long gaps separating the clusters.
Such points exist by the cube integral. Apply the
argument on each portion separately, losing only o(c)
in (3). Allow this loss when both windows occur.

For z with finite positive limit z₀ take the optimal
parameters for F(mz₀) in 339, multiplying c by m
and r by m². At H=1 and z=z₀ the right side is
exactly D_m(z₀). When z→0 use Cauchy–Schwarz on
each bridge for W≥2m H²/z. When z→∞ with disjoint
bridges use c=8m/5 and r=0. Each case gives lower
limit at least one for W/D_m(z).

### What if one bridge uses part of another?

For odd ticks with z→∞ we do not assume disjointness.
Charge the **positive** and **negative** parts of
P₀ separately. For an upper candidate let

    X = max(0,P(x−T)/A),       Y = max(0,−P(x+T)/A).

For a lower one exchange the two positions, keeping
the positive and negative signs respectively. Then
X+Y≥2−o(1) for every candidate.

Between consecutive selected candidates in one window
there is a point where Re u_x=0 by Rolle's theorem.
At such a point (1) and the same absorption as for
(2) give f²+h²=O(1/S). Thus there is an intermediate
small value of P₀ separating the X samples, and a
small value separating the Y samples, using translations
by the respective ±T. In each list separately the order
within each window is preserved. Distinct windows give
clusters separated by long physical gaps as before,
with intermediate small values by the cube integral.
The same observation supplies the closing gap if only
one window is used.

Write g(v)=sign(v)|v|^(5/2). The total variation of
g(P₀) is the sum of the variations of its positive and
negative parts. Charging each list between successive
small values gives

    TV(g(P₀)) ≥ 2 Σ (X^(5/2)+Y^(5/2)) − o(1) ≥ 4m−o(1).

The last inequality uses convexity. Even coincident
sample positions have not been charged twice for
the same sign. By Cauchy–Schwarz the left side is
at most (5/2)√(2W). This proves W≥32m²/25−o(1),
the remaining lower bound.

## Matching the cost

We use the [three profiles of 339](../339-neartick/PLAN.md#realizing-the-bound-on-the-ring).
For each intended candidate use 1/m of the cube
allowance with strict slack. More precisely use the
construction there in width units ℓ/m at spacing mz,
so each copy costs at most (1+ε)m F(mz) in W for
small fixed ε>0 along the chosen subsequence. Use
peaks of magnitude slightly greater than one in P₀.
The height excess is fixed before taking the limits.
For an upper center y prescribe the positive peak at
y−T and negative at y+T, for a lower one reverse
them. Throughout this construction the profiles are
bounded. The compact supports have total physical
length O(ℓ), even for z→∞.

Periodize and subtract the Fourier projection through
d including the mean. The raw profiles will have
disjoint supports between intended candidates. Thus
their energies add. The removed part divided by A
is O(ℓ) uniformly in centers. As Aℓ=o(δ), the cube
allowance holds with the chosen slack and projection
can only reduce W. Every trial at the intended
centers has strict candidate heights with room to
spare, by (1) as long as those centers approach the
appropriate original crossings. It remains to set
the real parts to zero simultaneously.

### A sign argument on a box

Use the following multidimensional version of the
rectangle argument. On a closed box suppose continuous
functions F_i are strictly negative on the lower face
of coordinate i and strictly positive on its upper
face. They have a common zero.

For completeness rescale to the unit cube. If there
is no common zero, the maximum absolute component has
a positive minimum by compactness. First approximate
all functions uniformly by smooth ones, keeping that
minimum positive and preserving the strict face signs.
For instance extend by clamping each coordinate to
the unit interval and average small translates with
a smooth kernel. Apply a smooth step function to each
component, zero below a small negative threshold and
one above the opposite positive threshold. Choose the
threshold so small that the resulting map G has
G_i=0 and 1 on the two indicated faces, and at each
point some row of its derivative vanishes. Thus its
Jacobian determinant vanishes everywhere.

But the integral of this determinant is one. Expand
along the first row and integrate each term by parts.
Interior terms differentiating the cofactors cancel
in pairs by equality of mixed partial derivatives
and the opposite signs after swapping columns. On
a face for coordinate j>1 the cofactor for column j
has a zero row because G_j is constant along the
face. On the face of coordinate one at zero the factor
G₁ is zero. What remains is the same determinant
integral in one fewer dimension on the face at one.
It is one by induction starting with the fundamental
theorem of calculus. The contradiction proves the
sign argument.

### Even ticks

Use one center near p and one near −p. Their required
launch positions are in separate clusters since Δ→0.
Move each center in a small interval around its own
crossing. Use fixed small intervals keeping the intended
height signs, then the perturbed real parts tend
uniformly to the original ones on the respective
intervals by (1). Apply the sign argument in two
coordinates, reversing the real sign below. Each
resulting center must approach its original crossing.
The real slope is strict throughout each window, so
these two candidates are the only ones. The winding
is +1. Let ε decrease to zero to get prediction 1.

### Odd ticks need horizontal resets

Put all m centers near the upper crossing. In increasing
position order use

    y_{i+1}−y_i = Sℓ d_i,        i=1,…,m−1.

We will choose adjacent gaps d_i in small fixed
positive intervals. Use as equations the real part at
y₁ and the m−1 real differences

    [Re u(T,y_{i+1})−Re u(T,y_i)]/(Sℓ).                       (4)

The first has strict opposite signs at y₁=p±1/n by
our sequence choice after (1). For (4) integrate
the slope in (1). The original part contributes
a∞ d_i+o(1). The integrated linear terms are o(1)
after division since the arrivals are bounded, supported
on lengths O(ℓ) before projection, |L_±|=O(T) and
T/S→0. The projection changes f,h by O(ℓ) uniformly
and thus changes the slope expression by O(Sℓ)=o(1).
The remainder also tends uniformly to zero. Write

    q_± = lim (−Q_±/S) b²/4 > 0

at these crossings. Thus each squared scaled profile
P₀² in the + or − arrival contributes **negatively**
to (4), with coefficient q_+ or q_− and integral
measured in length units ℓ. These approximations are
uniform for the stated trial boxes. Indeed the original
wave has the C¹ limit of 299 and the two coefficients
converge uniformly there. The total integrals of the
squared profiles in those length units stay bounded.

**Bounded z.** Each cluster, including both arrivals,
fits within O(ℓ) of its center. Distinct clusters are
disjoint and so are the launch supports. For each
arrival the portions from the right of one center
and the left of the next make up exactly one whole
copy, since they are translates. Let I>0 be the limit
of the integral of P₀² for one such copy. This limit
exists with our choices. For z with positive finite
limit the compact profile can be fixed. At z→0 the
straight tails of 339 with smoothing over o(z) in
scaled units converge in square integral, and the
thin connecting segment has vanishing length.
Consequently (4) tends to

    a∞ d_i − (q₊+q₋) I.

Use a short interval of d_i about its positive root
for each i. This gives the required opposite signs.

### Widely separated peaks can still interfere

Now let z→∞. As in 339 take two identical compact
peak shapes with opposite signs per center. Let I>0
now be the squared integral of **one peak** in units
of ℓ. The main encounter at y_i combines both arrivals,
with total horizontal cost

    C = (q₊+q₋) I.

Each center also sends one copy to the left and one
to the right, at distance Δ. For T>T₀ the left copy
uses the + arrival from the positive peak at y_i−T,
and the right uses the − arrival from the negative
peak at y_i+T. Thus write

    w_L = q₊ I,      w_R = q₋ I,      w_L+w_R=C.

For T<T₀ exchange w_L,w_R. The squared terms keep
their signs even though the vertical shifts reverse.
Take a subsequence with

    z/S → λ in [0,∞].

This second scale compares the reflected displacement
with the spacing needed for a horizontal reset.

* At λ=∞ both reflected copies miss the entire cluster
  of centers. The real differences (4) tend to
  a∞ d_i−C.
* At λ=0 each reflected copy still misses its own
  main peak by many peak widths since z→∞. Each
  interval contains the right copy of its left center
  and the left copy of its right center. The limit
  is a∞ d_i−2C.

Again choose the d_i in short intervals about the
indicated positive roots. In both cases the original
launch supports are disjoint. The only extra risk of
overlap between centers, apart from an actual close
pair, would be a center distance within O(ℓ) of Δ.

### Finite positive λ

Let s_i be ordered positions with gaps d_i on the
scale Sℓ. We seek positions with **no distance equal
to λ**. Then also the launch supports are disjoint
for large n. A reflected copy is either wholly in a
given gap or wholly out of it. To make (4) tend to
zero it suffices to solve

    a∞ s_i = C i + w_R #{j : s_j<s_i−λ}
                  − w_L #{j : s_j>s_i+λ},      i=1,…,m.       (5)

Indeed subtract consecutive equations. Besides the
main cost C, the increase in the first count gives
the right-moving copies inside the gap. The decrease
in the last count gives the left-moving copies there.
Possible coincidences between two reflected copies
using **different** arrivals do not alter the sum
of squares in (1). Within either arrival disjoint
support follows from disjointness at launch.

Here is a way to solve these equations even if the
two weights differ. Put

    ρ(s) = exp(s log(w_L/w_R)/λ).

On a large closed box in m coordinates maximize

    Σ_i ∫₀^{s_i} ρ(v)(Ci−a∞ v) dv
      + w_R Σ_{i<j} [∫_{min(s_i,s_j)+λ}^{max(s_i,s_j)} ρ(v) dv]₊,

with the positive part taken after integration.
The second sum is symmetric in all positions.
Maxima have s_i nondecreasing by exchange, since
swapping an inverted pair increases the first sum.

In each coordinate the one-sided derivatives divided
by ρ(s_i) are Ci−a∞ s_i plus at most m−1 terms of
size bounded by C. In fact a point farther than λ
to the left contributes w_R. One farther than λ to
the right contributes −w_L because
w_R ρ(s_i+λ)=w_L ρ(s_i). Take a box [−D,D]^m with
a∞D>2m C so no maximum lies on the boundary.
At a distance exactly λ a one-sided derivative jumps
**upwards** as the coordinate increases, by a positive
amount. Every other kink there also jumps upwards.
This rules out a maximum at any such point. Equal
positions cause no kink because λ>0. Thus a maximum
solves (5) by differentiation. Two equal positions
would have identical counts but different Ci, which
is impossible. This proves the required strict order
and avoidance.

Take a small closed interval around each resulting
gap d_i, varying them independently. Preserve the order
and all strict comparisons with λ. The reflected counts
remain constant, also with the actual z/S for large n.
The limiting expression in (4) at any trial gaps is
therefore a∞ times the change in its own gap from
the solution. This gives strict signs on opposite
faces as required.

### Excluding all additional crossings

Use the box argument for y₁ and the m−1 gaps in
each case, obtaining m distinct candidates with
strictly negative heights. Choose ε small enough that

    (1+ε) D_m(z) < (1+ε) m D_{m+1}(z)/(m+1) < D_{m+1}(z)

with the last inequality having a fixed relative gap.
The lower bound for m+1 candidates then forbids an
additional one, even a zero. Thus the winding is
−1−m. Taking the excess within any requested tolerance
contradicts a sequence of failures. This proves the
upper bound at odd ticks, including arbitrary relative
speeds in the inner limit.

## Checks before scoring

Use standard Python with integers and fractions in
`loops.py` and independently in `check.py`. No inputs
or pilots. Retain each missed guess separately.
An unresolved interval or disagreement leaves the
affected comparison open.

### Can a reflected copy force an overlap?

For (5) set a∞=C=1 and try

    m=2,…,8,    w_R=1/4,1/2,3/4,    w_L=1−w_R,
    λ=j/2,      j=0,…,4m.

The weights are model values. Include λ=0 as the
limit from positive values in this large-z test.

Enumerate all possible strict solutions. For a proposed
pattern of pairs farther apart than λ, the counts in
(5) directly specify all positions. Keep the pattern
only where the positions are strictly ordered and all
comparisons agree strictly. This gives an open interval
of λ between the largest near distance and smallest
far distance, using zero or infinity when the respective
set is empty. Include λ=0 for the all-far pattern.
Require the union to cover all λ≥0 even **between**
the sampled values. A shared finite endpoint of two
open intervals alone leaves a gap.

In the driver enumerate nondecreasing counts of far
neighbors to the left, between zero and the number
of preceding centers. The far neighbors must be a
prefix. Recover counts to the right from these choices.
The checker instead uses suffixes of far neighbors to
the right. Verify each valid pattern by subtracting
consecutive equations and counting reflected points
in each gap directly.

In `spacings.csv` save m,w_R,λ, number of strict
solutions, number with all adjacent gaps equal, and
the greatest clearance from a reflected hit. Clearance
is the least absolute difference between any pair
distance and λ. Save the lexicographically first list
of gaps attaining that clearance, as integers in
quarter units joined by plus signs. Keep w_R,λ and
clearance as fractions. Require the three numerical
outputs before the list to be unchanged on exchanging
the weights. At λ≤1 require only the all-far solution
with every gap two. At λ≥2(m−1) require only the
all-near solution with every gap one.

Can we always use equal adjacent gaps? Predict this
is possible precisely in the union of three cases.

* λ<2, with gaps two.
* λ>m−1, with gaps one.
* m odd, w_R=1/2, 3(m−1)/4 < λ < 3(m+1)/4,
  with gaps 3/2.

Indeed at equal spacing let q be the smallest index
separation giving a far pair, or m if none. Then gap
i to i+1 in (5) equals

    1 + w_R 1_{i≥q} + w_L 1_{i≤m−q}.

Besides q=1,m this can be constant only when the two
indicator ranges are complementary and the two weights
equal. The three spacing tests follow.

Test a stronger guess separately in every row, that
one can always keep clearance at least 1/2. A failure
of equal spacing need not force a small clearance.

### Price of several loops

Use m=2,3,4,8 and z=1/16,1/4,1,25/16,2,4,8.
In `costs.csv` save m,z, then F(z), F(mz), D_m(z)
and D_m(z)/F(z) in millionths rounded to nearest,
with exact halves rounded up. Include a lower integer
numerator of the critical t for each of z,mz on a
grid of step 2⁻⁴². Require the two adjacent grid
points to strictly bracket the requested spacing in
each case. Use bisection in the driver and check both
endpoints independently in the checker. By monotonicity
of F these give bounds at the target spacings.

Search in [2⁻²⁴,64]. At the upper endpoint z(t)≤5/128.
At the lower endpoint J₀≥t^(−1/3)/√2 by integrating
only up to t^(2/3), giving z(t)>64. Check the strict
increase in z of the ratio, the bounds m and m²
and strict decrease of F. For each m predict

* at z=1/16 the ratio is below 1.2m,
* at z=25/16 it exceeds three quarters of m²,
* at z=8 it exceeds 99% of m².

In particular the second guess tests whether the
largest relative error for one loop in 339 also
marks nearly quadratic growth for several loops.

### Certify the integrals even for small t

The expansion in 339 only needs t≥1/2 there. Here
subdivide from the right at successive powers of two.
At stage k put u=2^(3k)t². While u<1/4 use the
segment [2^(−k−1),2^(−k)] and continue. At the first
u≥1/4 finish with the interval [0,2^(−k)]. Substitution
gives each contribution to J₀ as

    2^(k/2) ∫ₐ¹ 1/√(x³+u) dx

with a=1/2 or 0 respectively. Thus k≤16. Use the
binomial series for (1+v)^(−1/2) as in 339 with
the following two independent choices.

* Driver. Put b=(1+a³)/2 and h=(1−a³)/2.
  Expand at b+u, using v=(x³−b)/(b+u). Here
  |v|≤7/9, so through degree 320 the absolute tail
  before the prefactor √(2^k/(b+u)) is at most
  (9/2)(7/9)^321. Use moments
  B_j=∫ₐ¹ ((x³−b)/h)^j dx. Then B₀=1−a and

      (3j+1)B_j=1−a(−1)^j−3j(b/h)B_{j−1}.

* Checker. Expand at 1+u with v=−(1−x³)/(1+u).
  Since |v|≤7/8 use degree 512 with absolute tail
  8(7/8)^513 before the prefactor √(2^k/(1+u)).
  For moments H_j=∫ₐ¹ (1−x³)^j dx use H₀=1−a and

      (3j+1)H_j=3j H_{j−1}−a(1−a³)^j.

Both recurrences follow by integrating the derivative
of x times the indicated power. Recover J₃ by

    (5/2)J₃ + t²J₀ = √(1+t²)

as proved in 339. Allow outward rounding to a binary
grid with at least 144 fractional bits and integer
square root bounds. At each tested t require positive
J₀,J₃ with enclosure widths below 10⁻¹⁵ and F with
width below 10⁻¹². Check all saved fields and row
counts in both implementations.

The numerical cases do not establish the claims
about the wave. In particular they test rational
model weights at reflected encounters. The proof
must also cover unequal irrational weights, all
relative spacings and an unbounded choice of fixed m.
