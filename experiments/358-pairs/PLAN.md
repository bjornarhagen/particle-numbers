# 358 · Two local movies can hide a permanent turn

Can two binary launch patterns look identical in
every pair of short movies, even with the distance
between the cameras chosen freely, and yet end
with different numbers of turns?

[89](../89-homometry/) compares finite arrangements.
[167](../167-power/) gives a pair of smooth waves
with identical initial power at each frequency,
and different permanent turns. We try to combine
both features and to test exactly what one extra
observation can buy. No pilots or input tables.
The continuum conclusions use the two smooth
certificates of [156](../156-persist/) and 167.

## Predictions and observation rules

Start the field at one and give it imaginary
velocity i w. Use the same continuous ring as 156,

    L=8π,    u_tt + u_t/2 = u_xx + (1−|u|²)u.

For each **N divisible by eight** divide the ring
into 3N equal blocks of width h=L/(3N). The
signals C,D below have half their blocks marked.
Use the same M pulses per mark in both, for
any positive integer M. They have the same
launch energy and the same velocity histogram.

* Predict identical ordered bit counts at every
  separation and identical initial frequency powers.
  More strongly, predict identical joint laws for
  **two local movies** at arbitrary separation.
  The second setting can depend on the first movie.
* Predict that for every N≥2¹²⁰ in this sequence C
  keeps zero turns and D keeps −1 turn from time
  **24 onward**, uniformly in M. This is a very
  large sufficient size. We give no lower bound
  on the actual size needed.
* Predict **three** short windows distinguish these
  same launches for N≥2²¹ in this sequence.
  With equal prior probabilities
  we give a single-round score above 50.28% using
  three ideal interval readings, and above 50.14%
  using just three point readings. These bounds
  are uniform in M. They use velocity at launch.

One round uses a common hidden origin drawn uniformly
on the ring. All positions are offsets from it. The
camera knows the two possible inputs in their given
orientations but does not know the origin. A movie
can contain the entire field and velocity on a
space-time region whose **launch footprint** fits
inside an interval of length h/2. The footprint is
the union of intervals [x−t,x+t] for observed (x,t),
with t≥0, taken around the ring. For example take
an interval of positive width h/4 through time h/8.
A fixed point can be watched through h/4. At launch
we allow exact observations on a whole interval of
length h/2, including a test of its supremum.

The camera may randomize independently of the
unknowns. Settings and decision rules are measurable.
The comparison of observation counts uses one common
origin per round. Different rounds on the same hidden
input draw fresh independent origins. We impose no
positive lower bound on h in units of the ring length
as N tends to infinity.

## Choose the shifts before rounding to bits

Use θ=x/4 in radians and write

    v_s(x)=2 sin θ + cos(2θ−s).

The smooth launch w=v₀ is protected at winding
zero from time 10. The launch w=v_{π/2} is
protected at −1 from time 13. At those times
their energies are below .897. These are the
[previous continuum results](../167-power/).
Translations are immaterial in this paragraph.

We want three shifted copies of a single density
to reproduce the first target. Reversing the three
shifts should then reproduce the second up to
translation. Pick the unique t in (1/2,1) with

    16t³=3(3−t²)²,      β=2 atan t,
    U_j=2+exp(i jβ),    α_j=arg U_j,      j=1,2.

The two sides cross by monotonicity. For c=cos β
and s=sin β a multiplication gives

    U₂ conj(U₁)² = 3(1+2c)² − 4i s(1−c).

Using c=(1−t²)/(1+t²), s=2t/(1+t²), the equation
makes the real and negative imaginary parts equal.
Thus 2α₂−4α₁=−π/2 modulo 2π. Also β<π/2, so
|U₁|>2 and |U₂|≥1. Define the occupancy density

    p(x)=1/2 + Re[ −2i exp(iθ)/conj(U₁)
                    + exp(2iθ)/conj(U₂) ] / 4.

The two amplitudes inside brackets have sum
strictly below 2. Hence 0<p<1. Its mean is 1/2.
Take the three physical shifts a=0,0,4β with
the first two counted separately. A Fourier
mode of p(x−a) gains the factor exp(−ija/4).
Consequently the two sums below are exact,

    Σ_a 4p(x−a) − 6 = v₀(x),
    Σ_a 4p(x+a) − 6 = v_{π/2}(x+8α₁).

For the second identity the coefficients inside
brackets are multiplied by U_j instead of conj(U_j).
The remaining relative angle on the second harmonic
is 2α₂−4α₁ after the translation on the first.

### Round the density once and reuse it

Group each three consecutive blocks into a cell
of width Δ=3h=L/N. Use cumulative rounding,

    P_j=(1/Δ)∫₀^{jΔ} p(x) dx,    b_j=⌊P_{j+1}⌋−⌊P_j⌋.

These are bits with N/2 ones and a periodic
extension. On the cyclic group of size 3N take

    B={3j : b_j=1},    A={0,1,d},
    C=A+B,             D=(−A)+B.

Choose d congruent to 2 modulo 3 nearest to 4β/h,
breaking any tie toward the larger integer.
Thus d=2+3⌊Nβ/(2π)−1/6⌋. The three shifts of B
are disjoint since they occupy three different
residue classes. Both masks have exactly 3N/2
marks. The actual physical shifts 0,h,dh differ
from 0,0,4β by at most Δ/2 each.

### Keep the pulse support away from the block ends

In each marked block use just its central half.
Tile that half with M equal slots. In each slot
let y go from 0 to 1, and put

    z=2 min(y,1−y),    φ=z³(10−15z+6z²).

Extend the pulse by zero elsewhere. For the
resulting array of pulses Φ set

    w=48Φ−6.

This is C² at all joins. By [160](../160-binary/)
or direct integration, the slot averages of φ
and φ² are 1/2 and 181/462. Half the blocks are
marked and half of each marked block is used.
The mean of w is zero. Its integral on a marked
block before subtracting 6 is 12h=4Δ, explaining
the factor 4 on p for each shift. Call the final
block means a_j, equal to +6 for a mark and
−6 for an empty block. Both launches have energy

    E(0)=4π·48² [(181/462)/4 − 1/64] < 2500.

All estimates are uniform in M. In particular
they require no bound on the slope of w.

## Why any two movies agree in law

For each integer lag the number of pairs of
marks is the multiplicity of that difference.
For C the difference counts are the cyclic
convolution of those of A and B. This follows
by unique representation of marked blocks as
sums. It also holds for D with −A, which has
the same difference counts as A. Mark totals
then fix the counts for every ordered pair
of bits, including zeros.

A launch interval of length h/2 centered inside
a block can meet the interior of only that block's
pulse support. At a block boundary it meets only
endpoints of possible supports, where both pulses
and their first two derivatives vanish. By finite
speed, a movie with footprint in this interval
is determined by the sub-block position of the
center and the bit of its block. This uses the
same [wave propagation argument](../138-refine/)
for any M, since the signals are C². Concretely,
for two solutions agreeing initially on a base,
the traveling-wave integral after multiplication
by exp(t/4) bounds their difference on the cone
by repeated integration against a bounded
Lipschitz coefficient. Iterating gives a factor
C^j t^(2j)/(2j)! tending to zero. Equality of
the field in the cone gives equality of velocity
there by continuity, including the edges.

Condition on the independent seed and the first
center's sub-block position. Its block index j
is still uniform. For either possible first bit
the first movie and second setting are fixed.
This fixes the second sub-block position and
the integer shift from j to the second block.
Thus the joint law is obtained from the ordered
pair counts, even when the shift depends on that
first bit. This proves equality including adaptive
decisions, even if the observer also learns the
first sub-block position. Independent repetition
of such pairs cannot help. Reusing the same origin
for further observations could.

In particular every pair of launch velocities
at any real separation has the same joint law.
The spatial autocorrelation agrees at every lag,
so all Fourier powers agree by integrating the
autocorrelation against each Fourier mode.

## Transfer the permanent counts

Let v denote the appropriate smooth velocity,
including the translation, and g=w−v. On every
arc I of the ring,

    |∫_I g| ≤ 42Δ.                                         (1)

Indeed start with B alone before subtracting
any constant. Its signal in a cell has integral
4Δ b_j. Compare this with 4p. On any consecutive
whole cells the discrepancy is at most 4Δ since
the rounding remainder lies in an interval of
length one. Each partial end cell adds at most
4Δ since both signals are nonnegative with
integral at most 4Δ per cell. Translating both
signals by the same amount keeps this 12Δ bound.
Replacing the rounded shift on 4p by the ideal
one adds at most 2Δ. This follows by subtracting
the two end intervals of length at most Δ/2,
using 0≤4p≤4. Sum over the three shifts.

The smallness in (1) controls the arrows even
though the new launch has much more energy. We
give an explicit estimate using [168](../168-scale/).
We compare **every** launch with velocity
i(v+λg), 0≤λ≤1, to the smooth one with velocity i v.
This allows us to transfer the winding using
continuous dependence along the entire path.
The energy bound 2500 holds throughout by convexity
and the regularity argument of 138 applies.

### Bound the arrows up to time 24

Write U for the smooth solution and u for one of
the interpolating solutions. We use |U|<9/2 at
all times by [167](../167-power/PLAN.md#a-boundary-between-eventual-outcomes).
Indeed smooth energy starts at 10π<32. Some point
always has radius below 2 by the potential cost.
Reaching 9/2 and returning would cost at least

    √2 ∫₂^{9/2} (r²−1) dr > 32

by pairing potential and gradient. Put α=1/4,

    Z = (iλ/2) exp(−αt) ∫_{x−t}^{x+t} g(y) dy,
    η = 21Δ < 528/N.

Since the mean of g is zero, full circuits in
the integral cancel. Thus |Z|≤η exp(−αt). It
has exactly the initial difference data, and
Z_tt+2αZ_t−Z_xx=−α² Z. Put e=u−U−Z, z=e_t+αe,
m=11/2 and

    Y²=mean( |z|²+|e_x|²+m²|e|² ).

While |u−U|≤.01 and η≤.01 all segments between
u, U+Z and U stay within radius 4.51. Write
f(v)=(1−|v|²)v. The derivative of f+(α²+m²)Id
has eigenvalues 1+α²+m² minus one or three times
the squared radius. Their absolute values are
at most 501/16 here. For f+α²Id the bound 61
suffices.

The [error inequality](../168-scale/PLAN.md#a-family-of-error-norms)
now gives Y′≤2.6Y+61η exp(−αt). Indeed

    z_t = e_xx − αz − m²e + f(u)−f(U+Z)+(α²+m²)e
                           + f(U+Z)−f(U)+α²Z.

Differentiate Y²/2 and integrate by parts. The
terms e_xx and −m²e cancel with the corresponding
derivative and field terms. The remaining error
growth coefficient is at most (501/16)/(2m)−α<2.6,
using 2m mean(|z||e|)≤Y². The forcing from Z
gives the last summand. Use the integrated bound
at Y=0, for instance by smoothing the norm first.

Since Y starts at zero and 61/(2.6+α)<22,

    Y≤22η exp(2.6t),    |e|≤√(1/m²+L/(2m)) Y < 2Y

with the last strict comparison for Y>0. The
pointwise bound follows from the two paths
between extrema of |e|², giving range at most
L times the product of RMS norms of e and e_x.
Consequently for N≥2¹²⁰ and 0≤t≤24,

    |u−U| ≤ 45η exp(62.4) < 45·528·2⁹¹/N < 1/16384.

Here log 2≥2/3+2/81 by integrating the geometric
series for 2/(1−s²) through 1/3. The strict
estimate closes the original .01 assumption by
continuity.

### Remove the energy of the fast motion

We use the [cancellation in 168](../168-scale/PLAN.md#a-cancellation-in-the-difference-of-physical-energies).
Return to integrals without normalization. Write
γ=1/2 and

    Q=∫ (u−U)·(u_t+U_t),    J=E(u)−E(U)+γQ/2,

using the two real components. Subtract the energy
laws, differentiate Q, and integrate the spatial
second derivatives by parts. Expanding the two
quartic potentials and force terms leaves

    J′+γJ=−(γ/4)∫ (|u|²−|U|²)|u−U|².

As J(0)≤2500, |u|+|U|≤10 and ϵ=1/16384, we get

    J(24) ≤ 2500/150000 + 10Lϵ³/4.

Indeed exp(12)>54³>150000 by summing the series
for exp(4) through degree ten. At the same time

    γ |Q|/2 ≤ ϵ √L (√5000+√64)/4 < 120ϵ.

Adding these bounds to .897 gives E(u)<.939 at
time 24, uniformly along the interpolation.
By the [radial barrier](../156-persist/PLAN.md#a-radial-barrier-on-the-shorter-ring)
every field in this continuous family avoids
zero then. Its winding must agree with the smooth
endpoint and cannot change at any later time.
In particular C settles with no turn and D with
one clockwise turn. [170](../170-settle/) also
gives convergence to a single fixed shape for
each. No trajectory of a rounded binary mask is
required in the proof.

## How one more observation exposes the difference

Take q=3N/8, an integer under the stated assumption.
For a uniform hidden origin and each of three
readings choose an independent offset r h,
r uniform among 0,…,q−1. Sample with replacement.
Let j be the block of the hidden origin.

* With a width h/2 launch window centered at that
  offset, report +1 if the supremum of w exceeds
  −6, and −1 otherwise. Almost surely this gives
  exactly a_{j+r}/6. Except at a block boundary
  the window intersects an open part of the
  middle half of its center's block, and no
  other active part. In any open subinterval
  of a marked middle half the pulse is positive
  somewhere, for every M.
* For the point version report +1 if w>−6 there
  and −1 otherwise. All three offsets have the
  same sub-block position. With probability 1/2
  this lies in the central half away from slot
  endpoints, and all three bits are recovered
  exactly. On the other half all three reports
  are −1.

Let X be the product of the three reports. Put

    A_j = (1/q) Σ_{r=0}^{q−1} a_{j+r},
    R = (1/(3N)) Σ_j A_j³.

The expected X with intervals is R/216 by
conditional independence of the offsets given
the origin. With points it is (R/216−1)/2.

The quantity A_j equals the integral average
of w on [jh,jh+π] since qh=π. By (1) it is
within 336/N of the corresponding average of
v. Thus the cubes differ by at most 36288/N
since both averages are within [−6,6]. Averaging
the smooth velocity over this interval multiplies
its first two amplitudes by sinc(π/8) and
sinc(π/4), with sinc x=sin(x)/x, and shifts the
argument to the interval midpoint. The mean
cube at all 3N starting positions is the full
ring mean since the cube has degree six, less
than 3N. Only the interaction of two copies
of the first harmonic with the second survives.
The mean cube is

    −3 sinc²(π/8) sinc(π/4) cos s.

Therefore

    R_D−R_C ≥ 192(√2−1)/π³ − 72576/N.                       (2)

This exceeds 5/2 already at N=2²¹ and above,
by √2>1.414 and π<22/7. Predict D for X=+1
and C for X=−1. The success probability with
fair labels is

    1/2 + (R_D−R_C)/864     with intervals,
    1/2 + (R_D−R_C)/1728    with points.

These exceed 50.28% and 50.14% respectively.
A repeat test may average X and compare to the
midpoint of its two known expectations. Since
its variance is at most one and the gaps have
uniform positive lower bounds, Chebyshev's
inequality gives arbitrarily high reliability
uniformly in M. The hidden origin must be drawn
afresh for each independent triple.

## Checks and challenges before scoring

Use standard Python integer and rational arithmetic.
No imported data. The previous certificates remain
external dependencies for the smooth trajectories
only. Test N=16,32,64,128,256,512,1024 in this order.

### The actual masks and observation laws

* In `masks.csv` keep N,d, the N bits b in increasing
  cell order and the two strings C,D in increasing
  block order, starting at zero. Check every cumulative
  floor, including the exact values 0 and N/2.
  In the driver sum over translated copies of B.
  The checker instead uses the unique inverse shift
  given by the block's residue modulo three.
* In `windows.csv` keep one row per N and lag i,
  in order from zero through 3N−1. Store N,i and
  the four common ordered bit counts 00,01,10,11
  at lag i. Check the counts agree for both masks,
  sum to 3N, and sum over ordinary lags to the
  products of the marginal counts. Also save the
  four counts for a second offset of i blocks after
  seeing bit one and 2i+1 blocks after seeing bit
  zero. This is one adaptive experiment, realizable
  with the launch intervals above. Require equality
  on every row. The marginal product check does
  not apply to this adaptive rule since the zero
  branch visits every odd lag twice. Use cyclic
  shifts of bit integers and bit counting in
  the driver, direct string indexing in the checker.
* In `bounds.csv` keep N, both R values and both
  exact decision probabilities as reduced fractions
  (denominator one may be implicit). Use sliding
  sums for the driver. Check by summing offsets
  from each start independently. At N≤64 also
  enumerate all ordered triples of offsets and all
  starting indices for the products of reports.
  Include both possible sub-block cases for point
  readings. Directly compare the scores and check
  that no fixed triple scores better than chance
  when we discard any one of its three bits and
  use an optimal rule on the remaining two.
* Check (1) as used in the cubic estimate by testing
  the implied individual R bounds of 36288/N and
  (2). The arc and continuum estimates themselves
  require review of the proof. Check the numerical
  margins for energy, radius, growth and detection,
  including √2, π, both elementary exponential
  estimates and the 2²¹ and 2¹²⁰ cutoffs. Record
  any failed comparisons or unresolved floors.
* As an adversarial control, move the first mark
  of C to the first empty block, using the original
  increasing order for each search. The total
  stays fixed. Predict that at every N at least
  one ordinary pair count now differs from D.
  Save the smallest such lag in the final column
  of `bounds.csv`, or −1 if none.

The following extra predictions test how soon
the difference becomes visible. At each N≥64
predict R_D>R_C. At each N≥256 predict the gap
already exceeds 5/2. The limiting proof requires
neither claim this early. Test strict inequalities
as written and preserve all misses. These small
masks have no forecast of their permanent turns.

### Verify the floors without numerical guesses

Enclose all elementary values by fractions with
outward rounding when limiting denominators. Use
at least 192 fractional bits for working precision.
Require strict interior comparisons for the chosen
nearest d and all interior cumulative floors. The
endpoints j=0,N use exact integration over zero
and a full period. Tighten bounds if needed. Do
not break an unresolved tie numerically.

* Driver. Obtain π/4 from
  4 atan(1/5)−atan(1/239). Bisect t on [1/2,1].
  Get β from π/2−2 atan((1−t)/(1+t)), and U₁,U₂
  from the rational sine and cosine in t. For
  exp(2πij/N) start from exp(iπ/2), use positive
  half-angle square roots for the basic step,
  and use products with repeated squaring. With
  z₁=−2i/conj(U₁), z₂=1/conj(U₂), compute

      P_j=j/2+N/(8π) Re Σ_{l=1,2}
                    z_l [exp(2πilj/N)−1]/(il).

* Checker. Use π/4=atan(1/2)+atan(1/3).
  Bisect c on [0,1] by the strictly decreasing
  left side and increasing right side in
  16(1−c²)(1−c)²=9(1+2c)⁴. Recover the positive
  sine from c. Check d by comparing c with
  cosines at the two neighboring midpoints
  2π(d±3/2)/(3N) in [0,π]. Compute sines and
  cosines by alternating series on a reduced
  quadrant. Accumulate the contributions of
  individual cells to P_j. Each l term in p
  averages on a cell to its midpoint value
  times sinc(lπ/N).

Use the first omitted term for alternating
tails once their sizes decrease. Use integer
square roots for bounds. The two π identities
follow by tangent addition with the indicated
angles in the first quadrant. Both paths must
verify every saved field, including all seven
rows in each of the two short tables and all
6096 rows of ordered counts. Any conflicting
calculations leave the affected test unresolved.
