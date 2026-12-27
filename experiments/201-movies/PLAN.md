# 201 · Can just two pictures of a cold atomic ring tell us its winding?

[141](../141-atoms/) and [149](../149-views/) observed that the
angular waves exp(i m θ) and exp(−i m θ) have identical densities.
What if we wait and look again? Adding just a second angular mode
can still leave the winding invisible for all time. We predict
**three or more occupied modes suffice, with exactly two well-timed
density profiles**, however many modes are in the allowed band.

## What is an image here?

Use a free particle of mass μ on a uniform, very thin ring of
radius R. Equivalently, idealize the atoms as occupying one pure
orbital with negligible interactions, no external angular potential
and no transverse excitations. In units τ=ℏt/(2μR²) the angular
Schrödinger equation is iψ_τ=−ψ_θθ. Assume a known integer M≥1
and an unknown complex list c with modes −M,…,M. Then

    ψ(θ,τ) = Σ c_j exp(i j θ − i j² τ),
    I(θ,τ) = |ψ(θ,τ)|².

Normalize with Σ |c_j|²=1 for mean density one. A common positive
scale also works. We assume exact density profiles at times 0,Δ
with fixed angular coordinates. These could be estimated from
repeated identically prepared samples. A single detected atom does
not give an image. At least 4M+1 evenly spaced angular samples in
each image suffice here. No angular reference wave is added.

The [free rotor reconstruction of Mouritzen and Mølmer](https://arxiv.org/pdf/quant-ph/0511173#page=5)
describes the periodic model and recovers the off-diagonal density
matrix entries from observations over time. See also the [vortex
tomography proposal of Rigas et al.](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.78.060101).
We use the rank-one constraint of a pure state, a finite angular
band and a specified pair of times. We make no priority claim.

[Cold-atom ring traps](https://arxiv.org/abs/1102.2895) motivate
the geometry. [Measurements with a central reference disk](https://arxiv.org/abs/1406.4073)
instead infer circulation from interference upon expansion. Our
prediction concerns in-place density in the ideal free model.
It is neither an experimental observation nor a consequence of the
damped nonlinear wave equation in [156](../156-persist/). The
common quantity is the phase winding, defined only when the wave
is nonzero on the full ring.

## Exact prediction for two images

Let Δ be the dimensionless time between the two images. The images
determine every allowed pure state with at least three nonzero
coefficients, up to a constant phase, if and only if

    d h Δ is not a multiple of π
    for all positive integers d,h with d+h≤2M.             (1)

This will also be necessary and sufficient for **universal recovery
of the initial winding** on the nonvanishing part of this class.
There is no lower bound on how much of each mode is present.
Consequently there will be no uniform tolerance to measurement
error.

For irrational Δ/π the condition always holds. For rational Δ/π
write it in lowest terms as A/P. The condition is

    min over positive divisors b of P of (b+P/b) > 2M.     (2)

Indeed if P divides dh, put b=gcd(P,d). Then b≤d and P/b
divides h. The converse uses d=b,h=P/b directly.

For prime P the left side is P+1, but compositeness by itself
does not imply failure. The reason primes enter is a coincidence
of times and energy differences. No atomic preference for a prime
number of particles or slots is assumed.

## How to recover the coefficients

Write the complex Fourier coefficient of I at positive frequency
d, after removing its known factor exp(−i d²τ), as

    A_d(τ)= Σ_j c_{j+d} conjugate(c_j) exp(−2i j d τ).

The angular frequencies of I range from −2M to 2M. The sample
count above separates all those integers by the geometric series
identity for discrete Fourier sums.

Let k and k+T be the first and last occupied modes. Then T is the
largest d with A_d(0)≠0. Its only term is
C=c_{k+T} conjugate(c_k). The ratio A_T(Δ)/C gives exp(−2i k T Δ).
If two candidate positions for k gave that phase, their distance
h≤2M−T would violate (1) with d=T. So both endpoints are located.

Denote their products with the other coefficients by

    Q_j=c_{k+j} conjugate(c_k),    R_j=c_{k+T} conjugate(c_{k+j}).

Initially Q_T=R_0=C. Descend through d=T−1,…,1. Put h=T−d.
Between the extreme terms of A_d, every product has the form

    c_{k+j+d} conjugate(c_{k+j}) = Q_{j+d} R_j / C,    0<j<h.

These have already been recovered since j+d>d and T−j>d.
Subtract them with their phase factors from both readings. Remove
the common factor exp(−2i k d Δ) from the second remainder. The
two remaining measurements are

    Q_d + R_h,     Q_d + exp(−2i h d Δ) R_h.

Equation (1) makes this system invertible. This step still works
for zero coefficients and d=h. No division by an interior product
is needed during the descent.

Choose any j strictly inside with Q_j≠0. It exists by hypothesis.
Since Q_j R_j/C=|c_{k+j}|², obtain |c_k|²=|Q_j|²/|c_{k+j}|².
Take c_k real and positive, then divide every Q_j by it. This
recovers even the values of intermediate zero coefficients.
The full wave is now specified up to one constant phase.

## When the clock hides a turn

Suppose (1) fails at d,h. With z=exp(iθ), consider

    X(z)=z^(−M)(2+z^d)(3+z^h),
    Y(z)=z^(−M)(2+z^d)(1+3z^h).

Modes stay within the band. If d=h there are three occupied modes,
otherwise four. The squared norms are equal, N=62 for d=h and
N=50 otherwise. Divide by √N. Neither field initially vanishes.
The first bracket has winding zero. The last bracket has winding
zero for X and h for Y, by continuously shrinking its smaller
term to zero. Thus initial windings are −M and h−M.

For the two densities only the coefficients at ±d can differ.
Indeed expanding the four terms before merging possible coincident
modes, every product crossing between factors 3 and 1 has the
same weight in both lists. Only pairs at distance d within each
copy of (2+z^d) contribute a changed weight apart from the constant
terms which cancel in total. Hence

    ΔA_d(τ) = (16/N) exp(2i M d τ) [1−exp(−2i d h τ)].
    max over θ |I_X(θ,τ)−I_Y(θ,τ)| = (64/N) |sin(d h τ)|.

At every integer multiple of Δ the two images agree. Sampling
the entire uniform clock cannot restore the lost winding. This
also gives a single-frame failure on the full class for every M.

For M=3 take d=2,h=4. The modes −3,−1,1,3 have coefficients

    (6,3,2,1)/√50     and     (2,1,6,3)/√50.

We predict windings −3 and +1, identical profiles at every jπ/8,
and peak absolute density difference 1.28 |sin(8τ)| at any time.
Every jπ/7 for 1≤j≤6 separates them. At M=3 condition (2) holds
at P=7 and 10, fails at 8 and 9. Losing one frame so the delay
changes from π/10 to 2π/10 should break the universal guarantee.
A delay 3π/10 should work again. The spacing controls the answer.

## Limits even with perfect timing

* Any single angular mode gives uniform density. For two occupied
  modes −1 and 1 use (2,1)/√5 versus (1,2)/√5. Exchanging
  magnitudes leaves every image unchanged while reversing winding.
  A mixture diagonal in the angular momentum basis also gives
  uniform density for any list of probabilities. The descent
  uses a single pure state.
* Let 0<ε<1. Use three modes −1,0,1 with coefficients (ε,2,1)
  and (ε,1,2), both divided by √(5+ε²). The largest coefficient
  dominates the sum of the others, so the windings are 0 and 1
  throughout evolution. Yet their peak absolute density difference
  over *all* angles and times is just 4ε/(5+ε²). The terms with
  ε are the only changes to the two-mode intensity, and the bound
  is attained at θ=π,τ=0. Even an entire continuous movie thus
  has no uniform positive error tolerance over this class.
* The 2×2 inverse at one step of the descent has maximum absolute
  row sum 1/|sin(dhΔ)|. At a successful rational delay Aπ/P this
  is at most 1/sin(π/P), since dhA has a nonzero residue modulo P.
  This says nothing about error accumulated across steps or small
  values of C.

## Exact tests

1. In `clocks.csv` take M=1,…,24, denominators from 1 to 2M+4
   and spacings Δ=Aπ/P for A=1,2,3, reducing each fraction. Add
   M=68,69 with P=137 and the same spacings. Expect success only
   at 68 for that denominator. Compare (2) with the direct count
   of failing *ordered* d,h in (1), checking the minimum
   residue distance to zero after folding at half the denominator.
   Include zero if any pair fails.
2. In `aliases.csv` test the first failing (d,h) in lexicographic
   order for every failed clock. Check all such pairs at M≤6.
   Compare the exact density coefficients at all angular and
   temporal frequencies. The two unnormalized squared fields
   should differ only at ±d with the two weights above, and give
   equal data on every sampled frame. Include the 7 versus 8
   example separately in `controls.csv` at all jπ/P, 0≤j<P,
   using the folded residue for the sine, with a peak test at
   π/16. Record both successful and failed timings at M=3,P=10.
3. Test reconstruction for every support of size at least three
   at (M,A,P)=(1,1,3),(2,1,5),(3,1,7),(4,1,11) plus (3,1,10)
   and (3,3,10). For each nonzero mode j give it coefficient

       1+((j+M) mod 3) + i (((j+M)² mod 5)−2)

   with the same unnormalized scale across both images. Use
   exact arithmetic for the angular Fourier coefficients. Compare
   recovered support, endpoint and interior products and magnitudes
   to the known truth in every case. Record totals, including
   failed recoveries, in `controls.csv`. Verify also that the
   angular frequency residues from −2M through 2M stay distinct
   with 4M+1 samples, and collide at 4M. We make no lower bound
   claim on samples used by a different method.
4. In that same file test one mode, two modes and the ε control
   at ε=2⁻ʲ, j=1,4,8,16,32,64 by direct products and exact rational
   bounds. The continuously shrinking peak should reach no positive
   floor. Include a mixed-state control with the uniform mixture
   of the three modes versus a single pure mode.

Use independent exact checks of the groupings, aliases and inverse
equations. A failed example or unresolved determinant withdraws the
affected claim. Verification of the pure-state formula does not
test interactions, transverse effects, unknown coherence, rotating
coordinates, finite exposure time, or how well an actual atomic gas
can be prepared or measured.
