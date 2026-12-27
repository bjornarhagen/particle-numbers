# 618 · A right angle after a longer wait

**The direction that grows changes.**
In [615](../615-tuning/) an initially
small difference between two sites
eventually returned mostly to those
sites. After one more cancellation,
the returning motion moves the first
two together against the third.
These directions are perpendicular.

The cause is a term that favors
particular orientations of the three
sites. The first three terms in the
slow Hamiltonian have continuous
rotation symmetry in the transverse
plane. The fourth has only discrete
rotation symmetry there. The outgoing
direction can still be adjusted by
changing the launch at order a⁵ in
the physical fields or velocities.

## Precise claim

Use the same uniform triangle as
615, with k=−1/2 and y=1+a q.
Primes denote physical time T
derivatives. Write

    q = m (1,1,1) + r (1,−1,0) + p (1,1,−2),
    z = (m−i m′/2) exp(−2iT),
    W = (r−i r′) exp(−iT),
    P = (p−i p′) exp(−iT).

For fixed real d,c launch

    b* = 292727/1105920,
    m = −5a/32 + b* a³ + d a⁴,
    r=1,    p=m′=r′=0,    p′=c a⁴.

Put τ=aT and define

    γ=√6/4,    B=7/45,    D₀=−4B/(5γ),
    C=γd,      D=D₀−c/2,  R=√(C²+3D²).

**Theorem.** For R>0 set
τ₀=log(2/(a⁴ R))/γ. As a tends
to zero from above, at τ=τ₀+s
uniformly on bounded intervals of s,

    z → −i tanh(γs)/√6,
    (W,P) → i(C,D) sech(γs)/R.

Among whole laps T=2πj starting
at τ≥1/2, the first sign reversals
of the mean velocity m′ and the
third velocity q₃′ occur at

    τ₀ + o(1),
    τ₀ + asinh(−√6 D/R)/γ + o(1)

respectively. For d=c=0 the
second reversal is later by about
1.87 in slow time. At the first
reversal the limiting Im W is zero,
and Im P tends to −1/√3.

## Proof

Use the Hamiltonian, bracket and
successive changes of coordinates
in 615. Continue the normalization
one more step. At degree seven
again divide each nonresonant
coefficient by i times its frequency
and compose with the resulting
Hamiltonian flow for time a⁵.
After linear rotation and rescaling
time, this gives the slow Hamiltonian

    K = Z₃ + a Z₄ + a² Z₅ + a³ Z₆ + a⁴ Z₇,
    Z₃ = (3/2) Re[conjugate(z)(W²+3P²)].

The remainder in the vector field
is O(a⁵) uniformly on the bounded
region of motion, by the short
flow and energy bounds in 615.
Denote the corrected rotating state
by X. Its difference from the
physical rotating state is O(a).
Use z,W,P for its three coordinates
in this proof.

### Torque from the first term with a preferred orientation

Set A=Im(conjugate(W) P). Each Zⱼ
is even separately under W→−W and
P→−P. The permutations of the
sites and a half period give rotations
by multiples of 60 degrees in the
plane of W,√3 P. The same rotation
acts on real and imaginary parts.
Thus the first possible nonconstant
angular harmonic has frequency six,
as shown in 615. In the truncated
slow equation

    dA/dτ = a³ {A,Z₆} + a⁴ {A,Z₇}.

Both brackets vanish at P=0 for
any z,W. Indeed the Hamiltonian
flow of A has Ẇ=P/2, Ṗ=−W/6,
and the P derivative of each Zⱼ
vanishes at P=0. Only the derivative
in a P direction can change the
first bracket to linear order there.

The nonconstant angular part of Z₆
requires six transverse factors,
so it is independent of z. For
real W,P write W+i√3 P=ℓ exp(iθ).
Reflection in P excludes the sine
term, giving angular part B ℓ⁶ cos(6θ).
By exact rational calculation,

    Z₆(0,1,0) = −2983/12288,
    Z₆(0,0,1/√3) = −102089/184320,
    B = [Z₆(0,1,0)−Z₆(0,0,1/√3)]/2 = 7/45.

The [driver](turn.py) evaluates
the two resonant coefficients using
the successive flows in 615. As a
check it also rotates the first
axis by 60 degrees. The bracket
on the real plane is

    {A,Z₆} = (1/(2√3)) ∂θ Z₆
           = −√3 B ℓ⁶ sin(6θ).

The [checker](check.py) instead
uses the single Lie exponential
of 615 and obtains twice this torque
as a polynomial on the real plane,

    −36B W⁵P + 360B W³P³ − 324B WP⁵,

with the same B. These two exact
calculations use the respective
polynomial routines from 615.

### Why the lower orders decay

Start with d=c=0. Equate powers
in the truncated slow system with
the corrected launch to form

    Y₀ + a Y₁ + a² Y₂ + a³ Y₃ + a⁴ Y₄,
    Y₀=(i h,u,0),    u=sech(γτ),    h=tanh(γτ)/√6.

These are Taylor coefficients at
fixed slow time. Write poly for
a bound by some fixed polynomial
in 1+τ. Through third order the
coefficients are those of 615.
There Y₁,Y₂ have mean components
bounded by poly and transverse
components bounded by poly times u.
In particular the P component of
Y₁ is real and equals u/6.

We need the stronger decay of the
tuned third order term. In

    Y₃=(α₃,iβ₃,p₃)

with real entries α₃,β₃,p₃ the
615 bounds give α₃=O(poly) and
p₃=O(poly u). The truncated
Hamiltonian commutes with
I=6|z|²+|W|²+3|P|². Hence

    F = K + a I²/16 + 17 a³ I³/2304

is conserved. By the energy and
action calculation of 615 its
third order coefficient is

    Λ + 3b*/2 = 0,   Λ=−292727/737280.

Through order three each term of F
has at least two transverse factors,
because the pure mean parts cancel.
Its third order coefficient at any
slow time therefore satisfies

    0 = (3/2)(α₃ u² + 2h u β₃) + O(poly u²).

The displayed terms come from the
first variation of Z₃. All others
use only Y₀,Y₁,Y₂. As h stays
bounded away from zero for τ≥1,
β₃=O(poly u) too.

### Growth at fourth order

The time reversal and swap argument
of 615 still applies. The launch
at −a is the image of that at a by

    S(z,W,P) = (−conjugate(z),conjugate(W),−conjugate(P)).

The changes of coordinates preserve
this relation, and K at −a after
S equals −K at a. The even order
variation therefore has the form

    Y₄=(iη,ξ,iχ)

with real η,ξ,χ. The leading
linearization gives

    η̇ = u ξ/2 + O(poly),
    ξ̇ = −1.5 u η − 1.5 h ξ + O(poly u),

where dots denote slow time. The
second source carries u because
every transverse equation contains
a transverse factor, and all lower
orders now decay there. The
unforced derivative of 3η²+ξ²
is −3h ξ². Bounding the forced
norm by integration gives polynomial
growth at most. Then integrating
the equation for ξ/u using
u̇=−1.5 h u gives ξ=O(poly u).

For χ use the torque. At Y₀ the
degree-seven bracket vanishes.
Only the P variation u/6 enters
the first derivative of the
degree-six bracket. It changes θ
at rate √3/6 with respect to a.
Consequently

    [a⁴] dA/dτ = −3B u⁶,
    [a⁴] A = u χ + O(poly u²).

The initial A is zero by reality
of the corrected launch. Integrate
using ∫₀^∞ u⁶ dτ=8/(15γ), obtained
by substituting tanh(γτ). Since
u exp(γτ)→2, this gives

    exp(−γτ) χ → −4B/(5γ) = D₀.

For general d,c only Y₄ changes
at these orders. The added initial
term (d,0,−ic) is unchanged at
order four by the near-identity
coordinate correction. Under the
leading linearization it evolves
as (α,iβ,−ic/u) with α,β real.
Conservation of the first variation
of Z₃ gives

    α u² + 2h u β = d.

The propagator bound from 615 is
K₁ exp(γ(τ−r)) from r to τ.
Thus β=O(exp(γτ)), and α̇=−uβ/2
gives α=O(1+τ). We conclude that

    exp(−γτ) Y₄ → (0,iC,iD).

### Matching at the longer time

Set ρ=a⁴ exp(γτ) and M=1+log(1/a).
While ρ≤δ for a small fixed δ,
1+τ=O(M). Let e be the error in
X after the five terms through Y₄.
It starts at O(a⁵). Subtract the
leading linearization along Y₀.
The remaining source in its equation
is bounded by a constant times

    a⁵ Mᵏ + a Mᵏ ρ + ρ²
      + (a Mᵏ + ρ) |e| + |e|²

for some fixed k. Terms through
order four cancel. Remaining terms
with no Y₄ are polynomially bounded
times a⁵, including the normal form
remainder. Each a⁴ Y₄ costs O(ρ).
A single such factor must occur
with another perturbation.

Assume |e|≤ρ up to a first possible
exit. Integrating against the
propagator bound and dividing by ρ
gives

    |e|/ρ ≤ K₂ (a M^(k+1) + ρ).

Here ∫₀^τ ρ(r)dr≤ρ(τ)/γ. First
choosing δ and then a small
improves the assumed bound.
For R>0 at τ=τ₀−L with fixed
large L this yields

    X = (i/√6,0,0) + (0,2iC/R,2iD/R) exp(−γL)
          + O(exp(−2γL)) + o(1).

The O bound is uniform in L. The
last term tends to zero at fixed L.
This agrees to the stated order
with the negative-time end of the
outgoing solution in the theorem.
On each fixed interval −L≤s≤S the
perturbations vanish as a→0. The
outgoing propagator bound
K_S exp(γ(s−r)) from [613](../613-escape/)
applies since the approach to the
same saddle is exponential. As
in 615 a first-exit estimate for
the quadratic error then amplifies
the initial O(exp(−2γL)) discrepancy
to at most O_S(exp(−γL)). Letting
L grow proves the limit.

At whole laps m′=−2 Im z and
q₃′=2 Im(P−z) in physical rotating
coordinates. The incoming estimates
keep these negative from τ=1/2
through τ₀−L for large fixed L.
The limiting outgoing zeros are
simple, and the lap mesh 2πa tends
to zero. This proves the timing
claims.

## Full dynamics and attempts to break the prediction

For a=1/(4πN) we sampled whole
laps from τ=.5 through 60. The
[plan](PLAN.md) fixes all cases
and thresholds in advance. For
d=c=0 the [results](tests.csv) are

| N | Predicted mean time | Measured mean time | Third time | Im W | Im P |
|---:|---:|---:|---:|---:|---:|
| 2 | 23.8972 | 23.8797 | 25.8138 | −.1256 | −.5648 |
| 4 | 28.4249 | 28.4207 | 30.3123 | −.0640 | −.5737 |
| 8 | 32.9525 | 32.9515 | 34.8293 | −.0322 | −.5763 |
| 16 | 37.4801 | 37.4799 | 39.3535 | −.0161 | −.5771 |
| 32 | 42.0077 | 42.0077 | 43.8800 | −.0081 | −.5773 |

W and P columns report imaginary
parts at the measured mean crossing.
The error column in each file gives
the maximum absolute difference
across the three complex amplitudes
at the **predicted** time. We used
linear interpolation. The six
columns after N and code are in
units of 10⁻⁷. Code 0 above has no
added offsets. In the other tests

* c=4D₀ with d=0 reversed the
  direction of Im P. At N=32 the
  third site crossed before the
  mean at 40.136.
* d=√3 D₀/γ with c=0 aimed halfway
  between the two negative axes
  in the W,√3 P plane. At N=32
  Im W and Im P were −.710 and
  −.407, approaching −1/√2 and
  −1/√6.

All three main cases at N=16 had
mean timing errors below .015 and
amplitude errors below .024.

### Two precision limits

The [controls](controls.csv) first
set d=0 and c=2D₀, which makes R=0.
The theorem gives no prediction.
We store −1 before scaling in the
prediction and error columns.
**The return still occurred** in
all five runs. Mean times were
27.087, 32.758, 38.420, 44.080
and 49.739. The last increments
are close to 5 log(2)/γ ≈ 5.66,
and Im W reached −.9998 at N=32.
These data suggest a fifth order
term along the earlier direction.
We have no proof of that term here.

The other controls perturb the
physical mean by ±2⁻⁴⁷. This
changes d with N and falls outside
the fixed-parameter limit. The
prediction columns simply use the
effective d at each N. At N=16
the two Im W readings were −.0202
and −.0121. At N=32 they were
−.1367 and +.1210. Fixed absolute
launch precision can thus become
important even while relative
energy drift stays small.

## Verification and scope

Run `python3 turn.py` and
`python3 check.py --details` with
NumPy and the adjacent 615 folder.
The driver integrates the full
real equations with sine kernels
on each lap. It removes the force
at leading order on the free orbit
from quadrature and adds back its
analytical integral. Increasing the
Legendre node count from 44 to 54
changed the reported quantities
by less than 2.7 × 10⁻⁷ in the
tests and 4 × 10⁻⁵ in the controls.
The independent half-lap Chebyshev
integration uses the original site
forces and rotating amplitudes.
The largest gap was .000235 in
the R=0 control at N=32. Relative
energy drifts were below 2.6 × 10⁻¹⁴.
These checks do not certify individual
last digits or guarantee numerical
accuracy for smaller amplitudes.

The question arose from the missing
direction at R=0 in 615. Could a
delayed response recover it?
The transfer needs no switching or
drive after preparation. We supply
the initial tuning and the sampling
clock. The result concerns a spatially
uniform three-site system. A delayed
sign reversal alone does not imply
stable memory or error correction.
For other work on this frequency
ratio see the [swinging spring](https://arxiv.org/abs/nlin/0303038)
and its [integrable approximation](https://arxiv.org/abs/nlin/0212048).
The torque and precision estimates
above are for this triangle.
