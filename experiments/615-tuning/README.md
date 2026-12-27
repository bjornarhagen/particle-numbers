# 615 · Cancel one growing term and the next two orders matter

**The tuned launch waits three times
as long to leading order.** In the
normalized motion the first growing
component is now cubic in the launch
scale a. Its linear contribution
cancels by design. A symmetry of the
averaged equations then suppresses
the quadratic contribution. A physical
launch change of order a⁴ can reverse
the direction of the growing component.

This explains the unexpected delays
in [613](../613-escape/). At N=64
the earlier experiment ended before
the mean reversed. The predicted
reversal was at slow time 36.87703,
and the longer calculation gave
36.87702. The proof below uses a
finite exact polynomial calculation
and an asymptotic estimate. The
time integrations are separate
numerical tests.

## Precise claim

Use the same spatially uniform
triangle as 613 at k=−1/2. Write
y=1+a q, with a positive, and

    q = m (1,1,1) + r (1,−1,0) + p (1,1,−2).

Let primes denote physical time T
derivatives. For fixed real b,c launch

    m = −5a/32 + a³ b,    r=1,    p=0,
    m′=r′=0,              p′=a³ c.

Thus the adjustments to the physical
fields and velocities are a⁴ b and
a⁴ c times the corresponding basis
vectors. Define the physical rotating
coordinates as in 613,

    z = (m−i m′/2) exp(−2iT),
    W = (r−i r′) exp(−iT),
    P = (p−i p′) exp(−iT).

Put τ=aT, γ=√6/4 and

    Λ = −292727/737280,
    C = γ(2Λ/3+b),   D = −c/2,
    R = √(C²+3D²).

**Theorem.** For R>0 let
τ₀=log(2/(a³ R))/γ. Uniformly for
s in any bounded interval, at
τ=τ₀+s as a tends to zero,

    z → −i tanh(γs)/√6,
    (W,P) → i(C,D) sech(γs)/R.

As in 613, among whole laps starting
at τ≥1/2 the first sampled mean
velocity reversal occurs at τ₀+o(1),
and the third velocity reverses at

    τ₀ + asinh(−√6 D/R)/γ + o(1).

The following argument does not
predict the next escape if R=0.

## A finite Hamiltonian calculation

Start in **unrotated** complex
coordinates, given by the same
formulas with both exponentials
omitted. Use the bracket of 613,

    {f,g} = Σⱼ (i/dⱼ) [
       ∂yⱼ f ∂conj(yⱼ) g − ∂conj(yⱼ) f ∂yⱼ g ],
    yⱼ = z,W,P,    dⱼ = 3,1,3.

The variables and their conjugates
are treated as independent in this
formula. The normalized Hamiltonian
of the full system is

    I = 6|z|² + |W|² + 3|P|²,
    E = I + a H + a² J,
    H = [Σ qⱼ³ + (Σ qⱼ)(Σ qⱼ²)]/2,
    J = [Σ qⱼ⁴ + (Σ qⱼ²)²]/8.

Use the real parts of z,W,P for
m,r,p. A monomial with powers n
in order z,z*,W,W*,P,P* has
frequency

    ω = 2(n₁−n₂) + n₃−n₄ + n₅−n₆

under the linear flow of I. Call
it resonant if ω=0. The following
procedure is a finite normal form,
a polynomial change to separate
the terms that survive fast rotation.

For j=1 through 4, let F be the
current coefficient at aʲ. Build
a real Hamiltonian G from its
nonresonant monomials by dividing
each coefficient by iω. Replace E
by its composition with the time-aʲ
Hamiltonian flow of G. On functions
this is the expansion

    E ↦ Σ[r≥0] a^(jr) L_G^r E / r!,
    L_G f = {f,G}.

Truncate after a⁴. Since {I,G}
cancels exactly the unwanted terms,
the result in corrected coordinates
has form

    I + a Z₃ + a² Z₄ + a³ Z₅ + a⁴ Z₆ + O(a⁵).

Each Zⱼ has degree j and consists
only of resonant monomials. The
procedure is justified locally on
any fixed bounded ball for sufficiently
small a. The polynomial Hamiltonian
flows exist for the short times used,
preserve the constant bracket and
have uniformly bounded Taylor
remainders with their first spatial
derivatives. The original energy
bound of 613 keeps the trajectories
in a fixed ball. All rotations are
bounded linear maps.

After removing the linear rotation
and passing to slow time, write X
for the corrected rotating state.
Its equation has Hamiltonian part

    K = Z₃ + a Z₄ + a² Z₅ + a³ Z₆,
    Z₃ = (3/2) Re[conjugate(z)(W²+3P²)]

and a uniformly bounded O(a⁴)
remainder in the vector field.
We use the Hamiltonian part to
compute variations. The matching
estimate below includes the omitted
terms. The physical rotating state
differs from X by O(a).

### Energy at equal action

Each Zⱼ commutes with I, so the
truncated evolution conserves both
K and I. At W=P=0 the resonant
polynomials depend only on I and
odd degrees vanish. The exact
calculation gives

    E_mean(I) = I − a² I²/16 − 17 a⁴ I³/2304

through fourth order. The pure
mean line is preserved by the
transformations, by permutation
symmetry. At the launch with b=c=0
the nonzero coefficients through
order four are

| Quantity | 1 | a² | a⁴ |
|---|---:|---:|---:|
| Physical E | 1 | −21/512 | 825/16384 |
| Corrected I | 1 | 11/512 | 14053/30720 |

The [driver](tuning.py) obtains the
second row by applying the inverse
changes to the function I in reverse
order, then evaluating at the specified
physical launch. Thus E−E_mean(I)
has first nonzero term a⁴ Λ. The
[checker](check.py) instead builds
one generating polynomial with terms
of degrees three through six by the
same frequency cancellation, expanding
its single Lie exponential at each
stage. It forms the excess in the
new variables and composes that
function with the inverse flow.
These are finite calculations with
exact fractions. The factors i in
the bracket and generator cancel.

Equivalently the conserved quantity
for the truncated slow flow is

    F = Z₃ + a (Z₄+I²/16) + a² Z₅
        + a³ (Z₆+17 I³/2304).

Its launch value is
a³(Λ+3b/2)+O(a⁴). Indeed the
additional physical change at
order three is (b,0,−ic), unchanged
at that order by the coordinate
correction. At (0,1,0) the first
differential of Z₃ evaluates this
change as 3b/2.

## Which instabilities can grow?

The two transverse directions are
interchangeable only in a limited
sense. The distinction is crucial.

* Permutations of the three sites
  act by reflections and rotations
  through 120 degrees on the plane
  of transverse coordinates W,√3 P.
  The same real matrices act on
  their real and imaginary parts.
  The normalization commutes with
  these permutations since the
  original Hamiltonian and the
  frequency projection do.
* Resonant terms are also unchanged
  when W,P are both negated by half
  a linear period. In particular
  each Zⱼ is even in P and in W
  separately, by also swapping the
  first two sites. Every term of
  F contains at least two transverse
  factors after the pure mean part
  is subtracted.
* Combining the 120 degree rotation
  with negation gives a 60 degree
  rotation. For fixed z,W,P the
  dependence of Zⱼ on rotation angle
  is a trigonometric polynomial of
  degree at most j. For j<6 all
  nonconstant harmonics are therefore
  excluded. Thus **continuous**
  transverse rotation symmetry holds
  through Z₅. At degree six this
  argument no longer suffices.

The associated angular momentum
A=Im(conjugate(W) P) commutes with
Z₃,Z₄,Z₅. Indeed its Hamiltonian
flow rotates (W,√3 P) with a constant
angular speed. The checker also
verifies these three zero brackets
coefficient by coefficient.

### Parity of the variations

Write the first terms for the
corrected motion as

    Y₀ + a Y₁ + a² Y₂ + a³ Y₃,
    Y₀=(i h,u,0),
    h=tanh(γτ)/√6,     u=sech(γτ).

Define Yⱼ by equating powers in
the slow equation with the corrected
initial data. For fixed time these
are Taylor coefficients of the
truncated flow. The error at growing
times is treated separately.

Take c=0 for now. Complex conjugation
is time reversal. In the normalization
each real Hamiltonian coefficient
is even under conjugation and the
divisor iω makes its generator odd.
The anti-symplectic reversal therefore
commutes with the coordinate change.
In particular corrected launch data
are real and the initial A vanishes.
The changes also commute with the
combined negation of all coordinates
and a, by homogeneity of each term.

Combine these two symmetries with
the first-site swap to use

    S(z,W,P) = (−conjugate(z), conjugate(W), −conjugate(P)).

The corrected launch at −a equals
S applied to that at a. Since
K_{−a}(S X)=−K_a(X) and S is
anti-symplectic, the truncated slow
equations have this symmetry at the
**same** slow time. Consequently
the variations have forms

    Y₁=(α, iβ, p₁),
    Y₂=(iη, ξ, iχ),
    Y₃=(α₃, iβ₃, p₃)

with all coefficients on the right
real. The sign change of a here is
only an algebraic identity in the
truncated equations.

### Growth estimates

Below, a polynomial bound means
O((1+τ)ᵈ) for some fixed exponent.
Forcing and all linearizations refer
to the corrected slow equations.
The leading linearization along Y₀
has propagator bounded by
K₁ exp(γ(τ−r)) from r to τ, as in
613. At each order the unknown
variation enters by this same
linearization. The remaining source
is polynomial in bounded functions
of Y₀ and the lower variations.

For Y₁ the first change of coordinates
is exactly that of 613. The quartic
Hamiltonian also agrees, since the
resonant part after the first change
is the average of J+{H,G₃}/2 with
G₃ the cubic generator, evaluated
on the linear rotation. Terms with
the bracket of Z₃ and G₃ average to
zero. At μ=−5/32 the argument in
[613](../613-escape/) therefore gives

    α=O(1+τ),    β=O((1+τ)u),    p₁=u/6.

For Y₂, angular momentum A remains
zero through second order since
its derivative starts at a³ and
its initial value is zero. Thus

    u χ − β p₁ = 0.

In particular χ=β/6 decays. This
rules out imaginary growth in the
second transverse direction.

The remaining second order system is

    η̇ = u ξ/2 + f,
    ξ̇ = −1.5 u η − 1.5 h ξ + g,

with f polynomially bounded and g
bounded by a polynomial times u.
Indeed a transverse equation from
each Zⱼ contains at least one
transverse factor. Among Y₀ and
Y₁ each such factor carries u.
The unforced derivative of 3η²+ξ²
is −3h ξ². Hence both η and ξ are
polynomially bounded. Multiplying
the second equation by 1/u, using
u̇=−1.5 h u, now gives the stronger
bound of a polynomial times u for ξ.

At order three the general propagator
bound first gives Y₃=O(exp(γτ))
since all sources from lower orders
are polynomially bounded. Then α₃
is polynomially bounded too. Its
derivative is −uβ₃/2 plus a lower
order source. And p₃ satisfies a
stable equation

    ṗ₃ = −1.5 h p₃ + O((1+τ)ᵈ u)

for some d, so is bounded by a
polynomial times u.

### The surviving term

Take the coefficient of a³ in F.
It is constant by conservation for
the truncated flow. All terms using
only Y₀,Y₁,Y₂ tend to zero. They
contain at least two decaying
transverse factors and polynomially
bounded mean factors. The only terms
involving Y₃ come from Z₃ and give

    (3/2) (α₃ u² + 2h u β₃).

The first term tends to zero. Since
h→1/√6 and u exp(γτ)→2, comparison
to the launch value gives

    exp(−γτ) β₃ → γ(2Λ/3+b) = C.

For general c, only Y₃ changes at
these orders. Its added initial
term (0,0,−ic) propagates by the
leading linearization into (0,0,−ic/u).
Hence exp(−γτ) Y₃→(0,iC,iD).

## Controlling the longer wait

It remains to justify use of these
coefficients at times growing like
log(1/a). Set ρ(τ)=a³ exp(γτ) and
work while ρ≤δ for a small constant
δ. Put M=1+log(1/a). On this
interval 1+τ=O(M). Let e be the
error in X after the four displayed
terms through Y₃. Initially e=O(a⁴).
After removing the linearization
at Y₀, the remainder in its equation
is bounded by a constant times

    a⁴ Mᵈ + a Mᵈ ρ + ρ²
       + (a Mᵈ + ρ) |e| + |e|²

for some fixed d. To see this,
terms with no growing factor left
after cancellation cost a⁴ times
a polynomial in M. A single growing
Y₃ factor costs ρ and must carry
another perturbation factor. Two
cost ρ². The vector field remainder
of the normal form itself is bounded
by O(a⁴) throughout the ball.

Assume |e|≤ρ up to a first possible
exit. Integrating against the bound
K₁ exp(γ(τ−r)) and dividing by ρ(τ)
gives

    |e|/ρ ≤ K₂ (a M^(d+1) + ρ).

Here the term a Mᵈ ρ costs another
time factor, and ∫₀^τ ρ(r) dr≤ρ(τ)/γ.
Choose δ small and then a small.
The estimate improves the assumed
bound, proving it throughout.

For fixed large L, τ=τ₀−L therefore
gives

    X = (i/√6,0,0) + (0,2iC/R,2iD/R) exp(−γL)
          + O(exp(−2γL)) + o(1).

The first remainder is uniform in
large L and the last term tends
to zero with a at fixed L. This
matches the negative-time end of
the outgoing solution in the claim.
The rest is the same matching
estimate as [613](../613-escape/).
On each fixed interval −L≤s≤S
the omitted O(a) terms vanish in
the limit. The linearization along
the outgoing solution has propagator
bound K_S exp(γ(s−r)) uniform toward
negative time. The initial discrepancy
O(exp(−2γL)) grows to at most
O_S(exp(−γL)), including the quadratic
error by a first-exit bound. Sending
L to infinity proves convergence.
Before τ₀−L the incoming bound keeps
the signs fixed after 1/2. In the
outgoing window the limiting zeros
are simple and the lap mesh tends
to zero, proving the timing claims.

## Full trajectories and launch precision

Use a=1/(4πN), with the original
coupling fixed. The [planned](PLAN.md)
lap sampling is unchanged from 613
except for extending the window
through τ=44. With b=c=0 the
[measured times](tests.csv) are

| N | Prediction | Mean | Third velocity |
|---:|---:|---:|---:|
| 8 | 26.6899 | 26.6890 | 26.7450 |
| 16 | 30.0856 | 30.0854 | 30.1135 |
| 32 | 33.4813 | 33.4813 | 33.4954 |
| 64 | 36.8770 | 36.8770 | 36.8841 |
| 128 | 40.2727 | 40.2727 | 40.2763 |

For both b=±1/2 the sign of Im W
near the mean crossing followed
the prediction, negative for −1/2
and positive for +1/2. At N=128
the [controls](controls.csv) with
c=−1/8 and +1/8 moved the third
velocity crossing to about 38.796
and 41.150 respectively. For all
unrounded N=128 trials the mean
timing error was below .002 and
the maximum amplitude discrepancy
at τ₀ below .004.

Rounding just the initial physical
mean displacement to the nearest
multiple of 2⁻⁴² changes the answer
visibly. At N=128 the effective
b was .61436 and Im W at the mean
crossing changed from about −1 to
about +1. A precision that suffices
at one amplitude may fail after
halving it. This rounding experiment
changes the actual preparation.
It is separate from integration
roundoff.

## Verification and context

Run `python3 tuning.py` and
`python3 check.py --details` with
NumPy. The rational normal form
calculation assumes exact Python
integer and fraction operations.
The rest uses floating point. The
driver integrates the physical
displacements with the linear sine
kernels on each lap. Increasing
the number of Gauss nodes from 38
to 46 changed the reported quantities
by at most .000144. The independent
Chebyshev calculation on half laps
in rotating coordinates differed by
at most .000010. All relative energy
drifts were below 2.6 × 10⁻¹⁴.
This supports the observed reversals
at the tested sizes. It does not
certify the last reported decimals
or show that fixed precision suffices
for arbitrarily small amplitudes.

The frequency ratio 1,1,2 also
occurs in the [resonant swinging
spring](https://arxiv.org/abs/nlin/0303038).
Its [integrable approximation](https://arxiv.org/abs/nlin/0212048)
gives another example of why phase
matters during transfer of oscillation
energy. The triangle studied here
has different forces. Its continuous
transverse symmetry in the argument
above applies only through specified
orders. The question arose from
the tuned runs of 613. We wanted
to test delayed observations.
