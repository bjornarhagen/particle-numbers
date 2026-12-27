# 231 · Can a phase imprint reveal a hidden current?

Two opposite phase patterns should reveal the full initial
current on a thin atomic ring, even for a single traveling wave
whose unperturbed density is constant. This prediction uses
**time derivatives**. We predict a different result for images
on a clock. With free motion and ticks spaced π/P, a choice of
P patterns should determine the winding **modulo P**. Even
allowing arbitrary patterns at the ticks cannot do better on
the unrestricted class.

Use [201's](../201-movies/) angular coordinate θ, time
τ=ℏt/(2μR²) for mass μ and radius R, and mean density one.
Assume one smooth complex wave on the circle, identical
preparations, instantaneous imprints and exact density as a
function of angle in a common frame. Winding requires a wave
that never vanishes around the initial circle. Allow all integer
angular frequencies. These are model predictions.

[Kumar et al.](https://arxiv.org/abs/1509.04759) measured flow
in a ring condensate by following the precession of a standing
sound wave. In [a fermionic ring experiment](https://arxiv.org/abs/2204.06542)
the researchers imprinted circulation and used interferometry
to read it out. Our sinusoidal phase patterns have zero winding.
We ask what their effect on in-place density would reveal, with
no reference wave. We make no claim of experimental feasibility
or priority.

## Two opposite imprints

Multiply ψ by exp(±i sin θ) and evolve each preparation by

    i ψ̇ = −ψ″ + U(θ,τ,|ψ|²) ψ.

Dots denote time derivatives and primes angular derivatives.
Assume smooth solutions and a common real scalar U, which may
include a trap and a local density interaction. Use derivatives
immediately after the imprint. The initial density I=|ψ|²
is the same in both arms. Let J=Im(conj(ψ) ψ′), K=|ψ′|²
refer to the original wave. As in [204](../204-current/),
the probability flux is 2J. In either arm, using its own J,K,

    İ = −2J′,     J̇ = (I″/2 − 2K)′ − I U′,
    Ï = (4K − I″)″ + 2(I U′)′.

The first two follow by differentiating the products in I,J
and substituting the equation. U′ includes its dependence
on the density. With c=cos θ, the imprints change J to J±cI
and K to K±2cJ+c²I. Thus

    F = (İ₊ + İ₋)/2 = −2J′,
    D = Ï₊ − Ï₋ = 16(cJ)″.

The common force cancels exactly. It need only agree initially.
No small imprint or weak coupling approximation enters.

Write subscripts for complex Fourier coefficients in the
exp(i k θ) basis, and brackets for the angular mean. Recover

    J_k = i F_k/(2k)           for k≠0,
    J_0 = −D_1/8 − J_2,
    W   = ⟨J/I⟩.

In particular the mean current needs just two real projections,
−⟨cD⟩/8 − ⟨sin(2θ) F⟩/4. Rounding this mean can fail.
For a nonvanishing pure wave J/I is the phase derivative, so
integrating also recovers the wave up to one common phase.
Even D alone determines J. Its periodic double primitive
divided by 16 differs from cJ by a constant. Fix that constant
by setting the product to zero at π/2 and divide by c away
from its zeros. Continuity fixes the remaining two values.
This last division can be sensitive to errors.

If U differs by 8 cos θ between arms, the extra term in D
on a uniform plane wave is −16 cos θ. This imitates one
extra turn. In fact potentials ±4 cos θ give the same two
slopes and accelerations as a free wave one mode higher.
Also, in free evolution an equal incoherent mixture of modes
±1 has the same density, slopes and accelerations as mode zero
after any common smooth phase imprint. The averaged K differs
by a constant, which disappears on differentiation. The ratio
of total current to total density cannot certify purity.

## What survives at one finite delay?

Now set U=0. Write z=exp(iθ) and take an integer P≥2. Put
τ=π/P and δ=2π/P. Compare any two smooth nonvanishing waves.
The following data determine whether their ratio is a phase
factor with period δ.

1. Measure the initial density.
2. On separate preparations imprint exp(i l sin θ) for
   l=0,…,P−1 and measure the density at τ.

We predict equality of all those data **if and only if** the
ratio has modulus one and period δ.

To see sufficiency let T be free evolution through one tick.
On any angular mode m the extra phase from shifting by h=Pj is

    exp(−iτ(2mh+h²)) = exp(−iπPj²) = exp(−iπPj).

Hence T(bψ)(θ)=b(θ−π) Tψ(θ) for every δ-periodic multiplier
b by Fourier expansion. A unit multiplier preserves density,
commutes with every pointwise phase mask and keeps its period
under translation. Repeating the argument covers all ticks,
including further masks chosen from previous images. For any
finite list of rational multiples of π use the least common
multiple of their reduced denominators as P.

For necessity fix any angle x and write f_j for the imprinted
wave at x+jδ. Indices are cyclic modulo P. Define

    V_r = (1/P) Σ_j f_j exp(−i r j δ),
    C_r = exp(−i r² τ + iπr).

C has period P for both odd and even P. Thus the evolved wave
at x+π+jδ equals Σ_r C_r V_r exp(i r j δ). Indeed every
input frequency congruent to r has that same multiplier,
including the shift by π. Denote the corresponding image
values by Y_j. Since C_{r+1} conj(C_r)=−exp(−iτ−i r δ),
the first discrete Fourier coefficient gives

    H_l = −exp(iτ) Σ_j Y_j exp(−i j δ)/P
        = Σ_r V_{r+1} conj(V_r) exp(−i r δ)
        = Σ_j f_j conj(f_{j+1}) exp(−i j δ)/P.

Let u_j be the wave before the imprint. We have P equations

    H_l = Σ_j X_j a_j^l,
    X_j = u_j conj(u_{j+1}) exp(−i j δ)/P,
    a_j = exp(i [sin(x+jδ) − sin(x+(j+1)δ)]).

The exponents before multiplication by i lie in [−2,2],
an interval shorter than 2π. They equal
−2 sin(δ/2) cos(x+(j+1/2)δ). For distinct j,k coincidence
requires 2x+(j+k+1)δ to be a multiple of 2π. This excludes
only finitely many x per lap. Even at P=2 the two exponents
are ±2 sin x and separate away from multiples of π. The
Vandermonde determinant is a product of nonzero differences
at all other x. Solve for every neighboring product there.
Continuity gives the products everywhere.

With the same initial density, the ratio of the two waves is
unit in modulus. Equality of the neighboring products forces
this ratio to repeat after δ, as claimed. Its winding is P
times its winding over one period. Conversely z^(nP) realizes
every such change. Thus W modulo P is determined exactly.
For P=1 the tick just translates the wave by π and every
winding change is possible. We make no minimality claim about
the number of masks.

The [208](../208-leak/) multiplier

    b_r(z^h) = (r−z^h)/(1−r z^h),         0<r<1

has winding h and period δ precisely when P divides h. Here
the period test follows by invertibility of the fractional
linear map. With |h|>6, multiplying A or B of 201 puts only
1−r² of the total mass outside the four original modes by the
disjoint copies in 208. At P=16 the masks should expose h=8
and still miss h=16, however faint. At P=7,8,16 together,
h=112 should remain invisible. The same example defeats any
uniform positive tolerance for finitely many angular bins at
arbitrary times under common free evolution and phase masks.
The waves stay at L² distance √(2−2r) by unitarity. Their
mean absolute density difference is at most twice this by
Cauchy–Schwarz. A bin occupying fraction s of the ring can
amplify that bound by at most 1/s.

Exact derivative data therefore cannot in general be replaced
by finite differences. A second difference also amplifies
image errors of size ε on the scale ε/(step size)². Exact
angular profiles in the clock test are needed to vary x.
We give no noise guarantee near a singular matrix or a zero
of the wave, and no clock theorem for interacting evolution.

## Tests fixed before scoring

Use two implementations in `kick.py` and `check.py`. Keep all
failures. A disagreement in an identity withdraws the affected
claim pending resolution. A numerical failure is a failure of
that implementation test. It cannot settle exact invertibility.

* In `response.csv` test planes m=−7,0,11, both real swaps
  (2,1),(1,2) on −1,1, and A=(6,3,2,1), B=(2,1,6,3) on
  −3,−1,1,3. Add C=z⁻⁶(3+(1+i)z²)(1−2z⁵), the nodal wave
  1−z and the equal mixture of ±1. Divide each pure vector by
  √N where N is its squared coefficient norm. Test U=0 and
  U=2 sin θ+2 cos 3θ+3N I, using N=1 for the mixture.
  Also test plane zero with mismatched U₊,U₋=±4 cos θ.
* Compute both density derivatives in each arm directly from
  H=−(∂θ±i cos θ)²+U acting on the original wave. The second
  derivative is 2(|Hψ|²−Re(conj(ψ) H²ψ)), since the time
  derivative of U is real. Compare independently with mode
  pairs in I,J,K and the force term. Use exact arithmetic.
  Check all frequencies of F,D and recovered J. Record the
  two coefficients F₂,D₁, true and inferred mean current and
  winding when defined. Predict windings m, −1,+1, −3,+1, −1
  respectively by the dominant term in each factor. Verify
  the phase slope by multiplying the factorwise logarithmic
  derivative by I. Reject winding at the node and for the
  mixture. Require the mixture to match plane zero through
  second order, and the mismatch to imitate free mode one.
* In `clocks.csv` take P=2,…,8 and 16. Check the phases over
  a full residue period, and the number of distinct nodes at
  x=π/(2P) and x=0 by exact angle comparisons. Predict full
  rank at the former and a collision at the latter. At the
  former x compute all P images of A,B,C and A times b_r(z^h)
  for r=1/2, h=8,16,56,112. Use the discrete propagation above
  and independently a quadratic phase sum in angle space.
  Require the forward identity for H_l within 10⁻¹¹ absolute
  error. For P≤8 recover every X_j to within 10⁻⁶ by solving
  the system and independently by polynomial interpolation.
  Record pass flags. P=16 tests the forward map only.
* Record the maximum absolute density differences from A over
  j and l for B and the four added factors, rounded to six
  decimal places. Predict differences below 10⁻¹¹ when P
  divides 4 for B, or h for each added factor, and above
  10⁻⁶ otherwise. Indeed B/A=b_{1/3}(−z⁴), so whenever the
  period fails a neighboring product differs at every x.
  As controls with l=0 only, require agreement of A,B at
  P=8 and of A with its h=8 modification at P=16.
