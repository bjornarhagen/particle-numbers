# 282 · Can any second snapshot guarantee even the size of a turn?

Use the site intensities, evolution, phase convention and initial
polygon of [280](../280-snapshots/). Take n≥3, any twist φ and
any real time t. We predict **two regular states with at least
three occupied Fourier modes each** giving

* identical uniform initial site intensities,
* identical site intensities at t,
* different magnitudes of initial winding.

The pair can depend on the time. A deterministic rule choosing
t after seeing the first list still fails on that one uniform list.
The guarantee in [280](../280-snapshots/) would then give a sharp
count of three snapshots at nonresonant twists. The comparison
concerns an initial snapshot at time zero and exact distributions
on identical copies. We do not assume that Fourier powers are
observed or specified, that every Fourier coefficient is nonzero,
or that the two states have equal powers. No numerical bound on
the size of the ambiguity in probability space is proposed.

## The derivative and its blind frequencies

Use site indices and Fourier frequencies modulo n. Remove the
common phase exp(−2it) from propagation. Put

    θ=2π/n,    b_k=cos(θk+φ),    z_k=exp(2it b_k).

Propagation U multiplies each Fourier amplitude by z_k. Write
G_k(u) for the second readings at the initial sites

    x_j=exp(iθkj+iu_j)/√n,    u real with mean zero.

G_k(0) is always uniform. At a nonzero spatial harmonic h, by
[280](../280-snapshots/PLAN.md#how-many-turns-can-the-first-two-frames-still-hide),
the derivative on the phase coefficient û_h is multiplication by

    i [z_{k+h} conj(z_k) − z_k conj(z_{k−h})].

This vanishes exactly when

    z_{k+h} z_{k−h} = z_k²,
    λ_{h,k} = (4t/π) sin²(πh/n) b_k ∈ ℤ.

Indeed 2t(b_{k+h}+b_{k−h}−2b_k)=−2π λ_{h,k}.
The multipliers on h and −h are conjugate, real at h=n/2.
Thus onto statements in Fourier coordinates below hold on real
spaces, with the fixed sum removed.

At any mode with a representative |k|<n/2 all sufficiently
small phase changes give regular winding k, since the edge
increments 2πk/n have strict margin from ±π. The pure modes
themselves cannot be the final pair. We have to perturb both.

## At n≥5 except six

Write X=2cos θ. This is irrational here. It satisfies the monic
integer equation P_n(X)=2 with P_0=2, P_1=X and
P_{r+1}=X P_r−P_{r−1}. Indeed P_r(X)=2cos(rθ). A rational
root would be an integer. But X lies between 0 and 1 at n=5
and between 1 and 2 at n≥7.

First take t≠0. Choose modes k,l with distinct winding magnitudes
and irrational b_l/b_k.

* If b₀≠0 use k=0 and one of l=±1. The ratios for those two l
  sum to X, so at least one is irrational.
* If b₀=0 use k=1,l=2. The ratio is sin(2θ)/sin θ=X.

The derivative of G_k(u)−G_l(v) at (0,0) is onto. Both multipliers
cannot vanish at any h, since the two nonzero λ values would
be integers in irrational ratio. Thus the equality G_k(u)=G_l(v)
locally defines a smooth manifold with tangent space the kernel
of this derivative, by the implicit function theorem.

For either mode at least one multiplier at h=1 or 2 is nonzero,
because the λ values at those two harmonics have ratio

    sin²(2π/n)/sin²(π/n)=2+X.

Take a harmonic among these where the l multiplier is nonzero.
In the tangent kernel, û_h can be anything, solving for the
corresponding coefficient of v and imposing conjugacy at −h.
Neither 1 nor 2 equals its own negative here. By the same
argument one coefficient of v can be nonzero at a harmonic
of its own. The union of two proper linear subspaces cannot
exhaust the tangent space. Thus choose one tangent vector with
both desired nonvanishings and take a smooth solution curve
with that velocity.

Each initial wave now has three nonzero Fourier amplitudes for
small positive curve parameter. The central one stays nonzero.
The two neighbors at the chosen offsets ±h have nonzero first
derivatives i û_h and i conj(û_h) for the first wave, and
similarly for the second. The explicit tangent argument is
important because **both individual derivatives can be singular**.

At t=0 use k=0,l=1 and arbitrary small phase perturbations with
nonzero harmonic 1 for each. All give the same two uniform lists.

## Three and four sites when one derivative is invertible

We need two elementary observations valid at any n≥3.

1. A state with uniform initial sites and just two occupied
   Fourier modes must have those modes opposite, separated by
   n/2. Otherwise the product of the two gives a nonzero
   harmonic of the intensity with no second product to cancel
   it. With at most two modes and uniform initial sites, the
   second frame therefore always has harmonic 1 zero.
2. On initial sites of equal magnitude, harmonic 1 of the
   second frame is nonzero densely unless U is a shift times
   an overall phase. Indeed if zero on any open set of phases,
   the finite trigonometric polynomial vanishes identically.
   With D=diag(exp(−iθj)), this means x†U†DUx=0 on that torus.
   Each off-diagonal entry has its own distinct phase difference,
   so U†DU is diagonal. In Fourier coordinates this operator
   has just the shift by −1 with coefficients z_k conj(z_{k−1}).
   A diagonal site operator has constant entries along each
   cyclic Fourier diagonal, so z_k/z_{k−1} is constant.
   By periodicity that constant is an nth root of unity.
   This is exactly a shift up to a common phase.

Suppose an invertible derivative exists at a regular pure
mode k of winding magnitude 0 or 1. Then U cannot be a shift
times phase. Take a different pure mode l giving the other
magnitude. Perturb its phases arbitrarily little so the
second frame has nonzero harmonic 1. By local inversion at k
this exact frame occurs also arbitrarily near k. Both states
must have at least three modes by observation 1. Use sufficiently
small perturbations so both windings persist.

If U is a shift times phase, use the t=0 construction above
at any n≥3. The two site lists are uniform on each wave.

### Three and six

At n=3 the two nonzero harmonics are conjugate. If no derivative
is invertible then z_{k+1} z_{k−1}=z_k² at every k. All
z_k/z_{k−1} coincide, so U is a shift times phase. This exhausts
the cases. At n=6 repeat the three-site states twice and divide
by √2. Modes 0,1,2 on the smaller ring become 0,2,4 with exactly
the same energies on the larger one. Both snapshots repeat with
half intensities. The regular polygons trace twice and the
magnitudes are 0 and 2. This also works at other multiples
of three.

## Four sites when the two derivatives fail

Here the modes 0 and 1 are both regular, with magnitudes 0 and 1.
Write the diagonal multipliers as

    (α,β,conj α,conj β).

The h=1 derivative at 0 fails exactly when α²=1, and at 1
when β²=1. The h=2 derivative at these modes fails exactly
when α⁴=1 or β⁴=1 respectively. Hence it remains only to
treat **fourth roots** for both α and β.

Omit the common normalization 1/2 on initial sites below.

* Both real. The multipliers are constant or alternating up to
  sign, giving a shift.
* Both imaginary. Since z_{k+2}=−z_k, each propagated site only
  receives amplitudes from the opposite parity of initial sites.
  Use (1,Z,i,iZ) with Z=1 and Z=(−3+4i)/5. Only the relative
  phase of the two parities changes, preserving both frames.
  Write ψ=arg Z. The ordinary differences from the representatives
  0,ψ,π/2,π/2+ψ and back to 0 include only one wrap for the
  second choice, on the last edge, and none for the first.
  Thus W=0 and 1. A one-mode or opposite-mode state would have
  x_{j+2}=±x_j, impossible here.
* α real and β imaginary. The site matrix is real circulant.
  Its first column is (α,iβ,α,−iβ)/2. Up to overall sign it
  has one minus in each row and column. Consequently the second
  intensities are |Σ x_l/2−x_j|² in a fixed permuted order.
  Take (1,1,exp(ia),exp(−ia)) at a=γ and a=π−γ where
  γ=atan(3/4), so cos γ=4/5 and 0<γ<π/4. These readings are
  cos²a twice and 1+sin²a twice. The first gives W=0. For
  the second the difference −2a on the middle pair wraps up
  by 2π, giving W=1. Both have at least three occupied modes
  by the same two-step test.
* α imaginary and β real. Modulate both preceding states by i^j.
  Removing this modulation from the propagated sites gives
  multipliers z_{k+1}, now with a real first and imaginary second
  entry. Both measurements therefore agree. Initial winding
  must be checked again.
  Adding π/2 to the increments at a=γ needs
  no wrap and gives W=1. At a=π−γ the old increments are
  0,π−γ,2γ,π−γ. Exactly two wrap after adding π/2, giving
  W=0. All comparisons are strict, and modulation just relabels
  occupied frequencies.

## Exact checks

No numerical pilot. During the analytic derivation the angle
π/3 in the third four-site construction led to a failed
extension. After modulation it gives magnitudes 1 and 1.
This led to choosing γ<π/4. Use that failure as a negative
control.

Use two independent standard-library implementations, no inputs.

1. At n=5,…,24 except 6 put
   Q_h=sin²(πh/n)/sin²(π/n). Challenge the derivative argument at
   each of these cases with d=1,2,3. The columns give λ for
   the two modes.

   | Modes | First | Second |
   |---|---|---|
   | 0,1 | d Q_h | d Q_h / (2+X) |
   | 0,1 | d Q_h | d Q_h X/2 |
   | 1,2 | d Q_h | d Q_h X |

   These are realized by choosing b_l/b_k as shown and scaling
   t. In the first row b₁/b₀=cos θ−sin θ tan φ can be set
   freely with b₀≠0. Use φ=0 in the second and φ=π/2 in the
   third. Record both exact masks of singular harmonics in
   `branches.csv`. Require disjointness, the existence of a
   nonzero derivative at 1 or 2 on each side and a valid
   common tangent as above. In the first row require both
   **individual** derivatives singular, one at h=1 and one
   at h=2.

   Exact tests may use Q_h=h+Σ_{r=1}^{h−1}(h−r)P_r(X)
   and reduction by the cyclotomic polynomial at exp(iθ).
   An independent method uses recurrences in X. To check
   integrality of a quotient, check whether the reduced
   numerator is a common integer multiple of the reduced
   denominator. These are finite checks of the derivative
   hypotheses. The implicit function theorem supplies the
   exact equalities after perturbation.
2. In `controls.csv` use all twelfth roots p,q. On three
   sites take multipliers (1,p,q) and on four sites take
   (p,q,conj p,conj q). Test all derivatives and the exact
   shift criterion. Require any failure of both winding
   choices on the derivative test to occur only for shifts
   at three or fourth-root pairs at four, as specified above.
   This tests the more general multiplier calculation. The
   three-site grid does not assume every triple is a physical
   propagator at a specified twist.
3. At every fourth-root pair on four sites verify the proposed
   examples by exact site propagation. For a shift take
   the same pair as for two imaginary multipliers. Require
   equal lists, regularity, winding and mode count. Include
   the failed π/3 choice after modulation. For three-site
   shifts use (1,1,i) and (1,(−3+4i)/5,−i), predicting W=0
   and 1 with all modes occupied. Check the repetition,
   Fourier support and winding transfer to six sites.

Retain misses. A wrong indicator of derivative rank, insufficient
support, singular edge or missing time case withdraws the dependent
two-frame obstruction. These checks do not assume a first frame
at an adaptively chosen nonzero time or promise a universal
obstruction for three fixed frames.
