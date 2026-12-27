# 595 · Which smooth waves can every probe distinguish?

**For smooth launches a single global
rotation or reflection of the carrier
plane is exactly the ambiguity left
by the experiments below.** Even with
an arbitrarily weak receiver, two
coefficients of its intensity suffice.
For these coefficients half a trip
around the ring is both sufficient and
sometimes necessary.

The physical reason is that a wave
has a sharp leading edge. A small
disturbance of the carrier travels
with its direction intact at this
edge. The intensity response compares
that direction with the carrier where
it arrives. We cannot inject the
disturbance directly. The technical
step below is to synthesize its effect
from ordinary receiver preparations.

## What counts as the same particle?

Repeat one unknown smooth launch
`v(x,0)=a(x), v_t(x,0)=p(x)` on the
ring of length 96. Regard v as a
vector in a real plane. Start a real
receiver at C=εf and C_t=0. Allow
any smooth positive periodic profile
f and arbitrarily small positive ε.
Observe C² at every x and 0<t<48.
Keep the [575](../575-enclosure/)
equations throughout, with □=∂t²−∂x²,

    □C = (1−C²−2|v|²) C,
    □v = (1−2C²−16|v|²) v.

**Theorem.** The following conditions
on two launches are equivalent.

1. All ε² and ε⁴ coefficients of C²
   in this experiment agree.
2. Every dot product of two vectors
   drawn from a(x),p(x) agrees, even
   across different positions.
3. One orthogonal map of the plane
   takes both functions of one launch
   to those of the other.
4. All the receiver intensities agree
   for all the allowed preparations.

The collection in 2 is the **Gram
kernel**. Equal kernels give an
isometry on the spans. Map each
linear combination to the same
combination on the other side. Its
norm is unchanged, so this is well
defined even with linear dependencies.
Extend the isometry to the plane.
This proves 2 ⇒ 3. Equivariance and
uniqueness give 3 ⇒ 4, and 4 ⇒ 1 is
immediate. We prove 1 ⇒ 2 below.

This sharpens [588](../588-identity/)
and removes the analyticity assumption
of [591](../591-phases/) at the cost
of a new measurement protocol. It
characterizes the smallest sufficient
description **up to relabeling** for
these experiments, and for any larger
class preserving the same symmetry.
Any sufficient description must keep
different kernels separate. The kernel
itself stores many redundant entries.
One can instead use two vector functions
in axes fixed by a spanning subset of
their values. Signed charge or an
external phase reference may break the
symmetry and change the question.

## Step 1 · Two amplitude coefficients

Write V for the carrier at ε=0,
I=|V|² and F=1−16I. In particular
□V=F V. Use Taylor coefficients in
**amplitude**, at each position and
time. Smooth dependence for a fixed
finite horizon follows by differentiating
the short time integral equation. Each
derivative solves a linear wave equation
with bounded coefficients and known
lower order terms. One can iterate on
short intervals where the integral map
is a contraction. See [569](../569-certificate/README.md#the-continuous-model)
for continuation. Reflection C↦−C
gives the parities

    C = ε h + ε³ l + O(ε⁵),
    v = V + ε² w + O(ε⁴),
    |v|² = I + ε² i + O(ε⁴),    i = 2 V·w.

Suppress the index f. Substitution gives

    b = 1−2I,    M = F Id − 32 V Vᵀ,
    □h = b h,    h(0)=f,   h_t(0)=0,
    □w = M w − 2 h² V,
    □l = b l − h³ − 2 i h.

Both w and l have zero initial data.
The observed coefficients are h² and
2hl. On any patch with h≠0 we know h
and l up to a simultaneous sign, so
we know

    I = (1−□h/h)/2,
    i = (b l−h³−□l)/(2h).

Every event admits a positive f with
h≠0, as shown next. Thus two launches
giving the same data have the same I
everywhere, hence the same h for each
profile. Where a particular h vanishes
at an event, add a small positive
multiple of a profile with h nonzero
there and pass to the limit. The
quantity i is quadratic in f. So it
agrees for every profile everywhere.

## Step 2 · What squared receiver waves can supply

Fix a vertex P at time T<48. Unwrap
its past cone down to time zero. In
coordinates A=x+t, B=x−t it is the
triangle

    L ≤ B ≤ A ≤ R,    L=x_P−T, R=x_P+T.

Its base length D=2T is less than one
period. The wave integral for h reads

    h(A,B) = (f(A)+f(B))/2
             + (1/4) ∫∫ b(u,v)h(u,v) du dv,
    B ≤ v ≤ u ≤ A.

Hence

    h(A,B) = (f(A)+f(B))/2
             + ∫[B,A] k(A,B,z) f(z) dz.

Indeed k is the sum of continuous
terms k₁,k₂,… given by

    8 k₁ = ∫[B,z] b(z,v) dv + ∫[z,A] b(u,z) du,
    4 kₙ₊₁ = ∫[z,A] ∫[B,z] b(u,v) kₙ(u,v,z) dv du.

Iteration bounds |kₙ₊₁| by

    ‖k₁‖∞ (‖b‖∞ (A−z)(z−B)/4)ⁿ / (n!)².

This proves uniform convergence and
justifies the representation by
substitution. A unit bump at one
endpoint with sufficiently narrow
support makes the integral term small
compared with the endpoint term.
Adding a sufficiently small positive
constant gives the required positive f.

We claim the **linear span of h²**
is dense in the continuous functions
on this triangle, in the uniform norm.
To see this, let H be a continuous
function on the triangle and extend
it by symmetry to the square. Write
k(z)=k(A,B,z) in this calculation.
The bounded linear map

    Y(A,B) = [H(A,A)+2H(A,B)+H(B,B)]/4 + JH,
    JH = ∫ k(z)[H(A,z)+H(B,z)] dz
         + ∫∫ k(z)k(w) H(z,w) dz dw

with all integrals over [B,A] sends
f⊗f to h². It has a bounded inverse.
On the diagonal H=Y. Elsewhere solve

    H+2JH = 2Y−[Y(A,A)+Y(B,B)]/2.

Let ‖H‖_d be the supremum over
intervals A−B≤d, and K=sup|k|. Then

    ‖2JH‖_d ≤ 4(K+K² D) ∫[0,d] ‖H‖_s ds.

For the double integral, pairs with
separation s give weight at most
2(d−s) ds. Iteration gives a factorial
denominator for successive powers of
2J, so the inverse series converges.

Symmetric polynomials are dense on
the square among symmetric continuous
functions by polynomial approximation
and symmetrization. They are finite
sums of multiples of f⊗f by expanding
(f+g)⊗(f+g). Each polynomial profile
on [L,R] can be extended smoothly and
periodically using a cutoff, since
D<96. Use (M+f)⊗(M+f), (M−f)⊗(M−f)
and M⊗M for a constant M>sup|f| to
allow positive profiles only. Applying
the invertible map proves the claim.
Subtractions and limits here combine
responses from separate trials.

## Step 3 · Recover the first front

Write Q≼P if Q lies in the closed
past cone of P, including its base
at time zero. With spacetime area
dQ=dx_Q dt_Q the retarded wave kernel
for □−M satisfies

    G(P,Q) = Id/2
             + (1/2) ∫[Q≼S≼P] M(S) G(S,Q) dS,
    w(P) = −2 ∫[Q≼P] G(P,Q) h(Q)² V(Q) dQ.

This follows by iterating the wave
integral with zero initial data.
Each time integral costs at most a
fixed bound on M times half the
maximum cone width times the time
length. Ordering n time variables
gives the additional factor 1/n!.
Thus G is continuous up to the
edges from within the cone. On a
leading edge the intermediate region
has zero area, so G=Id/2 there.

At fixed P we have i(P)=2 V(P)·w(P).
By Step 1 it agrees on all trials.
By Step 2 we may replace h² in this
integral by any continuous function
on this cone. Hence the continuous
scalar kernels

    V(P)ᵀ G(P,Q) V(Q)

agree pointwise, first in the interior,
then on the boundary by continuity.
In particular the two launches give
the same V(P)·V(Q) whenever P and Q
are joined by a leading edge. **Inside**
the cone G can rotate or rescale the
disturbance. We use the bare dot
product only on the edge at this step.

## Step 4 · Recover the initial kernel

Fix Q=(y,s). With subscripts labeling
the launches the function

    Z(P) = V₁(P)·V₁(Q) − V₂(P)·V₂(Q)

satisfies □Z=F Z with the same F
everywhere. It vanishes on both
outgoing characteristics from Q.
Inside them, integrate
−4∂A∂B Z=F Z over the characteristic
rectangle with opposite corners Q,P.
The other boundary values are zero,
giving Z(P) as an integral of F Z
times 1/4. Iteration on the rectangle
with the factorial bound of Step 2
gives Z(P)=0. This recovers the dot
products throughout the cone.

Take s=0, then also differentiate
in s at zero. At each strict interior
point P the equality holds for a
whole interval of s≥0. Thus for
either choice u=a or u=p the function

    W(P) = V₁(P)·u₁(y) − V₂(P)·u₂(y)

and its time derivative vanish in
the interior. As t approaches 48
this covers the whole ring except
possibly the antipode. Continuity
of both extends the zeros there too.
The terminal Cauchy data of W at 48
are zero on the whole ring. Uniqueness
backwards for □W=F W gives W=0 all
the way to launch. Evaluating W and
W_t there proves 1 ⇒ 2, including
all pairs of initial velocities and
all zero or collinear cases.

## Why half a trip can be necessary

For any shorter time T choose d,w>0
with 2(T+d+w)<96. Let A,B now denote
nonzero smooth periodic phase bumps
of height less than π/4, supported in
[d,d+w] and [−d−w,−d]. At ε=0 use

    V±(x,t) = exp(i [A(x−t) ± B(x+t)]) / 4.

Here i in the exponential is the
imaginary unit. The bumps move apart
without overlapping through T. Each
patch travels in just one direction
or is constant, so □V=0 and F=0.
These are exact solutions. A common
orthogonal map would have to fix the
unperturbed direction and the A bump,
hence be the identity. It cannot
reverse the B bump.

No causally related pair of events
can see both bumps. For events in A
at t and B at s the unwrapped distance
lies between 2d+t+s and 2(d+w)+t+s.
Both this distance and its complement
to 96 exceed |t−s|. For every causal
pair, therefore, both vectors either
stay fixed or undergo a common
reflection. All causal dot products
agree. So do energy, momentum and
charge on the background launches.
The phase derivatives enter energy
and momentum in pairs on disjoint
supports. Each phase derivative
integrates to zero in the charge.

To see why even the fourth order
readout fails, write □w=(−2h²−16i)V
using F=0. Thus

    i(P) = ∫[Q≼P] [−2h(Q)²−16i(Q)] V(P)·V(Q) dQ.

All coefficients and the input h²
agree. Successive time integration
as in Step 3 gives uniqueness of i.
Hence l and both readouts agree
through T. This lower bound also
works for a complex receiver with
radial coupling, replacing h² by |h|²
and 2hl by 2 Re(h* l).

If we drop the fourth order entirely,
even unlimited time need not suffice.
The two waves exp(ik(x±t))/4 with
k=2π/96 have identical I forever.
They have identical initial positions
spanning the plane but opposite
velocities. The leading receiver
intensities agree.

The moving bump example only bounds
what the **two specified orders**
can do. Higher orders can compare
disturbances arriving from different
directions. For the full response,
finite propagation alone gives a
lower bound of 24. Place two small
disjoint real bumps at antipodes,
give them zero velocities and reverse
one sign. For any T<24 choose the
bumps narrow enough that no past cone
through T meets both. A single fixed
symmetry on each cone then suffices
for equality of receiver outputs at
any strength, as in 588.

## Exact checks and costs

The [plan](PLAN.md) gives two finite
diagnostics. They check ingredients
of the argument independently of the
continuous proof.

* [Product tests](tests.csv) use
  positive profiles and differences
  of their squared readings. For n
  sites each of three rules had rank
  N=n(n+1)/2 for n=2 through 13.
  Strict interior terms involve only
  shorter intervals once the two
  endpoint factors are removed. The
  matrix is triangular with n diagonal
  entries 4 and the rest 2, giving
  determinant 2^(N+n). Varying only
  a uniform amplitude gave rank one.
  The largest entry magnitude in
  eight times the inverse reached
  12,645,360. Full rank can coexist
  with substantial amplification.
* [Front tests](controls.csv) use
  an exact rational matrix recurrence
  on a square. Both edges preserved
  the bare dot products for both
  inputs. In each case propagation
  changed 48 of 64 interior readings.
  Compare the scaled columns after
  dividing by 100^min(i,j). This is
  a discrete analogue only.

Run `python3 kernel.py` and
`python3 check.py --details` here.
The [driver](kernel.py) launches
positive shapes and accumulates
rectangular sums for a vector. The
[checker](check.py) instead propagates
linear coefficients, eliminates over
fractions and differences adjacent
rectangles for a full matrix.

The exact experiment supplies an
ensemble of identical carriers, a
spatial reference, a family of prepared
profiles and complete noise-free
movies. Preparing C close to zero
already costs about 24 in free receiver
potential energy ∫(1−C²)²/4, and
also changes the interaction energy.
Evolving, differentiating, subtracting
nearby responses, extracting an ε⁴
term and localizing tests near a front
can all be expensive or unstable.
There is no finite precision guarantee,
trial count or autonomous decoder here.

The question comes from the problem
of particle identity and the
failure of smooth launch derivatives
in 588 and 591. The method is related
to higher order linearization in
[nonlinear wave inverse problems](https://arxiv.org/abs/1405.3386)
and [wave interaction tests in one space dimension](https://www.aimsciences.org/article/doi/10.3934/ipi.2023022).
Here we seek hidden initial data for
a fixed equation under radial readout.
The citations supply context. The
model-specific claims rest on the
argument above.
