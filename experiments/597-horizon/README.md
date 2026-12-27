# 597 · Can a receiver halve the wait?

**Yes. On a ring of length 96, a
quarter trip is sufficient and is
sometimes necessary.** We can compare
two disturbances where their leading
edges meet. The extra information
comes from the sixth power of the
receiver launch amplitude in its
intensity. The first two nonzero
orders alone need half a trip in
the worst case by [595](../595-kernel/).

Here we use both real components of
the complex receiver in the [original
model](../569-certificate/README.md#the-continuous-model).
The proof includes a direct way of
isolating the cross term between two
inputs. The finite tests below ask
what goes wrong if we try that step
with a single real component.

## Statement

Let C,v each take values in a real
plane. Set I=|v|², U=|C|², □=∂t²−∂x².
On the ring solve

    □C = (1−U−2I) C,
    □v = (1−2U−16I) v.

Repeat the same unknown smooth
carrier data v,v_t for every smooth
receiver launch C=ε(f,g), C_t=0.
Make no changes in flight. Given
the coefficients U₂,U₄,U₆ of
ε²,ε⁴,ε⁶ in U everywhere for
0<t<24, **the carrier launch is
determined up to one global rotation
or reflection**. This equivalence
also characterizes identical full
responses. Symmetry preserves all U.
No shorter universal time works even
for full responses, by the antipodal
bumps in 595.

## Recovering the carrier intensity response

Compare two candidates whose data
agree. Write Δ for their difference.
Use [595, Steps 1–4](../595-kernel/)
on the subfamily (f,0) up to any
time less than 24. These arguments
through the **first paragraph** of
Step 4 give the following agreements.

* I₀, the background intensity of
  V=v at ε=0.
* I₂, its first change, for each real
  profile at this order.
* V(P)·V(Q) whenever Q lies in the
  past cone of P, with both times
  in the observed interval or at
  launch. Call these the causal pairs.

The rest of that Step 4 needs a
longer horizon and is unused here.
For general (f,g), write

    C = ε H + ε³ L + ε⁵ N + O(ε⁷),
    v = V + ε² W + ε⁴ Z + O(ε⁶).

Use ordinary Taylor coefficients.
The two components of H solve the
same scalar equation □h=b h with
b=1−2I₀. Thus H=(h_f,h_g) agrees.
The ε² forcing of the carrier
depends on U₂=h_f²+h_g² linearly
as in 595. W is the sum of the
two real-profile responses and so
is I₂=2V·W. Consequently I₂ agrees
also for (f,g). Substitution gives

    □L = b L − (U₂+2I₂) H,
    □N = b N − (U₂+2I₂) L − (U₄+2I₄) H.

Both have zero initial data, so
L agrees. N need not be parallel
to H. We have only the intensity.
Use

    □U = 2(|C_t|²−|C_x|²) + 2(1−U−2I) U.

Equality at order six implies

    U₂ ΔI₄ = H_t·ΔN_t − H_x·ΔN_x,
    □ΔN = b ΔN − 2 H ΔI₄.

### Zeros of the receiver

Fix any closed slab 0≤t≤T<24. For
each event some profile gives H≠0
by the endpoint argument in 595.
This holds on a neighborhood. Pick
a finite subcover. Allow linear
combinations of those profiles and
any particular target profile, with
real weights. Every Taylor coefficient
of order j is a homogeneous polynomial
of degree j in the weights, by the
equations. Compare coefficients in
these polynomial identities. The
argument works also with the real
subfamily alone. In that case
positive initial profiles suffice
by polynomial continuation from an
open set of weights.

Use the sum of absolute polynomial
coefficients as a norm. At **every**
event U₂=|H|² is a nonzero polynomial,
even where H vanishes for some
weights. Multiplication by U₂ on
quartics is injective. The norm of
the product on the unit sphere has
a positive minimum over that sphere
and the whole slab by compactness.
The first difference equation thus
controls ‖ΔI₄‖ by a uniform constant
times ‖ΔN_t‖+‖ΔN_x‖.

Let E(t) be the spatial maximum of
the sum of norms of ΔN,ΔN_t,ΔN_x.
The second difference equation has
source bounded by a constant times
E(t). Its wave integral has zero
initial terms. First derivatives of
this integral are integrals of the
source on the two edges. Hence
E(t)≤K∫₀ᵗ E(s) ds with finite K
on this slab. Grönwall's inequality
gives E=0 and thus ΔI₄=0. The target
profile and T were arbitrary.

## Two disturbances reach one event

For a fixed profile set

    F = 1−16I₀,
    S = −2U₂−16I₂,     T = −2U₄−16I₄.

These scalar functions are common
to both candidates. The carrier
coefficients satisfy

    (□−F) W = S V,
    (□−F) Z = S W + T V

with zero initial data. Thus V(P)·Z(P)
is common. Indeed integrate the second
equation with the scalar retarded
kernel for □−F. Its T term uses only
V(P)·V(Q) for Q≼P. Substituting the
first equation into its S term gives
only V(P)·V(R) with R≼Q≼P. All are
causal pairs, already covered. So

    |W(P)|² = I₄(P) − 2 V(P)·Z(P)

agrees for each profile. **Everything
up to here also holds using real
profiles alone**, restricted to their
own responses.

Take an event P and denote W from
(f,0) by W_f. The trial (f,g) gives
|W_f+W_g|². Subtract the two individual
norm squares and divide by two.
This proves equality of W_f(P)·W_g(P)
for all f,g. By 595 Step 3,

    W_f(P) = −2 ∫[Q≼P] G(P,Q) V(Q) h_f(Q)² dQ.

Here G is the **matrix** retarded
kernel including the −32 V Vᵀ term.
Use the density result of 595 Step 2
in each variable separately. Equality
of the bilinear readings implies
equality of the continuous kernel

    [G(P,Q)V(Q)]·[G(P,R)V(R)]

for all Q,R in the closed past cone.
Indeed its difference integrates to
zero against all products of continuous
functions. A nonzero value would
retain its sign on a product of small
neighborhoods. On both leading edges
G=Id/2, so we have V(Q)·V(R) even
when neither event can affect the
other.

For positions y,z at distance D
strictly between 0 and 48, put
Q=(y,s), R=(z,t). For independent
small nonnegative s,t with |s−t|<D,
their inward fronts on the shorter
arc meet at time (D+s+t)/2. This
is below 24 near s=t=0. The dot
products agree on a full one-sided
neighborhood of (0,0). Evaluate,
differentiate once in each variable
separately, then once in both. This
gives all four initial dot products
of values and velocities. Continuity
fills coincident and antipodal pairs.
The Gram argument of 595 finishes
the proof.

## Why the two components help

For a single real receiver with
initial f+g, the squared driving
wave is h_f²+2h_f h_g+h_g². It
contains an unwanted cross term.
Ordinary polarization in f alone
can lose information about a general
pairing, even if the output vectors
live in a plane.

The [planned](PLAN.md) finite model
has m=n(n+1)/2 source values Y(f).
They form a basis of the quadratic
polynomials homogeneous in n profile
entries by the triangular argument
in 595. Write Q(y)=yᵀD y for an
unknown symmetric pairing. Then
Q(Y(f)) is a homogeneous quartic.
Its coefficients span at most
binom(n+3,4) independent directions
as D varies. Every quartic monomial
splits into two quadratics, so this
bound is attained with enough inputs.
In contrast, Q(Y(f)+Y(g)) minus
the separate terms tests D directly
between two arbitrary basis vectors
once their spans are taken.

The [rank calculations](tests.csv)
used positive profiles only. Each
rank below held in both modes.

| n | Real | Paired | Entries of D |
|---|---|---|---|
| 2 | 5 | 6 | 6 |
| 3 | 15 | 21 | 21 |
| 4 | 35 | 55 | 55 |
| 5 | 70 | 120 | 120 |
| 6 | 126 | 231 | 231 |

A direct witness is

    A(f) = (f₀²−f₁², 2 f₀ f₁),
    B(f) = (f₀²+f₁², 0).

They are linear maps of the quadratic
basis with identical norms for all f.
Yet

    |B(f)+B(g)|² − |A(f)+A(g)|²
      = 4(f₀g₁−f₁g₀)².

The [controls](controls.csv) differ
in 66 of 81 sums. Both underlying
pairings are positive semidefinite
of rank at most two. We have not
shown that both can arise from
actual waves. The example rules out
a general algebraic shortcut. A proof
with real receivers can still use
propagation.

Run `python3 horizon.py` then
`python3 check.py --details` here.
The [driver](horizon.py) measures
the two ranks modulo 101. Each
nonzero minor gives a rational lower
bound meeting the dimension ceiling.
The [checker](check.py) verifies
invertibility of quadratic and quartic
monomial evaluations on the chosen
points, and triangularity of the
change of quadratic basis, separately.

## Interpretation and costs

This follows the identity
question and the counterexample in
595. The finite arrays test a step,
while the time claim uses the
continuous proof. A sixth order
change can be tiny, and exact
identification assumes repeated
preparation, noiseless movies,
spatial and temporal alignment,
and limits at the wave fronts.
The second component supplies phase
control of the receiver at launch.
It never supplies an absolute phase
reference for the carrier. No decoder
is built into the equations. For
context on extracting information
from interactions of waves see
[Kurylev, Lassas and Uhlmann](https://arxiv.org/abs/1405.3386).
