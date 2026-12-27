# 395 · Can opposing changes leave one turn?

[392](../392-crossover/) proves a reversal
of one dip before departure. When one dip
deepens and the other fills, the final count
is open. Here we try a **finite launch**
with two unequal dips, initial velocities
in opposite directions and a known two-turn
shape. Can we prove that exactly one net
turn is lost?

## Launch and predictions

Use the same continuum equation on length
16π at damping 1/2,

    u_tt+u_t/2=u_xx+(1−|u|²)u.

Put θ=x/8, c=cos θ, s=sin θ and set

    h(s)=s Σ_{j=0}^{23} binom(2j,j) (c²/4)^j,

    u(0,x) = exp(iθ) [c/5−c⁴⁸/8+i h(s)],
    u_t(0,x) = −exp(iθ) c⁴⁸/16.                             (1)

The finite sum comes from truncating
(1−c²)^(−1/2) in powers of c². This makes
the imaginary part inside brackets change
rapidly through zero and vary less elsewhere.
The first and last terms of the field in
brackets together with exp(iθ) give a
repeated wave when the middle term is
omitted. The middle term and velocity
reverse sign under a shift of 8π after
multiplication by exp(iθ).

* At time zero predict two turns. The shortest
  arrow on each half centered at 0 and 8π is
  at its center, of length .075 and .325
  respectively. The first shortens and the
  second lengthens.
* At time 6 predict negative real value at
  0 and positive real value at 8π. This
  would force a zero at the first center
  before time 6.
* At time 20 predict winding +1 and energy
  below .939. This would give **one turn
  from time 20 onward**. Separately predict
  energy below .8 and a certified error norm
  below .001 there.

This wave imitates two deep dips with
opposing changes. We do not assume a
stationary initial field, pure growing
directions, or a limit of small kicks.
These forecasts leave open the final count
for small alternating departures in 392.
They also leave open the number of zeros,
when the first zero occurs, and the winding
at time 6.

## The two minima and the initial turn count

The bracket in (1) starts positive at θ=0,
stays in the open upper half-plane through
0<θ<π, is negative at π and goes back
through the open lower half-plane. Thus
its winding is one, and exp(iθ) adds one.

For c≥0 the real part in brackets is at
least (.2−.125)c and |h|≥|s|. The squared
length is therefore strictly larger than
.075² except at the first center. For c≤0
write y=|c|. The absolute real part is
g=.2y+.125y⁴⁸. We have

    .325²−g² ≤ .65 [.2(1−y)+.125(1−y⁴⁸)]
              ≤ .65 (.2+24·.125) s².

For 0<|s|≤.325 the first three terms give
|h|≥|s|(1+y²/2+3y⁴/8)>1.7|s|. For
|s|>.325 the first term alone suffices.
Thus the second center also gives a strict
minimum. The inequalities near the minima
give positive second derivatives of length,
so their initial rates of change are the
radial velocities there, −1/16 and +1/16.

The equation and data are invariant under
reflection x↦−x followed by conjugation.
Uniqueness keeps both centers real. We use
the [existence and energy argument of 355](../355-dip/PLAN.md#what-compactness-gives-without-the-lower-barrier)
on this ring. For these smooth data all
the following energy identities apply.
The physical energy

    E(u)=∫ [(|u_t|²+|u_x|²)/2+(1−|u|²)²/4] dx

is nonincreasing. By [170](../170-settle/PLAN.md#why-there-is-only-one-possible-shape-for-each-winding)
every field through zero costs more than
.939 at this length. Below that threshold
a winding test is permanent.

To verify the length condition explicitly
use [156's radial estimate](../156-persist/PLAN.md#a-radial-barrier-on-the-shorter-ring).
If there is a zero and the maximum length
r is at least .95, going out to .95 and
back costs at least √2(.95−.95³/3)>.939,
using √2>1.4142. Otherwise reserve the
potential density (1−r²)²/4 everywhere.
Pairing the remaining potential and gradient
by the arithmetic-geometric mean gives

    E ≥ 4π(1−r²)²+√2 ∫₀ʳ √[(1−s²)²−(1−r²)²] ds
      ≥ √2(r−r³/3)+(4π−4√2)(1−r²)².

Indeed √(a²−b²)≥a−b²/a for a≥b≥0
with a>0 and ∫₀^.95 ds/(1−s²)<4 by
upper rectangles split at .75. Since
4π−4√2>√2 and (1−r²)²≥(1−r)²(2+r)/3
=2/3−r+r³/3, this gives at least 2√2/3.

## An error bound for any proposed motion

Take a C¹ reference W, smooth on each
closed time step of length 1/8. Require
exact agreement at launch for the field
and its velocity. Let

    f(u)=(1−|u|²)u,     R=W_tt+W_t/2−W_xx−f(W),
    e=u−W,     z=e_t+e/4,     μ=7/4,
    Y²=∫ [ |z|²+|e_x|²+μ²|e|² ] dx.

All norms are on the full circle without
division by length. As in the [energy
estimate of 351](../351-pulses/PLAN.md#propagate-the-certified-defect)
we use the symmetry of the real derivative
of f. We require on every time step

    |W|≤13/8,        Y≤1/256.

The second bound will follow by continuity.
Indeed the pointwise error satisfies

    ‖e‖∞² ≤ ‖e‖₂²/(16π)+2‖e‖₂‖e_x‖₂
          ≤ [1/(16πμ²)+1/μ]Y² ≤ Y².

Integrate the spatial derivative of |e|²
from a point of at most average square.
Thus along the segment from W to u every
value w satisfies 3|w|²≤3(13/8+1/256)²
<2(μ²+17/16). The derivative of f at w
has eigenvalues 1−|w|² and 1−3|w|².
Consequently

    |f(u)−f(W)+(μ²+1/16)e| ≤ (μ²+17/16)|e|.

Since z_t=e_xx+f(u)−f(W)+e/16−z/4−R,
integration by parts gives

    (Y²/2)′ ≤ −Y²/4 + (μ²+17/16) ‖z‖₂‖e‖₂ + Y‖R‖₂
             ≤ (13/14)Y² + Y‖R‖₂.

Thus if ‖R‖₂≤F on a step and Y≤y at its
start, throughout that step

    Y ≤ (9/8)(y+F/8).                                      (2)

Integrate Y′≤(13/14)Y+F, or regularize
using √(Y²+v²) and send v down to zero.
Here exp(13/112)<9/8, for example using
1+x+x²/[2(1−x)] as an upper bound.
Start at y=0. A strict upper bound below
1/256 in (2) closes the assumption and
passes to the next step since Y is continuous.

At the final cut we also have

    √E(u) ≤ √E(W)+2Y.                                       (3)

Use the triangle inequality on the three
energy terms. Indeed ‖e_t‖₂≤(1+1/(4μ))Y,
‖e_x‖₂≤Y and ‖|u|²−|W|²‖₂≤5Y/μ. Even
with the larger radius cap 2 used below,
|u|+|W|≤4+1/256<5 at the cut. Their
weighted sum of squares is below 4Y²
when Y>0.

## Each step is a polynomial

On step n=1,…,160 use τ=8t−(n−1) from
zero to one. Set

    M=192,       P=18,       S=5·2⁹⁶,
    W=S⁻¹ Σ_{a=0}^P Σ_{m=−M}^M w[a,m] τ^a exp(imθ).

Use signed integer coefficients with
|w[a,m]|≤2S. All other indices mean zero.
The reality of these coefficients enforces
reflection with conjugation. Write
w[a] for the array in m, w*[a,m]=w[a,−m],
and * between arrays for ordinary linear
convolution. Set

    D[a] = Σ_{i+j+k=a} w[i] * w*[j] * w[k],
    G[a,m] = 4096(a+1)(a+2)w[a+2,m] + 256(a+1)w[a+1,m]
                                      + (m²−64)w[a,m].

Then 64 S³ R has coefficients

    S² G[a,m] + 64 D[a,m].                                 (4)

The factor 4096 uses ∂t=8∂τ and the
spatial factor uses ∂x=∂θ/8. The cubic
extends through |m|=3M.

### Generate a candidate

On the first step take w[0] and w[1]
exactly from (1), multiplying the field
by S and the velocity by S/8. In the
variable X=exp(iθ), c=(X+X⁻¹)/2 and
i s=(X−X⁻¹)/2. The jth term of i h
has denominator dividing 2^(4j+1), so
these inputs are integers. At subsequent
starts take the exact previous end trace

    w_new[0] = Σ_a w[a],       w_new[1] = Σ_a a w[a].        (5)

For a=0,…,P−2 in order, compute D[a] on
the full range −3M,…,3M. For each |m|≤M
solve (4) equal to zero for w[a+2,m],
rounding to the nearest integer with ties
toward positive infinity. Every other
coefficient needed in (4) is already known.
No rounding is applied at joins.

### Bound the residual independently of the proposal

For a spatial array use |·|₁ for the sum
of absolute values over all m. Compute

    E₀ = Σ_{a=0}^{P−2} |S² G[a]+64 D[a]|₁,
    E₁ = S² (|G[P−1]|₁+|G[P]|₁),
    E₂ = Σ_{i+j+k≥P−1} |w[i]|₁ |w[j]|₁ |w[k]|₁.

All indices i,j,k run from 0 through P
in the last line. In E₀ include every
frequency of the cubic, even those with
|m|>M. The convolution triangle inequality
bounds the remaining cubic terms by E₂.
Using |τ|≤1 and √(16π)<8 gives the valid
uniform step bound

    F=8(E₀+E₁+64E₂)/(64 S³).                               (6)

For the reference radius let

    B=|w[0] * w*[0]|₁,       V=Σ_{a≥1} |w[a]|₁.

We have |W|≤(√B+V)/S since B bounds the
square at τ=0 after multiplying by S².
Require 13S−8V≥0 and (13S−8V)²≥64B.

### A second bound if a step is too expensive

Always calculate a refinement too. Keep
the same reference, μ and Y, with separate
upper bounds throughout. For 0≤a≤P−2 set

    J_a=ceil √( Σ_m [S² G[a,m]+64 D[a,m]]² ),
    J=Σ_{a=0}^{P−2} J_a lcm(1,…,P)/(a+1).

By spatial orthogonality, triangle inequality
in time and ∫₀¹τ^a dτ=1/(a+1), the mean of
‖R‖₂ over the step is bounded by

    F₂=8[J/lcm(1,…,P)+(E₁+64E₂)/P]/(64 S³).

All terms covered by E₁,E₂ have time degree
at least P−1. The integrated error argument
uses only the integral of ‖R‖₂ on the step
since the integrand is nonnegative. Thus we
can use F₂ in (2), with the same guarantee
through the entire step.

For this refinement allow two looser radius
levels if the first test fails. Use the
first available row, testing √B+V≤S times
the radius cap by squaring with sign checks.

| Radius cap | Growth factor in place of 9/8 |
| ---: | ---: |
| 13/8 | 9/8 |
| 7/4 | 6/5 |
| 2 | 4/3 |

For a cap C the operator norm in the energy
estimate is bounded by

    L=max(33/8, 3(C+1/256)²−33/8).

The exponent over the step becomes
x=(L/(2μ)−1/4)/8. In each row the factor
exceeds 1+x+x²/[2(1−x)]. Use separate
checks of these inequalities.

## Tests before scoring

Use standard Python only, no pilots or
input tables. Use exact integers and rational
numbers throughout. The analytic estimates
require proof review. The time and frequency
cutoffs, residual and endpoint margins
are untested. Keep misses including equality
on strict predictions. A failed hypothesis
leaves conclusions that depend on it open.

### Step and endpoint records

In `steps.csv` give 160 rows in order n.
Save n, B, V, E₀, E₁, E₂, J, the index
of the first passing radius cap (1 to 3)
and the coarse and refined upper bounds
on Y through the step. Store both in units
of 2⁻⁹⁶, rounding up each step after (2)
or its refinement with the corresponding
previous stored value. If no radius cap
passes use index zero and the largest factor
in the refined calculation for diagnostics.

Predict that the coarse estimate alone
passes, including cap 1 throughout and
strict error bounds below 1/256. Keep
both sequences even if a check fails.
Each bound is valid at a cut only if all
its own checks through that cut pass. Use
the smaller valid bound y at each cut, or
mark results needing y unresolved if neither
passes. The separate error challenge is
y<.001 at step 160.

In `endpoint.csv` save the traces at the
ends of steps 48 and 160 in order. Give
step number, m, A_m and U_m, where

    A=Σ_a w[a],       U=8Σ_a a w[a].

Use increasing m from −M through M at each
cut, 770 rows overall. Thus the field and
velocity coefficients are A/S and U/S.
Use zeros outside that range.

At the first cut predict

    Σ_m A_m < −S/64,       Σ_m (−1)^m A_m > S/64.          (7)

Then the first center has passed through
zero by continuity since the true field
is real at both centers with error at most
y. At the last cut predict

    −A_1 − Σ_{m=1}^{M+1} |A_{1+m}+A_{1−m}| > S/32.         (8)

This bounds the real part of −S W exp(−iθ)
below by S/32 using the cosine coefficients.
The true field still has positive real part
after multiplication by −exp(−iθ). A curve
confined to the open right half-plane has
zero winding, so the true winding is +1.

For the energy bound at step 160 compute

    C_m=Σ_k A_k A_{k−m},
    E_ref = (352/7) [
        Σ_m (64 U_m²+m² A_m²)/(128 S²)
        + Σ_m (S² 1_{m=0}−C_m)²/(4 S⁴) ].

Include the full support through 2M in
the second sum. This bounds E(W) by
orthogonality and 16π<352/7. For each
target T=.939 and T=.8 test

    E_ref + 4y² < T,
    16 E_ref y² < (T−E_ref−4y²)².

This tests (3) after squaring with positive
right side. Score the two energy forecasts,
(7), (8), the step hypotheses and the
error challenge separately.

### Check the proposed polynomials

Use `series.py` to supply both programs
with the same proposed w and the intermediate
D arrays through P−2. It can also supply
w[0] * w*[0]. All checks concern the exact
integers in the polynomials. No bound
depends on how good the proposal process
is at solving an equation.

Use packed integers for the spatial
convolutions. Encode a polynomial on
−k,…,k with the coefficient at m multiplying
base^(m+k). Multiplication gives precisely
the required shift for the larger support.
Use base 2³²⁸ for generation. Verify the
input bound 2S. For each cubic coefficient,
two spatial indices and two time indices
determine the remaining indices, so

    |D[a,m]| ≤ (P+1)² (2M+1)² (2S)³ < 2³²⁴.

The analogous quadratic bound is smaller.
Thus signed coefficients are unambiguous.
One may add half the base in every position
of the product before extracting ordinary
digits and undo the shift locally. This
works also when the packed integer itself
is negative. Use the same size argument
for packing inputs. Add exact controls on
short signed arrays including coefficients
of magnitude 2S, comparing packed products
with ordinary coefficient sums.

* In generation form w times its conjugate
  first, then multiply by w. The driver
  uses the resulting integers to compute
  the step bounds. Check all joins and
  launch coefficients. Expand powers of c
  by binomial coefficients. For E₂ subtract
  low degrees from the cube of the total.
  Round positive rational error bounds up
  by integer division.
* The independent checker in **detailed**
  mode treats the supplied w as untrusted.
  Reject nonintegers, incorrect ranges or
  coefficients beyond the bound. Rebuild
  (1) by repeated multiplication by c.
  Verify w[0], w[1] at launch and at all
  subsequent joins by (5), and the two
  endpoint traces against storage. Form
  the entire required D independently, using
  base 2³³⁶, squaring w first, then multiplying
  by its conjugate. Check the intermediate
  cubic arrays and (4) in every spatial
  mode through the full cubic support, at
  time degrees 0 through P−2. Require the
  residual in the retained modes to meet
  the stipulated rounding rule. Independently
  verify B,V,E₀,E₁,E₂,J, summing high
  degree triples directly. Check integer
  square root ceilings by adjacent squares.
* In both default and detailed mode the
  checker audits the saved step bounds
  using fractions, including the choice of
  cap, exponential upper bounds and the
  rounding at each step. Test all stored
  endpoint claims independently, using a
  direct sum of products for C. Check row
  counts, order and headers. The default
  check relies on the stored residuals
  and traces. **The certification requires
  the detailed check.** A disagreement
  leaves the affected conclusion open.

The largest spatial array has 1,153 entries.
Each pass uses several tens of thousands
of multiplications of packed integers with
up to about 260,000 bits per factor. Expect
minutes on one CPU for generation and the
full check. The default check only needs
the two small tables.
