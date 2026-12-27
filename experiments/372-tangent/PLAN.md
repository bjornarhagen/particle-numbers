# 372 · A kick with zero linear projection

[366](../366-escape/) decides whether the
one-turn dip keeps its turn if the launch
has enough motion in one growing direction.
What can we see when that projection is
**exactly zero**?

## Predictions

Use the continuous damped wave, exact dip Q
and state norm of [366](../366-escape/PLAN.md#predictions).
Take Q(0)=a positive real at the shortest arrow,
with winding +1. Fix any damping γ>0 and set

    D_s Q = iQ+sQ′,          s real.

These are tangents to changes of overall phase
and spatial position. Start at Q and give the
wave velocity ε D_s Q or its negative, ε>0.
Take ε sufficiently small for the fixed s and γ.

| Velocity direction | Final winding |
| --- | ---: |
| iQ+Q′ or its negative | +1 |
| iQ−Q′ or its negative | 0 |

Thus reversing the whole kick preserves the answer
in these examples. Reversing just the translation
part changes it. **Neither kick has any linear
projection onto the growing motion.** We predict
that one quadratic in s decides every such case
apart from its two roots. Each time the final
count is zero, the first zero occurs at

    τ = (2/λ) log(1/ε)+O(1).

The coefficient is twice that for the inward
kicks of [359](../359-kicks/), with λ the same
growth rate and log natural. When the answer
is +1 we predict no zero at any time.

We give the same sign predictions for launching
the shape Q±ε D_s Q at rest. This changes the
shape along a straight line. An exact phase
rotation and shift would simply give another
stationary wave. We include mixtures of position
and velocity, a measurement rule for the two
velocity components and a tolerance for small
initial errors below. We use the mode estimates
of [369](../369-mode/). No pilots or input tables.

## The first surviving term

Use real inner products on complex fields, and
write the displacement as w=u−Q. With M and
p as in 369 we have

    w_tt+γw_t+Mw=F₂(w)−|w|²w,
    F₂(w)=−2(Q·w)w−|w|² Q,
    Mp=−σ²p,      ‖p‖₂=1,      Re p(0)>0,
    λ=(√(γ²+4σ²)−γ)/2,        μ=λ+γ.

Differentiating the stationary equation along
exp(it)Q(x+st) gives M D_s Q=0, so D_s Q is
orthogonal to p. Taking the second derivative
gives

    M D_s² Q=2F₂(D_s Q),      D_s² Q=−Q+2s iQ′+s²Q″.

These are identities on the exact ring. Define

    A=⟨p,Q⟩,       B=⟨p,iQ′⟩,
    J(s)=−⟨p,D_s² Q⟩ = (1+(1+σ²/2)s²) A−2sB.              (1)

Indeed MQ=2|Q|²Q gives ⟨p,|Q|² Q⟩=−σ²A/2
by integration by parts. Use Q″=(|Q|²−1)Q.
In particular

    ⟨p,F₂(D_s Q)⟩ = σ² J(s)/2.

## A sign rule for small disturbances

For fixed real c,b with c²+b²>0 take initial
data in displacement and velocity coordinates,

    U(0)=ε(c D_s Q,b D_s Q)+ε²X,

where X is a bounded state in H¹×L², possibly
depending on ε. Let α be the functional of 366.
The coefficient that decides the sign is

    ζ = α(X)+σ² J(s) I(c,b)/(2(λ+μ)),
    I(c,b)=∫₀^∞ exp(−λt) g(t)² dt,
    g(t)=c+b(1−exp(−γt))/γ.

The integral is strictly positive since g cannot
vanish identically. By elementary integration,

    I(c,b)=c²/λ+2cb/σ²+2b²/[σ²(λ+2γ)].

Thus for X=0 the answer depends on J(s) alone
whenever this quadratic is nonzero. In particular
the pure shape coefficient is μJ(s)/(2(λ+μ)),
and the pure velocity coefficient is
J(s)/[(λ+μ)(λ+2γ)].

For the general statement require |ζ| bounded
below by a fixed positive constant. Positive ζ
will keep the turn, and negative ζ will give the
stated delay followed by a final count of zero.
We leave the case ζ=0 open.

### Wait until the quadratic effect is visible

Write S(t) for the linear motion in 366.
The first-order state without its factor ε is

    Z(t)=(g(t)D_s Q,g′(t)D_s Q),

since g″+γg′=0. Thus ‖Z(t)‖≤C for some fixed
C. All bounds below can be taken uniform for
bounded c,b,s,X at fixed γ. Take

    t₁ = 3 log(1/ε)/(2λ),    ε² exp(λt₁)=√ε.

We claim throughout 0≤t≤t₁ that

    ‖U(t)−εZ(t)‖ ≤ K ε² exp(λt)                             (2)

for a fixed sufficiently large K. Assume this
up to time t. Then ‖U‖≤Cε+K√ε≤1 for small ε.
Use the [integral equation of 366](../366-escape/PLAN.md#follow-the-departure-from-the-dip)
with the full nonlinear force F(w)=F₂(w)−|w|²w.
The bounds there are ‖S(t)‖≤C₀ exp(λt) and
‖F(w)‖₂≤4‖U‖². Dividing by ε² exp(λt) gives

    ‖U(t)−εZ(t)‖ / (ε² exp(λt))
      ≤ C₀‖X‖ + 8C₀ ∫₀ᵗ [C² exp(−λr)+K² ε² exp(λr)] dr
      ≤ C₀‖X‖ + 8C₀(C²+K²√ε)/λ.

Choose K larger than twice the bound for the
terms independent of ε, then decrease ε. The
strict improvement proves (2) by continuity.
In particular no zero can occur up to t₁,
since ‖w‖∞≤‖U‖ tends uniformly to zero here
and |Q|≥a>.19.

Applying the functional

    α(w,v)=⟨p,v+μw⟩/(λ+μ)

to the integral equation gives

    exp(−λt) α(U(t)) = ε² α(X)
        + ∫₀ᵗ exp(−λr) ⟨p,F(w(r))⟩ dr /(λ+μ).

Replace F(w(r)) by ε²g(r)² F₂(D_s Q). The
error in L² is at most a fixed multiple of

    ε³ + ε³ exp(λr) + ε⁴ exp(2λr).

Indeed the cubic term at εZ costs O(ε³).
The force difference estimate of 366 multiplies
the right side of (2) by at most
9(Cε+Kε² exp(λr)). After weighting and
integrating to t₁ the error costs

    O(ε³(1+t₁)+ε⁴ exp(λt₁)) = O(ε^(5/2)).

Extending the leading integral to infinity
costs O(ε² exp(−λt₁)) by bounded g. Hence

    α(U(t₁)) = ζ√ε + O(ε),      ‖U(t₁)‖=O(√ε).

Apply 366 starting here with size parameter
√ε and projection bounded below in magnitude
by a fixed positive multiple of √ε. This proves
the sign rule. For negative ζ the time remaining
to the first zero is log(1/ε)/(2λ)+O(1).
Adding t₁ gives the claimed coefficient 2/λ.
As in 366 we give no bound on the constant
error and no conclusion on the first contact
being simple.

The same two limiting motions of 366 apply on
the clock centered at

    [2 log(1/ε)−log|ζ|]/λ.

Indeed the clock from t₁ with offset
log(1/|α(U(t₁))|)/λ differs from this one by
O(√ε). Use convergence on bounded time intervals
in 366 and uniform continuity of each limiting
motion there.

For a check on the cancellation, start at rest
at exp(iε)Q(x+sε). This has c=1, b=0 and
X=(D_s²Q/2,0)+O(ε) in state norm. Thus
α(X)=−μJ(s)/(2(λ+μ))+O(ε). The leading
signal cancels, as it must for this stationary
solution.

## Locate the two sign changes

For the inner products in (1), use the
[line formulas in 369](../369-mode/PLAN.md#an-elementary-model-on-the-line)
at the exact k of the dip. To keep b free for
the launch, put

    k=a/√2,    b₀=√(1−3k²),    d=b₀/√2,
    T=tanh(dx),    S=sech(dx),
    q=exp(ikx)(a+i b₀ T),       φ=exp(ikx) S(1+i h T),
    h=−6kd/(3d²+y),       y²+(1+k²)y=3d⁴,    y>0.

Write Φ=Σ_n φ(x+nL)=βp+Y for the periodized
function with L=8π. By 369 we have .99<β<2
and ‖Y‖₂<16·10⁻⁶. Normalize the quantities
of interest by putting

    A₁=βA/π,       B₁=−βB/π,       C₁=(1+σ²/2)A₁,
    P(s)=βJ(s)/π=A₁+2B₁s+C₁s².                             (3)

On the line the corresponding integrals give

    A₀= ∫_ℝ φ·q dx /π = (a+b₀ h/2)/d
                       = 2ky/[b₀(3d²+y)],
    B₀=−∫_ℝ φ·i q′ dx /π = kA₀+b₀/2.

Indeed ∫ S dx=π/d by substituting T then
integrating 1/√(1−T²). Also ∫ S T² dx and
∫ S³ dx each equal half of ∫ S dx by integrating
(ST)′=d S(1−2T²). Use i q′=−kq−b₀d S² exp(ikx).

### Control the errors across the seam

Extend Q periodically to the line. For either
Q or iQ′, integrating against Φ on the ring
equals integrating against φ over the line.
We claim

    ∫_ℝ |φ| max(|Q−q|,|Q′−q′|) dx < 8·10⁻⁶.                 (4)

Use the estimates of [369](../369-mode/PLAN.md#transfer-to-the-ring).
On 0≤x≤L/2 both differences are bounded by
10⁻¹³ exp(√2 x). Indeed for the derivative
integrate the acceleration error, at most
2|Q−q|, and add the initial error below 10⁻¹³.
The sinh estimate there gives 10⁻¹³ cosh(√2 x).
As |φ|≤3 exp(−dx) and exp((√2−d)L/2)<10⁴,
the integral on |x|≤L/2 costs at most

    26 · 3 · 10⁻¹³ · 10⁴.

For L/2≤x≤L put z=L−x and f(u)=1−tanh(du).
Both differences between q at x and −z and
between their derivatives there are bounded by

    10⁻⁵ + 2[f(x)+f(z)].

For q this follows from the phase comparison
in 369. For q′ use the formula above,
sech²(du)≤2f(u) and k+2b₀d<2. By periodicity
add at most 6·10⁻⁶ for Q and Q′ at −z from
the central bounds since exp(√2 L/2)<6·10⁷.
With E=exp(−dL)<4·10⁻⁸, we have

    exp(−dx) f(z) ≤ E,       exp(−dx) f(x) ≤ 2E√E.

Use symmetry for negative x. Thus the region
L/2≤|x|≤L contributes at most

    26 · 3 [(10⁻⁵+6·10⁻⁶)√E+2(E+2E√E)].

Both profiles and derivatives have magnitude
below one. For q′ use k+b₀d<1. For Q′ the
quantity |Q′|²−(1−|Q|²)²/2 is constant by
the equation, so the largest speed in x is
at the minimum radius with |Q′(0)|<1 by 369.
Thus the rest costs at most 12E/d. The sum
proves (4).

The inner products with Y cost at most
16·10⁻⁶ times √26 for Q and times 1.6
for iQ′ since ‖Q′‖₂²≤2E*<2.5 by
[355](../355-dip/). Adding (4) and dividing
by π>25/8 gives

    |A₁−A₀| < .000030,       |B₁−B₀| < .000012.             (5)

### A quadratic test with explicit coefficients

Take the following previously proved bounds
from [355](../355-dip/) and [369](../369-mode/).

    k ∈ [151566170,151566898] / 2³⁰,
    y,σ² ∈ [.450798566,.450814567].

The interval for σ² from 369 also contains y
because |y−y₀|<4·10⁻⁷ at the midpoint
estimate y₀ used there. For each constant
below write subscripts − and + for lower
and upper bounds. Compute the endpoints of
d²=(1−3k²)/2 exactly. For b₀=√(2d²) round
the endpoints outward to billionths.

Use interval arithmetic in the last expression
for A₀ with 2ky in the numerator. Divide
the lower numerator by the upper denominator
and vice versa. Use these A₀ bounds in
kA₀+b₀/2 for B₀. Widen by the respective
errors in (5) to obtain bounds A₋,A₊ and
B₋,B₊ for **A₁,B₁**. Multiply the A₁
interval by the interval for 1+σ²/2 to
get C₋,C₊ for C₁. Use exact rational
arithmetic after the rounding of b₀.
These give

    .06 < A₁ < .08,    .49 < B₁ < .50,    .07 < C₁ < .10.

Thus P(1)>.98 and P(−1)<−.80. For s≥0
we always have P(s)>0. For negative s set
z=−s and bound

    L(z)=A₋−2B₊z+C₋z² ≤ P(−z) ≤ A₊−2B₋z+C₊z²=H(z).

All three quadratics are positive at z=0
and for sufficiently large z and negative
at z=1. Thus there are two positive roots
z₁<1<z₂ of P(−z). The smaller roots of
L,H in that order enclose z₁. The larger
roots of H,L in that order enclose z₂.
In particular the exact tangents with X=0
lose their turn for −z₂<s<−z₁ and keep
it for s strictly outside [−z₂,−z₁].
There are no conclusions at the two roots.

## Which velocity was given?

For a velocity exactly of the form

    v=r iQ+t Q′

measure ⟨v,iQ⟩ and ⟨v,Q′⟩ on the ring.
These are the two signed momenta at launch.
They equal the Gram matrix of iQ,Q′ times
the column (r,t). The Gram matrix lists
all four inner products of these two known
fields. It is invertible since Q′ has a
nonzero radial component somewhere and iQ
is everywhere tangential to the circle of
radius |Q|. Solve for the two weights.
If r≠0 use ε=|r| and s=t/r. The overall
sign of r drops out. For r=0 and t≠0 take
ε=|t|. The pure translation then keeps its
turn by the same proof with D_s replaced by
∂x and J replaced by its positive leading
coefficient. At zero velocity Q stays at rest.

This uses a prior restriction on the shape
and velocity of the launch. Two momenta alone
cannot detect an arbitrary extra velocity in
the p direction since it is orthogonal to
both tangents.

### How much error can we allow?

For a concrete test use γ=1/2, positive ε
sufficiently small, and either a pure shape
or pure velocity change, with either overall
sign. Thus (c,b) is (±1,0) or (0,±1). Allow
any extra state ε²X with ‖X‖≤1/32. Suppose
an estimated slope s₀ has certified error
|s−s₀|≤.01 for the leading tangent. This
bound must include any bias in that estimate
from X. For instance, for velocity data the
two added momenta are O(ε²), so an exact
Gram solve perturbs the slope by O(ε) for
bounded slopes. The test below only uses the
bound on the slope, however obtained.

If P(s)>1/4 throughout that interval, predict
survival. If P(s)<−1/4 throughout, predict
loss. Indeed |J|>25/64 since π>25/8 and β<2.
The two multipliers of J in the pure cases
both exceed 1/4, since μ>λ and λ<1/2.
Also |α(X)|≤3/32 by 366. As
25/256>3/32, the sign of ζ is fixed with a
uniform gap. In particular the two directions
in the opening table still give opposite
answers with both allowances. An uncontrolled
error of order ε outside the two tangents
could dominate this quadratic effect.

## Checks and challenges before scoring

Use standard Python integers and fractions.
Use only the stated previous bounds, with no
input tables or pilots. Require agreement on
all fields, row counts and order. Keep each
missed forecast. Any disagreement or unresolved
comparison leaves the affected result open.
The wave, integration and limiting arguments
require proof review.

Check the formula for I by comparing the three
coefficients in c,b with the direct integral
after expanding g in powers of exp(−γt).
Use σ²=λ(λ+γ). After multiplying each difference
by γ² λ(λ+γ)(λ+2γ) the result is a homogeneous
polynomial of degree at most four. Use integer
polynomial coefficients in the driver and the
five ratios γ/λ=1,2,3,4,5 at λ=1 in the checker.
Also verify the reduction of A₀ by clearing
denominators with a/d=2k/b₀ and b₀²=2d².
Check the error sums and elementary margins
in (4) and (5), the three coarse coefficient
intervals, both signs at ±1, and the numerical
comparisons for the tolerance. Use the bounds
.141<k<.142, .685<d<.686 and b₀<1 of 369.

### How narrow are the transition intervals?

In `thresholds.csv` save two rows, for z₁ then
z₂. Save the index 1 or 2, the lower and upper
endpoints of the root enclosure from L,H
rounded outward to millionths as integers,
and their integer difference. Require strict
ordering within and between the brackets,
the first in (0,1) and the second above one.
Predict the first inside (.07,.08) with width
below .0001 and the second inside (11,12)
with width below .02. Use the rounded brackets
for all these tests.

The driver takes integer square roots with
at least 160 fractional bits to enclose b₀
and to use the quadratic formula. Recognize
exact squares and tighten unclear comparisons.
The checker verifies b₀ by integer bisection
and tests both root roundings by quadratic
signs at adjacent millionths on the relevant
side of one.

### Which slopes can we identify?

Take nominal slopes s₀=m/16 for every integer
m from −256 through 256 in order. Compare two
rules.

* **Exact launch.** Use s=s₀ and X=0. Require a
  strictly positive lower bound for P or a
  strictly negative upper bound to conclude.
* **With errors.** Use the .01 and 1/32
  allowances and the strict cutoffs ±1/4.

Use the interval coefficients even for the
exact launch. For a given slope take the least
and greatest P allowed by independently varying
A₁,B₁,C₁ in their intervals. With errors take
also the extremes over the whole slope interval.
Keep all four extrema as exact reduced fractions.
The driver splits at s=0 if necessary and uses
the two bounding quadratics on each side.
For s≥0 all lower coefficients go together,
and likewise all upper coefficients. Test
endpoints and all vertices inside the relevant
pieces. The checker instead uses all eight
coefficient corners and completes the square
for each to find extrema over the full interval.

In `directions.csv` save 513 rows with m, the
lower bound, upper bound and decision for the
exact launch, then the corresponding three
fields with errors. Use +1 for survival, −1
for loss and 0 for undecided. Require the
second interval to contain the first and
each conclusive second decision to agree with
the first. Require the predicted signs for
m=±16 with or without errors.

Predict at most one undecided exact setting.
With errors predict more than 300 survival
decisions, more than 160 loss decisions and
between 10 and 30 undecided inclusive. Predict
survival at m=0 under the exact rule and no
decision there with errors. The cutoffs test
the sufficiency of these bounds. An undecided
case does not establish a change in outcome.
