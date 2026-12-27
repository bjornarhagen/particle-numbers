# 323 · Which side gets the instant of change?

[320](../320-moving/) found short intervals with a new set
of answers. Can we follow the entire change through each
of the four boundaries? Two thresholds seem natural from
the limiting wave. We predict that both give the **wrong
location** at every sufficiently late cycle. We also test
which counts remain possible at the exact instants of change.

## Predictions and competing explanations

Use the original wave U in [299](../299-transient/) on the
8π ring, with initial field 1 and initial velocity

    i [2 sin(x/4) + sin(x/2)].

Add iP_x for smooth real periodic P leaving every launch
coefficient through any fixed finite d≥2 unchanged. Choose
the time T first. Then take any sufficiently small positive
ceiling on (mean |P|³)^(1/3), at most 2⁻⁴². This ceiling
can depend on T. Each answer can use a different P with no
peak limit. The sets below concern defined winding. A zero
is also possible at these times and each launch eventually
keeps −1 by [293](../293-forecast/).

Take either root c=a,b of J in [312](../312-regions/).
Put θ=(2π+T)/4 modulo 2π, α=1/4 and ρ=√(15/16). In each
cycle of length 8π take T* with θ=c for σ=+1 or θ=c+π
for σ=−1. We predict these exact sets **throughout a
fixed small neighborhood** of each T* in every sufficiently
late cycle. We give no starting cycle or numerical radius.

Use p=x₀(T), the original upper crossing near 2π. Evaluate
at p the coefficients of 299

    X_j(r)=p+j(T−r),                       j=±1,
    L_j=−j ∫₀ᵀ Re U Im U(r,X_j(r)) dr,
    Q_j=−j exp(αT)/2 ∫₀ᵀ exp(−αr) Re U(r,X_j(r)) dr.

The product uses the displayed arguments for both factors.
Abbreviate

    A=Re U_x(T,p),    B=Im U(T,p),
    l=L_σ,    N=L_{−σ},    q=Q_σ,    M=Q_{−σ}.

Define two thresholds, each only in the indicated neighborhood

    σ=+1     P₀(T) = l²/[4(A−N²/(4M))],
    σ=−1     P₁(T) = [(l−N)²+4M(Bl−A)]/[4(A−NB+MB²)].

| Angle at T* | Test at T | Defined windings |
| --- | --- | --- |
| c | q≤0 | Every integer |
| c | 0<q≤P₀(T) | Every integer ≥−1 |
| c | q>P₀(T) | −1, 0, +1 |
| c+π | q<P₁(T) | Every integer ≤−1 |
| c+π | q≥P₁(T) | Every integer |

Near c+π this includes q=0 strictly inside the last row.
In each neighborhood q passes through zero and its indicated
threshold exactly once. The order depends on the slope of J.

* **Does a zero coefficient leave a restriction?** At q=0
  near c the limiting rule for bounded pulses can still
  prevent clockwise loops. We predict every integer because
  an arbitrarily small preliminary change can make q negative.
* **Does mere contact count?** At P₀ or P₁ the velocity just
  touches zero in the relevant test. One could predict only
  three counts at P₀ or only negative counts at P₁. We predict
  the larger set at each equality. These predictions and the
  preceding one use a new signed integral tested below.
* **Could the limiting thresholds suffice?** For bounded q
  the limits are p₀=L²/ρ and p₁=(L−1/4)/ρ with L<0 from
  320. We predict P₀>p₀ and P₁>p₁ for bounded q.
  Thus at q=p₀ we get all integers ≥−1, and at q=p₁ only
  negative integers. The latter differs from the prediction
  at exact equality with the moving threshold.

The earlier signs, slow mode and root enclosures informed this
plan. No pilot on the new integral or controls.

## Follow the thresholds

By [316](../316-boundary/) and 320, A→ρ/4 and B→ρ.
Write D=p−2π and s=T−T*. In the corresponding neighborhood

    q=−σ exp(αT) I/2,
    I=∫₀ᵀ exp(−αr) Re U(r,4ξ−r) dr,      ξ=c+(s+σD)/4.

For σ=−1 this uses reflection. Uniformly for small fixed |s|,
I and its T derivative approach J(c+s/4) and J′(c+s/4)/4.
The opposite M has sign σ and magnitude bounded below by
a fixed positive multiple of exp(αT). Both l,N are O(T).
In fact l approaches a continuous function of s with value
L<0 at s=0. Subtract the limiting twist as in 320. The
product difference is uniformly integrable by 316 and the
endpoint cosine tends to −1 uniformly since p→2π. Thus l
is bounded and strictly negative after shrinking the fixed
neighborhood. Both shifted images of the pulses miss the
two crossings since the residues avoid 2πℤ.

The thresholds are bounded, P₀ strictly positive and P₁
strictly negative, uniformly away from zero. Their derivatives
are O(1+T) or smaller. Indeed A,B have bounded derivatives
and l,N have derivatives O(1+T) by differentiation under
the integral. Use M′=O(exp(αT)) and divide the expression
for P₁ by M first. To justify the field regularity, iterate
the linear energy estimate of [170](../170-settle/) on
spatial derivatives through order three. A uniform Hʲ bound
on U, j≥1, bounds U+(1−|U|²)U in Hʲ by the product rule
and one-dimensional embedding. Applying the estimate with
this forcing differentiated j times gives uniform Hʲ⁺¹
for U and Hʲ for U_t. Start with the physical energy and
smooth data. In particular U_x,U_t,U_xx,U_xt are bounded.

At s=0 the limit of I′+αI is J′(c)/4≠0. By continuity
and uniform convergence this expression keeps the sign
of J′(c) and stays bounded away from zero on a small
neighborhood. Thus q, and q minus its threshold,
are strictly monotone with derivative of order exp(αT) and
sign −σ sign J′(c). Their values have opposite signs at the
two ends of the neighborhood for large cycles. This proves
the unique passages. Bounded q requires s→0 as in 320.
The full time width between q=0 and q=P₀(T) is asymptotic
to 8p₀ exp(−αT*)/|J′(c)| by the mean value theorem.

## Decide all strict cases at finite T

At the upper crossing let f,g be the two incoming displacements
in order σ,−σ. Use the height and real spatial slope

    H=B+f+g,        V=A+lf+qf²+Ng+Mg².

By [306](../306-pair/) and 320, strict inequalities on a
closed half-plane of heights pass to all allowed launches
when the signed quadratic part is positive definite. The
margin divided by 1+f²+g² stays positive by compactness
and the behavior at infinity. Choose the spatial windows
and then the ceiling at fixed T. This absorbs both the
height error and the slope error of (1) in 306, including
arbitrarily tall peaks. Reflection negates H,V together
after exchanging and negating the displacements. Only U
needs the symmetry. The real part keeps its sign outside
the two windows.

We use the following consequences of the closed-arc counts
and the pulse construction in 320.

* Strict V>0 on H≤0 in the upper window forces winding
  ≥−1 by counting the negative imaginary ray there and the
  positive ray below. Strict V<0 there forces winding ≤−1.
  Strict V>0 everywhere allows only −1, 0, +1.
* Positive slope below zero paired with negative slope
  above makes any number of counterclockwise loops. Reverse
  the slope signs for clockwise loops. Each is a construction
  at fixed T using two strict test points, smoothing and
  centering the profiles as in 299. This part also works
  about any fixed smooth preliminary wave sufficiently
  close to U at fixed T, without reflection.

### Near c

If q<0, M>0 gives both loop directions. Suppose q>0.
On H≤0, l<0 gives

    V ≥ A−lB+(N−l)g+Mg² ≥ A−lB−(N−l)²/(4M)>0.

The unconstrained minimum is A−N²/(4M)−l²/(4q).
For q<P₀ it is negative and necessarily above zero in
height. Large negative g alone gives positive slope below,
so the entire set ≥−1 occurs. For q>P₀ the minimum is
positive. The three permitted counts occur by flipping
neither, one or both crossings as in 306. In fact this
attainment works also at q=P₀. Use only g above and the
reflected path below since A−N²/(4M)>0, and center the
bounded pulses by the rectangle argument of 320.

### Near c+π

Here M<0. Put C=A−NB+MB² and E=l−N+2MB, so C<0.
On H=0 substitute g=−B−f. Then

    V=C+Ef+(q+M)f²,       P₁=E²/(4C)−M.

At q=P₁ this has maximum zero at f₀=−E/[2(P₁+M)],
g₀=−B−f₀. We have f₀=−B+O((1+T)/|M|), and at this point
both partial derivatives of V equal

    λ=l+2P₁ f₀ = 2A/B−l+o(1)>0.

Thus on the whole plane the quadratic for q=P₁ equals
λH+P₁(f−f₀)²+M(g−g₀)². Decreasing q makes V strictly
negative on H≤0 because f₀≠0. This proves the exclusion.
The origin gives positive slope above, and large negative
g gives negative slope below, permitting every clockwise
loop count even at equality. Increasing q above P₁ makes
V positive at the same boundary point, hence also just
below zero in height. Large positive g gives negative
slope above. Both directions now work, even at q=0.

### How much depends on the signs?

Both measured L are negative. This places the unconstrained
minimum near P₀ strictly above zero in height. More generally
its limiting height at that passage is ρ[1−1/(2L)]. For
0<L<1/2 the minimum would be below zero. Just below P₀
the small negative region would then allow extra clockwise
loops and the flips in 320 would give every integer ≤+1.
For L>1/2 the minimum is above again. At the partner
passage P₁ tends to a negative number only for L<1/4.
These are comparisons of the quadratic tests. Neither
positive-L case is a prediction for this wave.

## The smaller shift due to the slow mode

Write the expansion in 316 as

    U(T,x)=−ρ exp(−ix/4)+z(T)F(x)+O(exp(−T/5)),
    z(T)=C₇₂ exp(−β(T−72))/(2ν‖φ‖²)<0,
    F(x)=(1+t)/2+(t−1)exp(−ix/2)/2,
    t=(√229−15)/2,      β=1/4−√((√229−15)/16).

The remainder holds in H¹. Its first derivative is o(|z|)
uniformly. Indeed split the spatial Fourier sum at index
K near exp(T/15). Cauchy–Schwarz bounds the derivative
sum up to K by O(√K exp(−T/5)) and the rest by O(K^(−5/2))
using the uniform H⁴ bound. Both are O(exp(−T/6)), and
β<.16. Since D=O(|z|), Re F_x(2π)=Im F(2π)=0, and
the corresponding derivatives of the twist slope and
height vanish there,

    A=ρ/4+o(|z|),        B=ρ+o(|z|).

For bounded q the argument ξ differs from c by O(exp(−αT)).
Changing ξ to c in the finite integral for l costs
O(T exp(−αT)). As in 320 the endpoint cosine is −1
up to O(D²) on the original ray. The remaining change
l−L is the integral from T to infinity of the product
minus its twist value on the reflected ray, up to o(|z|).
Indeed reflection for σ=−1 cancels the sign of l, and we
can first use the fixed ray 4c−r for this tail.

At r=T+u its position is σ2π−u+O(|z(T)|) modulo 8π,
since s=−σD+O(exp(−αT)) by 320.
The coefficient of z(r) in the product Re U Im U is
Im(−ρ exp(−ix/4)F(x)). On that limiting ray it equals

    σρ [(1+t)cos(u/4)+(1−t)cos(3u/4)]/2.

The remainder in the tail is O(exp(−T/5)) after integration.
Integrating the cosines against exp(−βu) gives

    D₁=β[(1+t)/(β²+1/16)+(1−t)/(β²+9/16)]/2>0,
    l=L+σρD₁ z(T)+o(|z|).

Terms polynomial in T divided by M are o(|z|). Thus

    P₀=p₀+(−2L D₁)|z(T)|+o(|z|),
    P₁=p₁+D₁|z(T)|+o(|z|).

Both shifts are positive. In time, the separation between
each nominal passage and its true passage is asymptotic
to 8 times its displayed shift coefficient times
|z(T*)| exp(−αT*)/|J′(c)|. Use the derivative of q
between the passages and s→0. This is of smaller order
than the widths in 320.

## Can an arbitrarily small preparation break equality?

Test the new integral

    W(c)=∫₀^∞ exp(−r/2) Re U Im U(r,4c−r) dr.

Predict W(c)≠0 at each root. We do not assume its sign.
At fixed T first perturb the primitive by η sin(k(x−X)),
where X=p+σT and k=m/4 with integer m>d. Keep X fixed
as η changes. Use a dot for differentiation in η at zero.
All coefficients now follow the upper real crossing of
the preliminary solution. This is legitimate by the
finite-time smooth dependence and simple-root argument
of [309](../309-clock/). We can make the preliminary
primitive use less than half any given ceiling.

### First variation along the two rays

Write Y=exp(αr) times the field variation at fixed x.
It solves the equation of 309 with matrix

    R=(17/16−|U|²)I₂−2UUᵀ,

viewing U as a real vector. Write e₂=(0,1),
S(y)=sin(k(y−X)), and

    Y₀(r,x)=e₂ [S(x+r)−S(x−r)]/2.

For each fixed T, uniformly on [0,T],

    Y(r,x)=Y₀(r,x) − (1/(4k)) Σ_{j=±1} cos(k(x+jr−X))
                 ∫₀ʳ R(v,x+j(r−v))e₂ dv + O_T(k⁻²).             (1)

Indeed integrate the zero-data wave response to RY₀
once by parts in space. The endpoint sign j matches
the free-wave sign j, giving the minus sign for both
cosines. The other free-wave sign at each endpoint gives
phase k(x+j(r−2v)−X). Integration by parts in v gains
another 1/k there. For the interior integral containing
the spatial derivative of R, integrate again in space.
These remainders are O_T(k⁻²).
The displayed correction is a sum of fast spatial phases
times coefficients bounded with their first spatial
derivatives by O_T(1/k). One more response to it gains
another 1/k by integration by parts. The integral
inequality in 309 then bounds the full remainder.

In what follows take k large **after fixing T**. Write

    err = O((1+T)⁴/k) + O_T(k⁻²).

Only the first constant must be uniform as T increases.
This notation permits different remainders in each use.
Put d_j=j exp(−αT)S(p+jT)/2. Equation (1) gives

    ṗ = O((1+T)exp(−αT)/k) + O_T(k⁻²),
    Ḃ = d_σ+d_{−σ} + err,
    Ȧ = l d_σ + N d_{−σ} + err,
    dot L_j = 2Q_j d_j + err.                                  (2)

For ṗ use the implicit derivative and the zero real part
of Y₀. For Ȧ differentiate the original wave integral
in x at its two endpoints, avoiding any differentiation
of the remainder. Its real contribution is

    exp(−αT)/2 Σ_j j ∫₀ᵀ [R(r,X_j(r))Y(r,X_j(r))]₁ dr.

The stationary argument of Y₀ gives L_j d_j since
R₁₂=−2 Re U Im U. In dot L_j it gives
−S(p+jT)∫ exp(−αr) Re U dr/2=2Q_j d_j.
The other argument in each integral sweeps at speed two,
costing O((1+T)/k) by one integration by parts using
bounded first derivatives of U. The correction in (1)
costs at most O((1+T)²/k) plus O_T(k⁻²). Terms from moving
the crossing use ṗ and the bounded field derivatives.

For q only the real variation enters. In (1) along X_σ
the cosine for j=σ is exactly one. The other cosine
integrates to O_T(1/k) before its 1/k factor. Switching
integration order in the stationary term gives

    ∫₀ᵀ exp(−2αr) Y₁(r,X_σ(r)) dr
      = (1/k) ∫₀ᵀ [exp(−2αr)−exp(−2αT)] Re U Im U(r,X_σ(r)) dr
        + O_T(k⁻²),

where Y₁ means the first real coordinate. The factor uses
−R₁₂/(8α)=Re U Im U. The right-hand integral without
1/k tends to σW(c) as T increases on bounded q passages,
using reflection and dominated convergence. Moving p in
the weighted integral contributes O(ṗ) before multiplication
by exp(αT). The same calculation on the opposite ray has
a bounded stationary cosine. Consequently

    dot q = −exp(αT)[W(c)+o(1)]/(2k) + err,
    dot M = O(exp(αT)/k) + err.                                (3)

The o(1) refers to late cycles. Thus at q=0 near c choose
a sufficiently late cycle, then large k and a small signed
η making the new q negative. The opposite coefficient
remains positive. Both loop directions follow.

### The cancellations at the other two contacts

At q=P₀ use the minimum point
(f₀,g₀)=(−l/(2q),−N/(2M)). At q=P₁ use the boundary
maximum point above. In each case f₀ is bounded away
from zero and bounded, g₀=O((1+T)/|M|). Both derivatives
of V in f,g equal the same λ, zero at the minimum.

For P₀ keep the two test displacements fixed as η changes.
For P₁ keep f₀ fixed and change g so H=0. The derivative
of V on this test in either case is

    Ȧ + f₀ dot l + g₀ dot N − λḂ + f₀² dot q + g₀² dot M.

By (2) the first four terms sum to err, since the
coefficient of d_σ is l+2qf₀−λ=0 and that of d_{−σ}
also vanishes. By (3) the last two give a nonzero
derivative if W(c)≠0. Indeed the g₀² term is negligible
and exp(αT) dominates every polynomial in T. Choose T
late first and then k sufficiently large to absorb even
the T-dependent remainder.

At P₀ choose the sign of η making V negative while the
height stays positive. At P₁ make V positive at H=0
and hence at some H<0. All the complementary strict
test points persist. Add the narrow pulses of 299 about
this new background, fitting the remaining budget by
shrinking their widths. This proves the claimed larger
sets. The exclusion at P₀ applies to the **total**
primitive by the strict half-plane rule for U.

## Tests fixed ahead of scoring

Use standard Python and integer or fractional arithmetic.
In `transition.py` and separately `check.py` read
[roots.csv](../320-moving/roots.csv) and the polynomial
steps of 156, 168 and 316 through 72. Rely on the full
replays and the two original root enclosures of 320.

* Reuse the two independent sets of arithmetic helpers
  in 320. Evaluate the product integral at both saved
  centers using composite Simpson on 16 panels per step.
  Apply exp(−r/4) to **each** copy of the field by using
  the weighted powers in 320. Its derivative envelopes
  already include this weight. The driver uses direct
  polynomial sums. The checker uses Horner evaluation
  and the independently generated powers and envelopes.
* Use 320's E_I, Δ, M₀, M_θ, H and root radius d_c.
  The total allowance is

      E_I + Σ_steps [(M₀+Δ)Δ+d_c M₀ M_θ]/H + 10⁻⁹ + 10⁻¹².

  The first three contributions are the product quadrature,
  field and angle errors in 320. The next covers rounding.
  For the tail use |U|<9/5 and exp(18)>60000000, giving
  (9/5)² exp(−36)<10⁻¹². No twist correction is needed.
* In `thresholds.csv` save the root name followed by
  lower and upper bounds for W, p₀, p₁, −2L D₁ and D₁,
  rounded outward in millionths. Require W strictly
  signed with width below .001, p₀ positive with width
  below .02, p₁ negative with width below .003, both
  shift coefficients strictly positive. Use the L bounds
  in 320 and .96824583<ρ<.96824584, .06<t<.07,
  .15<β<.16 verified by squaring. For D₁ use each
  factor's bounds separately before rounding.
* For finite algebra controls use A=1/4, B=1, l=−1,
  N=−3,0,3 and M=64 or −64. For M>0 take q equal to
  −1,0,P₀/2,P₀,2P₀. For M<0 take 2P₁,P₁,P₁/2,0,1.
  In `regimes.csv` record M,N,q, the relevant threshold,
  the value of V at the corresponding **contact point**
  held fixed as q varies, and the rule in the prediction
  table coded `all`, `at_least_minus_one`, `three` or
  `negative`. Keep exact fractions. These are tests of
  the decision rule, including the predicted equality
  choices. Synthetic coefficients do not define a wave.
* Check the strict half-plane margin for M>0, the
  boundary multiplier for M<0, both contact equations
  and both cancellations in (2) using the two unit
  displacement variations separately. Holding the
  other coefficients fixed, changing q by ±1/100
  must give the corresponding strict sign at contact.
  For an independent calculation in the checker solve
  the two stationary equations at contact by eliminating
  g or imposing H=0 before solving for q. Verify all
  rows and test the competing equality rules separately.

Keep misses separately. A failure to certify W at a root
leaves q=0 near c and the two exact contacts for that
root open under this argument. Retain the strict cases
and the weaker attainments or exclusions that still
follow. A failed shift test leaves the nominal comparisons
open. A disagreement in reconstructions leaves the
affected table result unresolved. The signed integral
and control rows do not by themselves verify the pulse
or first-variation proofs. No numerical examples of
the narrow pulses are claimed.
