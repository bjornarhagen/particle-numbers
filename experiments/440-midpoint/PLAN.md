# 440 · Which way does the second dip move at half weight?

[430](../430-bracket/) keeps two
turns at .45 and one at .55.
[437](../437-distance/) puts a
balance of the two launch costs
just below .5. The outcome at .5
is still open.

Here we take **exactly .5**. The
two pushes on the second dip nearly
cancel. We predict a positive motion
there up to [429's observation time](../429-weights/).
At the observation the gain in
length should lie between three
and four hundred-millionths.

We aim to save the wave at that
instant with error below 10⁻¹⁸ in
a specified state norm. This prepares
a later test of the outcome. Positive
growth through this observation
leaves both later reversal and loss
of a turn possible.

## One complete motion

Use the [reflected complex wave](../410-boundaries/PLAN.md#choose-comparable-motions)
on the 16π ring,

    u_tt+u_t/2=u_xx+(1−|u|²)u,     u(t,−x)=conj(u(t,x)).

Use the stationary double dip Q,
the two growing states G_C=(P_C,λP_C),
G_B=(P_B,ΛP_B) and the clock of
[429](../429-weights/PLAN.md#fix-the-settings-and-the-clock).
Both growing fields are 1 at zero.
At 8π their values are 1 and −1,
respectively. Q is positive and
real at both sites, where its
minimum length exceeds .19.

Choose [410's complete motion](../410-boundaries/PLAN.md#two-versions-of-the-prediction)
with σ=τ=+1 and a=1/2. This is
equal weight in the leading terms
in the remote past. No finite
launch or arbitrary perturbation is
assumed. Use

    .46645<λ<Λ<.46646,     1.72·10⁻⁷<δ=Λ−λ<1.73·10⁻⁷,
    t=s+log(16)/λ,        z=exp(λt),      w=exp(δt)−1,
    χ=exp(−δ log(16)/λ).

Here s is the time of 410. As
t→−∞ the state in H¹×L² satisfies

    (u−Q,u_t) = z [G_C+χ(1+w)G_B]/32 + O(z²).                 (1)

Retaining χ matters. Dropping it
would make the two leading **field**
contributions at 8π cancel at t=0.

### Predictions

For every t≤0 predict winding +2,
all lengths above .01 and strictly
positive growth at **both** 0 and
8π. These two sites stay real by
reflection. We compare their lengths
even if the shortest arrows move
away from them. At t=0 predict

    .24 < u(0,0) < .28,             u_t(0,0) > .02,
    3.0·10⁻⁸ < u(0,8π)−Q(8π) < 3.4·10⁻⁸,
      8·10⁻⁹ < u_t(0,8π) < 1.1·10⁻⁸.                          (2)

Measure errors by

    Y²(f,g)=∫ [|g+f/4|²+|f_x|²+μ² |f|²] dx,      μ=9/8

with no length normalization.
For the saved field p and physical
velocity b predict at t=0

    h=u−p,           h_t=u_t−b,
    Y(h,h_t)<10⁻¹⁸,     ‖h_t+h/4±h_x‖∞<10⁻¹⁷.                 (3)

These bounds use the smaller mass
9/8 throughout. The handoff in
[429](../429-weights/PLAN.md#save-the-cut)
was tested at mass 7/4.

## Narrow the input errors

Start from [402's modes](../402-branch/modes.csv)
and [427's shared mode](../427-drift/shared.csv).
Use r=2⁻⁸⁰ and S=2¹⁶⁰. These files
supply fields q,p_C,p_B through
Fourier modes |m|≤224 in exp(imx/8),
and two eigenvalue parameters v_C,v_B
and rates l,L. The coefficients and
all four parameters are integers
in units 1/S. Write |·|₁ for the
sum of absolute Fourier coefficients.
The [input bounds of 429](../429-weights/PLAN.md#input-bounds)
give

    |q|₁, |p_i|₁, |(p_i)_x|₁ ≤ 4,      p_i(0)=1,    i=C,B,
    ‖Q−q‖∞≤r,          ‖Q_x−q_x‖∞<10⁻²¹,
    |λ−l|, |Λ−L|≤20r,       |δ−g|≤40r,       g=L−l.

Repeat [427's eigenfield check](../427-drift/PLAN.md#one-more-eigenfield)
with a tighter requirement, using
each v_i in turn and all frequencies
of the products,

    E_i=8 [ |(M_q+v_i)p_i|₁ + 29r |p_i|₁ ] ≤ 2.1·10⁻²²,
    M_q f=−f_xx−f+2|q|²f+q² conj(f).

This bound was suggested by 427's
earlier residuals. Apply the same
[perpendicular estimates](../402-branch/PLAN.md#certify-the-starting-shape)
as in (8) there. In the even and
odd subspaces separately the gap
exceeds .44, as verified for both
in 427. Thus

    ‖P_i−p_i‖∞, ‖(P_i−p_i)_x‖∞ ≤ 40E_i ≤ 8.4·10⁻²¹.          (4)

Use the same rational approximation
as in 429,

    h₀=8 Σ_{i=0}^{23} 1/[(2i+1) 3^(2i+1)],
    x=g h₀/l,       c=1−x+x²/2−x³/6+x⁴/24.

The positive series tail for log(16)
is at most 9/(49·3⁴⁹)<10⁻²⁴. Thus
2.77<log(16)<2.78. With l>.46,
g<2·10⁻⁷, the error in x against
δ log(16)/λ is at most

    40r·3/.46 + 2·10⁻⁷ (10⁻²⁴/.46 + 3·20r/.46²).

Both arguments are positive and
below 2·10⁻⁶. Add (2·10⁻⁶)⁵/120
for the alternating tail and use
the unit derivative bound to obtain

    |χ−c|<3·10⁻²².                                            (5)

## A finite proposal with two small variables

Use [429's arrays](../429-weights/PLAN.md#the-proposed-field)
for one case, with the new weight.
The proposal has the form

    W₀=Σ_{j=0}^{20} Σ_{k=0}² z^j w^k U_{jk},
    U_{00}=q,         U_{01}=U_{02}=U_{12}=0,
    U_{10}=round((p_C+c p_B)/32),     U_{11}=round(c p_B/32).

Use real Fourier coefficients for
U_{jk} through |m|≤224. Round each
to the grid 1/S with ties toward
positive infinity. Set missing rows
to zero. Require

    H=Σ_{j≥1,k} |U_{jk}|₁ < .17.

Form W by using Q at degree zero
and the exact field from (1) at
degree one. The sum of the sup norms
of the coefficient changes is below

    r + (3/32)8.4·10⁻²¹ + (2/32)4·3·10⁻²² +449/S
      < 9·10⁻²².                                              (6)

For the spatial derivatives replace
r by 10⁻²¹ and the last term by
449·28/S, giving a total below
2·10⁻²¹. Both original and changed
arrays have sum of sup norms below
1.18 since ‖Q‖∞≤1. In particular

    |W−Q|≤(.17+9·10⁻²²) z,        |W|<1.18

through t=0, using |w|≤1.

### Require a smaller residual

Use formal differentiation with
the approximate rates,

    (D U)_{jk}=(jl+kg)U_{jk}+(k+1)g U_{j,k+1}.

Replacing l,g by λ,δ gives actual
time differentiation since w′=δ(1+w).
Form the coefficients C_{jk} of
W₀² conj(W₀) by convolution in j,k,m
with reversal in m for conjugation.
Include all output frequencies. Require

    R_{jk}=[(D²+D/2)U]_{jk}−(1+∂xx)U_{jk}+C_{jk},
    Σ_{j=2}^{60} Σ_{k=0}² |R_{jk}|₁ < 10⁻²³.                 (7)

The exact stationary field and growing
modes make the degrees j=0,1 in the
equation for W vanish. For j≥2 the
change in the cubic costs at most
3·1.18²·9·10⁻²² in summed sup norms,
including all k, by (6). The higher
fields themselves are unchanged.
The time differentiation rules have
operator bound 20·.48+4·2·10⁻⁷<10
in the sum norm, and changing rates
costs at most 20·20r+4·40r=560r
for D. Thus changing D²+D/2 costs
below 12000r H in the higher degrees.

For k≥3 we need at least two factors
of positive degree j in the cubic
of W₀. The sum of the coefficient
sup norms on this tail, before the
powers of z,w, is at most

    3(1+r)H²+H³ < .1.

Also **j≥k** in every term, since
U_{12}=0 and degree zero carries
no w. Thus for this tail we retain
at least z³. For t≤0,

    |w|³≤δ³ |t|³,
    z |t|³ ≤ (3/λ)³ exp(−3) < 14.

Here exp(3)>20 by Taylor through
degree eight. This extra z allows
a tight uniform estimate even when
w is far from zero. For d=1.3·10⁻²⁰
we now have

    |W_tt+W_t/2−W_xx−(1−|W|²)W| ≤ d z²,                      (8)

using the upper bound

    10⁻²³ + 3·1.18²·9·10⁻²² +12000r·.17
      + .1·14·(1.73·10⁻⁷)³ < d

after division by z². This needs
only the finite witness in (7).

## From residual to error

Use [429's transfer](../429-weights/PLAN.md#transfer-to-the-true-wave)
with this new forcing. Set f=u−W,
v=f_t+f/4. While Y=Y(f,f_t)≤1/256,
the field bound on W gives

    3(1.18+1/256)²<2(μ²+17/16),
    ‖f‖∞≤Y,         Y′≤(113/144)Y+8d z².

The factor eight bounds √(16π).
From (1) and the retained exact
degrees, Y=O(z²) as t→−∞. Since
2λ>113/144, integration from an
early time and passage to −∞ give

    Y ≤ 8d z²/(2λ−113/144) < 55d z².                          (9)

This improves the assumed bound.
Continuity gives (9) up to t=0.
In particular |u−Q|<.18. The straight
segment to Q proves winding +2, and
all lengths exceed .01.

As in [402](../402-branch/PLAN.md#integrate-from-the-remote-past),
transport v±f_x along the two
characteristics with damping 1/4.
The forcing has sup norm at most
8Y+d z², using the derivative of
(17/16)u−|u|²u on this field range.
At a starting time tending to −∞
the initial contribution tends to
zero in L². The integral of the
continuous forcing gives continuous
representatives of the derivatives.
Thus

    ‖v±f_x‖∞ ≤ 441d z²/(2λ+1/4) < 441d z²,
    ‖f‖∞, ‖f_t‖∞, ‖f_x‖∞ < 10⁻¹⁷ z².                         (10)

## Resolve the small motion at 8π

At either center set

    T_k(x)=Σ_{j=2}^{20} j |U_{jk}(x)|.

Require these bounds,

| x | T₀ below | T₁ below |
| ---: | ---: | ---: |
| 0 | .02 | 3.4 |
| 8π | 10⁻⁹ | 10⁻⁴ |

At zero the last bound already
follows from 20H<3.4. We will use
T₂<3.4 at both sites.

In (1) divide the displacement from
Q and the velocity by z. The leading
expressions, respectively, are

    (1 ± χ exp(δt))/32,     (λ ± Λχ exp(δt))/32.              (11)

Take the plus sign at 0, the minus
at 8π. To control the error over
the **entire** past, keep one power
of z after division. For t≤0,

    z |w| ≤ δ/λ < a₁=4·10⁻⁷,
    z |w|² ≤ (2δ/λ)² < a₂=64·10⁻¹⁴.

Indeed |w|≤δ|t| and the maxima of
z |t| and z t² are reached at
−1/λ and −2/λ. Define

    D=T₀+a₁ T₁+a₂·3.4.

Using |w′|≤δ and (10), the errors
in (11) are at most

    D/2 + 10⁻¹⁷,
    .48 D + 1.73·10⁻⁷ (T₁/2+2a₁·.17) + 10⁻¹⁷.               (12)

For the first line use j≥2. For the
second, differentiating z^j brings
jλ. Differentiating w² leaves one
w and a sum of coefficient norms
bounded by H.

At zero these bounds are below .011
and .010, respectively. Both leading
terms exceed .014 throughout. At 8π
both errors are below 6·10⁻¹⁰. Write
ξ=δ log(16)/λ. Then

    10⁻⁶<ξ<1.05·10⁻⁶,       ξ−ξ²/2≤1−χ≤ξ.

The minus expressions in (11) are
smallest at t=0. Their values there
are (1−χ)/32 and [Λ(1−χ)−δ]/32.
Even subtracting (12) leaves both
strictly positive. With (12) added
or subtracted they lie within the
second-site bounds of (2). Thus
both arrows keep growing through
the cut. The tiny **absolute**
difference from Q tends to zero
as t→−∞, so this sign result after
scaling gives no fixed measurement
resolution valid over the entire
past.

## Save the cut for a later experiment

Use the [429 rounding rule](../429-weights/PLAN.md#save-the-cut)
with the smaller error requirement
below. Write

    F=Σ_j U_{j0},           G=Σ_j (j l U_{j0}+g U_{j1}),
    S₀=5·2⁹⁶,          X_m=nearest(S₀ F_m),
    Y_m=nearest(S₀ G_m/8),    p_m=X_m/S₀,       b_m=8Y_m/S₀.

Keep |m|≤192. Resolve exact ties
toward positive infinity and take
zero outside. Require including
all rounded and discarded terms

    |p−F|₁,    |(p−F)_x|₁,    |b−G|₁ ≤ 10⁻²¹.                 (13)

At t=0, W,W_x,W_t differ from
p,p_x,b by less than 4·10⁻²¹ each
in sup norm. For the first two use
(6) and its derivative bound. For
the third use the operator difference
560r H and (6) since time differentiation
on degree one has norm below one.

By the triangle inequality, (9)
and (10),

    Y(h,h_t) < 55d + 16·4·10⁻²¹,
    ‖h_t+h/4±h_x‖∞ < 441d + 3·4·10⁻²¹.

For Y use √(16π)<8 and
(5/4)²+1+μ²<4. Both bounds imply
(3). In particular we can verify
each strict test in (2) using p,b
and q with allowance 2·10⁻¹⁷,
including the error in Q.

## Finite checks before scoring

Use standard Python on one CPU,
integer and exact rational arithmetic,
no pilots. Keep the setting, cut,
degrees and thresholds fixed. Use
these inputs unchanged, either locally
or at the linked paths.

* Both routes read [modes.csv](../402-branch/modes.csv)
  and [shared.csv](../427-drift/shared.csv).
  Use [429's headers and checks](../429-weights/PLAN.md#finite-checks-before-scoring),
  including all 449 rows, parities,
  root conventions and SHA-256 digests
  in that order,

      454305a7fe121e5e5ae2206deccbe0d4b76c571dc46b70369d182dc35073893c
      beda0acc7dc2efec56a3ae36538a2197063283c3720b8fde18fd6bc3eeb5f0a4

  Recheck .19+r<q(0)<.21−r, the
  mode sizes and normalization,
  the rates and their difference
  using ±20r and ±40r. Use the
  verified [402](../402-branch/)
  and [427](../427-drift/) bounds
  on the inputs.
* The driver imports [weights.py](../429-weights/weights.py)
  and uses [branch.py](../402-branch/branch.py)
  through it. Reuse its input,
  packing, seeding, solve and product
  routines. Solve [429's equation
  (14)](../429-weights/PLAN.md#construct-a-witness-for-each-setting)
  in the same order with just one
  right side at each degree for a=1/2.
  This produces a witness. No solver
  accuracy assumption enters (7).
* The checker uses [429's checker](../429-weights/check.py)
  as `check429.py` locally or by
  path. Use its inputs and signed
  product primitives. Reconstruct
  the new degree one directly and
  audit the supplied witness. Neither
  route runs the two cases of 429
  or uses their output tables.

### Two tables

Use the columns of [429](../429-weights/PLAN.md#two-tables)
with **one** case numbered 0 here.
All entries are integers. Within
each table use increasing indices,
left to right from outermost to
innermost.

* In `shape.csv` use case,j,k,m,u
  with j=2,…,20, k=0,1,2,
  m=−224,…,224 and u the coefficient
  in units 1/S. Require 25,593 rows.
* In `handoff.csv` use case,m,field,
  step_velocity for m=−192,…,192,
  giving X_m,Y_m with magnitudes
  at most 2S₀. Require 385 rows.
  The second stored quantity in
  units 1/S₀ represents velocity
  **divided by eight**, matching
  the steps of length 1/8 in [395](../395-oneleft/).

### Two calculations

Require every Fourier coefficient of
each U_{jk} at most two in absolute
value. Use the [signed packing and
tests of 429](../429-weights/PLAN.md#independent-checks)
for cubic products. Use base 2⁵³⁶
in the driver and 2⁵⁴⁴ in the checker.
The bound (21·3)² 449²(2S)³<2⁵¹³
on each numerator and its partial
sums applies unchanged. Include the
full ranges j=2,…,60, k=0,1,2,
|m|≤672 for (7). Higher k enter
only the proved tail estimate.

* In the driver form (4) by dense
  products, including the terms
  outside the input range. Form c
  by direct powers. Use W₀ conj(W₀)
  first for (7) and the diagonal
  and two upper terms in (14) of
  429 for D²+D/2. Evaluate T_k
  and both sites of the cut with
  the direct phase signs. Form F
  and G by summation, rounding only
  on export of X_m,Y_m.
* In the checker form (4) by shifted
  products of the nonzero inputs,
  using 2q(conj(q)p_i) and
  q(q conj(p_i)). Evaluate c by
  Horner's rule. Square W₀ before
  multiplying by its conjugate in
  (7), and apply D twice. Group
  even and odd fields separately
  for T_k and the two sites. Use
  Horner evaluation at z=1 with
  derivative for the degree sums in
  F and G. Check both rounding
  inequalities for each X_m,Y_m.

Predict H, (2), (4), (7), both T_k
tests at both sites, (13) and both
bounds in (3) all pass. Test (2) on
the saved cut with the stated extra
margin. Check (5), (6), the numeric
estimates leading to (8)–(10), the
scaled errors in (12) and signs of
(11) including the second-site
comparisons at t=0, and both cut
allowances by rational bounds. Use
the estimates above with ξ between
10⁻⁶ and 1.05·10⁻⁶. Verify analytic
implications by proof review.

Check every header, order, row and
field by default. Offer `--details`
in the checker for extra reporting.
Retain misses including equality
on strict predictions. Leave claims
depending on failed hypotheses,
unresolved rounding or disagreement
open. Aim for minutes on one CPU.
