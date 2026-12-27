# 429 · Start two nearly equal pushes

Choose two settings on the
[launch curve of 410](../410-boundaries/).
At one, the push shared by the dips
has weight .55. At the other, the
alternating push has weight .55.
We predict the second short arrow
moves in opposite directions at a
common observation time.

In the second case it first **reverses**
and then returns to its old length.
Both events lie more than a million
time units before the observation.
The size of the motion then is less
than 2⁻⁷⁵⁰⁰⁰⁰. We ask what the wave
equation predicts on this scale.
An instrument with ordinary absolute
precision could miss the whole event.

Here we aim to certify the motions
up to one fixed cut. We give data
for testing later whether the final
outcomes differ. A return to the old
length is far from a zero of the field.
We make no prediction here about
switch locations or later winding.

## Fix the settings and the clock

Take [410's complete motions](../410-boundaries/PLAN.md#two-versions-of-the-prediction)
with σ=τ=+1. Use the same reflected
wave on the 16π ring as in [427](../427-drift/),

    u_tt + u_t/2 = u_xx+(1−|u|²)u,
    u(t,x)=conj(u(t,−x)).

The stationary field Q has two equal
dips at 0 and 8π, positive and real
there. Use [427's growing states](../427-drift/PLAN.md#prediction-and-scope)
G_C=(P_C,λP_C), G_B=(P_B,ΛP_B) about
Q. Both fields have value 1 at 0.
At 8π the values are 1,−1 respectively.
By [the verified rates](../427-drift/coefficients.csv),

    .46645<λ<Λ<.46646,        1.72·10⁻⁷<δ=Λ−λ<1.73·10⁻⁷.

Use the two settings a=.45,.55 exactly.
Let t=0 here mean s=−log(16)/λ in 410.
Put

    z=exp(λt),       w=exp(δt)−1,
    χ=exp(−δ log(16)/λ),
    A=(1−a)/16,      B=aχ/16.

Thus the complete state satisfies

    X=(u−Q,u_t)=X₁+O(z²),     X₁=z[ A G_C+B(1+w)G_B ]         (1)

as t→−∞, in H¹×L². This fixes χ even
though its difference from one is
small. Using a common scale of 1/16
on both fields at t=0 would change
the setting. Existence and uniqueness
are those of 410.

Predict for all t≤0

* winding +2 and all lengths above .01,
* positive growth of the length at 0
  on both curves, and at 8π for a=.45,
* for a=.55, exactly one zero of the
  length derivative at 8π, changing
  from positive to negative. Exactly
  one return to the old length at
  that site follows, 2.14 to 2.15
  time units later.

At t=0 predict

    .24<u(0,0)<.28,         u_t(0,0)>.02,
    .004<e [u(0,8π)−Q(0)]<.009,      .002<e u_t(0,8π)<.005,   (2)

where e=+1 at .45 and −1 at .55.
Both sites stay real by symmetry.
We track these sites, without assuming
they are the shortest arrows at all
times. Predict the cut data have
energy norm error below 2⁻⁴⁵ in
[395's metric](../395-oneleft/PLAN.md#an-error-bound-for-any-proposed-motion)
and characteristic errors below 2⁻⁴²
as specified below.

## Resolve the early reversal analytically

### A uniform derivative estimate

For a state (f,g) write

    Y_μ²=∫ [ |g+f/4|²+|f_x|²+μ²|f|² ] dx,       μ=9/8.

Use this mass unless a different
one is indicated. By [417](../417-inbound/PLAN.md#the-comparison-mass-matters)
we have ‖f‖∞≤Y_μ and the linearized
evolution S(t) at Q satisfies

    ‖S(t)‖ ≤ exp(113t/144),    t≥0,

in this norm. Indeed |Q|≤1 so the
same derivative estimate applies
directly at Q. The bounds extend
to the complexification of the real
state space by adding squared norms.
Use complex bilinear extensions of
the real plane product in

    F(f,g)=(0,−2(Q·f)f−(f·f)Q−(f·f)f).

On Y_μ≤h≤1, the force has size
at most 32h² and Lipschitz constant
at most 72h. Use the pointwise
bounds 4h² and 9h, and √(16π)<8.

For t≤−100 and a complex shift v
with |v|≤1 solve for the remainder

    R(t,v)=∫_{−∞}^t S(t−s) F(X₁(s+v)+R(s,v)) ds.

We have Y_μ(X₁(t+v))≤10z. Each
growing field and its spatial
derivative have sup norm below five
by [427](../427-drift/PLAN.md#one-more-eigenfield),
so Y_μ(G_j)<70. Use A+B≤1/16
and exp(.48)<2.

In the norm sup Y_μ(R)/z² use the
closed ball of radius 40000. Here
z<2⁻⁶⁵ since log 2<.7, so the total
state has size at most 11z. As
2λ−113/144>.14, integration gives
the bounds

    32·11²/.14 < 40000,
    72·11·2⁻⁶⁵/.14 < 1/2

on the image norm and Lipschitz
constant. Iteration gives a solution
analytic for |v|<1 by uniform
convergence, as in [410](../410-boundaries/PLAN.md#analyticity-in-the-setting).
For real shifts it equals
X(t+v)−X₁(t+v) by uniqueness of
the shifted leading terms.

Apply Cauchy's formula at v=0 with
radii tending to one. For the field
part r of the remainder, the full
range t≤−100 satisfies

    |∂_t^j r| ≤ j! 40000 z² < 10⁻¹⁴ z,         j=0,1,2.      (3)

At either center write the scaled
displacement from Q and scaled velocity
as

    (u−Q)/z = A ± B exp(δt) + error,
       u_t/z = λA ± ΛB exp(δt) + error.                       (4)

The plus sign applies at 0 and the
minus at 8π. Each error and its first
time derivative have magnitude below
2·10⁻¹⁴ by (3). The two expressions
are positive at 0, and at 8π for
a=.45, using χ≤1. Both sites stay
positive since Q(0)>.19 and z is
so small.

### Two disjoint windows

At a=.55 and x=8π the two leading
expressions of (4) vanish at

    t_R = −log(11/9)/δ + log(16)/λ,
    t_V = t_R − log(Λ/λ)/δ,

respectively. We have

    −1200000<t_V<t_R<−1150000,
    2.143<1/Λ< t_R−t_V <1/λ<2.144.

For the first line use .20<log(11/9)<.201,
from twice the series for atanh(1/10),
and log(16)<3. The second follows by
the mean value theorem.

About **each** leading zero use radius
.001. The leading function is

    c[1−exp(δ(t−t_*))],       c=A or λA,    c>.013.

Outside its window in t≤−100 the
magnitude exceeds 10⁻¹², using
1−exp(−x)≥x/2 for 0≤x≤1.
Inside, its derivative is less than
−10⁻⁹. Thus (4) has exactly one
zero in each respective window,
with the same signs outside. This
proves a reversal, then a return,
with the stated time difference up
to this point. At both events
11z<2⁻⁷⁵⁰⁰⁰⁰, using log 2<.7.
The signs have been read after
division by z. This gives no fixed
absolute accuracy on an instrument
that would resolve arbitrarily small
motions in the remote past.

It remains to exclude a further
event on [−100,0]. This will use
the cut construction.

## Keep two powers of the rate difference

### Input bounds

Use the verified [stationary field and
alternating mode of 402](../402-branch/modes.csv)
and [shared mode of 427](../427-drift/shared.csv).
Use r₀=2⁻⁸⁰, S=2¹⁶⁰ and |p|₁ for
the absolute sum of the real Fourier
coefficients in exp(imx/8). The norm
bounds the sup norm. The data give
q,p_C,p_B through |m|≤224, with
rates l,L for C,B respectively. These
are integers in units of 1/S.
The verified bounds give

    |q|₁≤4,       |p_j|₁, |(p_j)_x|₁≤4,
    ‖Q−q‖∞≤r₀,    ‖Q_x−q_x‖∞<10⁻²¹,
    ‖P_j−p_j‖∞, ‖(P_j−p_j)_x‖∞≤8·10⁻¹⁸,
    |λ−l|, |Λ−L|≤20r₀.                                      (5)

Use g=L−l for the rate difference
in the polynomial calculation. To
approximate χ take exactly

    h=8 Σ_{i=0}^{23} 1/[(2i+1)3^(2i+1)],
    x=gh/l,     c=1−x+x²/2−x³/6+x⁴/24.

Then |χ−c|<10⁻²⁰. Indeed h is
below log(16) by at most
9/(49·3⁴⁹)<10⁻²³ by the geometric
tail. Using l>.46, g<2·10⁻⁷ and
(5), x differs from δ log(16)/λ
by less than 10⁻²¹. Both arguments
are between zero and 2·10⁻⁶. Use
the unit derivative bound there
and the alternating tail.

### The proposed field

Use coefficients U_{jk} supported on
|m|≤224, real, in units of 1/S.
Indices run through 0≤j≤20, 0≤k≤2.
Other coefficients are zero. Put

    U_{00}=q,       U_{01}=U_{02}=U_{12}=0,
    U_{10}=round(A p_C+(ac/16)p_B),
    U_{11}=round((ac/16)p_B),
    W₀=Σ_{j,k} z^j w^k U_{jk}.

Round each Fourier coefficient to the
grid, halfway cases toward positive
infinity. Use |·|₁ for every spatial
coefficient sum. Require

    H=Σ_{j≥1,k} |U_{jk}|₁ < .17.                              (6)

The comparison field W uses Q in
place of q and the exact leading
field of (1) in place of degree one.
Summed over the coefficient fields,
the sup errors of these replacements
are below 10⁻¹⁸, both on the fields
and their spatial derivatives. Indeed
use (5) and

    10⁻²¹+(1+a)·8·10⁻¹⁸/16
          + 2a·5·10⁻²⁰/16 + 449·28/S < 10⁻¹⁸.

The last term covers two roundings
including the spatial weight |m|/8.
For t≤0 we have |w|≤1. Thus
|W−Q|≤(.17+10⁻¹⁸)z, and |W|<1.18.
Both lists of coefficient fields
have sum of sup norms below five.

Define the time differentiation rule
on the arrays with rates l,g by

    (D U)_{jk}=(j l+k g) U_{jk}+(k+1) g U_{j,k+1}.

For the true rates λ,δ the rule
is exact since z′=λz, w′=δ(1+w).
Let C_{jk} be the array of coefficients
in the formal product W₀² conj(W₀),
using ordinary convolution in j,k,m
and reversing m for conjugation.
With the approximate rates put

    R_{jk}=[(D²+D/2)U]_{jk}−(1+∂xx)U_{jk}+C_{jk}.

Require

    Σ_{j=2}^{60} Σ_{k=0}² |R_{jk}|₁ < 10⁻¹⁷.                 (7)

Include every spatial frequency.
Terms with k≥3 are bounded separately.

### Bound the actual residual

The constant and linear terms in the
wave equation for W vanish by the
exact stationary and eigenfield
equations. In degrees j≥2 the change
in the sum of the sup norms of the
cubic coefficients costs at most
3·5²·10⁻¹⁸ by replacing one factor
at a time. More precisely this bounds
the sum of the norms of the changes.
On the array norm summing the field
norms the two time operators each
cost at most 20·.48+4·(2·10⁻⁷)<10.
Their difference costs at most
(20·20+4·40)r₀=560r₀. Thus in (7)
the true time operator in the wave
equation costs an extra allowance
of at most 12000r₀ H.

For k≥3 the cubic needs at least two
positive j factors since k≤2 on each
field and q occurs only at k=0. The
sum of |C_{jk}|₁ on that tail is at
most 12H²+H³<.36. Use this bound
on W₀ with the preceding replacement
allowance covering **all** k once.

Use |w|³≤δ³ |t|³ and
|t|³ exp(.08t)≤(3/.08)³ exp(−3)<2700
for t≤0. Here exp(3)>20 already
by Taylor through degree eight.
Consequently with d=10⁻¹⁶ and
κ=2λ−.08>.85 we have

    |W_tt+W_t/2−W_xx−(1−|W|²)W| ≤ d exp(κt),                (8)

since the cost after dividing by
exp(κt) is at most

    10⁻¹⁷ +75·10⁻¹⁸ +12000r₀·.17
           +.36·2700·(1.73·10⁻⁷)³ < d.

In particular we need no assumption
about convergence of an infinite
expansion in z or w.

## Transfer to the true wave

Write f=u−W, v=f_t+f/4 and apply
[417's comparison](../417-inbound/PLAN.md#the-comparison-mass-matters)
in mass 9/8 to the error state (f,f_t).
While Y_μ≤1/256 we have

    ‖f‖∞≤Y_μ,     Y_μ′≤(113/144)Y_μ+8d exp(κt).

Indeed the slightly larger radius
here still gives
3(1.18+1/256)²<2(μ²+17/16).
At an early time s the initial error
is O(exp(2λs)) by (1), the exact
leading terms of W, and its remaining
powers with their bounded derivatives.
Since κ−113/144>1/16, integration
and s→−∞ give

    Y_μ ≤ 128d exp(κt).                                       (9)

This strict improvement over 1/256
closes the estimate by continuity.
Now |u−Q|<.18 through t=0, so all
lengths exceed .01 and winding stays
+2 by a straight-line homotopy to Q.

As in [402](../402-branch/PLAN.md#integrate-from-the-remote-past)
transport v±f_x. Apart from decay at
rate 1/4 the forcing has sup norm
at most 8 Y_μ+d exp(κt), since the
derivative of (17/16)u−|u|²u has
norm below eight throughout this
radius bound. The transported data
from s tend to zero in L² as s→−∞.
Integrating the continuous forcing
gives continuous representatives and

    ‖v±f_x‖∞ ≤ 1025d exp(κt)                                  (10)

since κ+1/4>1. Thus |f|, |f_t|, |f_x|
are each below 10⁻¹² exp(κt).

### No later reversal before the cut

For x=0,8π require the following
additional checks on the center
coefficients of the proposal,

    Σ_{j=2}^{20} j |U_{j0}(x)| < .02   at 0,
                              < .001  at 8π.                  (11)

Use these bounds separately for
both settings. On [−100,0] we have
|w|<2·10⁻⁵. Thus after dividing by z
the higher terms of W at either site
have magnitude at most half the
corresponding bound in (11) plus
.17·2·10⁻⁵. For velocity use

    .48 times the bound in (11)
           +.17 [10·(2·10⁻⁵)+2·(2·10⁻⁷)].

Indeed differentiate each z^j w^k,
using |w′|≤δ, and for k≥1 retain a
factor |w| in the first summand.
The scaled actual errors relative
to W stay below 10⁻¹² as κ>λ.

Since .99997<χ exp(δt)≤1 on this
interval, the two scaled leading terms
of (4) exceed .06 and .027 at zero.
At 8π they exceed .006 and .0028
after multiplication by e from (2),
using the rate bounds at the start.
These margins prove the required signs
up to and including t=0. Together with
(3)–(4) this gives the event counts
through the cut only.

### Save the cut

Take S₀=5·2⁹⁶. With the arrays in
the proposal put

    F=Σ_j U_{j0},      G=Σ_j (j l U_{j0}+g U_{j1}).

Thus F uses z=1,w=0. G uses the
corresponding time rule including
the derivative at w=0. For |m|≤192
take the nearest integers

    X_m=nearest(S₀ F_m),    Y_m=nearest(S₀ G_m/8),

halfway cases up, and use zeros
outside. Write p=X/S₀, b=8Y/S₀.
Check all rounding and discarded terms
by requiring

    |p−F|₁, |(p−F)_x|₁, |b−G|₁ ≤ 10⁻¹⁸.                      (12)

The field, slope and velocity at this
cut in W differ from p,p_x,b by less
than 10⁻¹⁷ each in sup norm. For
velocity the rate replacement costs
at most 560r₀ H and the degree-one
field changes cost at most 10⁻¹⁸,
since the time rule on degree one
has norm below one.

Therefore at t=0 with h=u−p and
h_t=u_t−b the errors satisfy

    Y_{7/4}(h,h_t) ≤ (14/9)128d+32·10⁻¹⁷ < 2⁻⁴⁵,
    ‖h_t+h/4±h_x‖∞ ≤ 1025d+3·10⁻¹⁷ < 2⁻⁴².                   (13)

Use (9) with the mass change and the
triangle inequality with √(16π)<8
as in 417. The cut errors on field and
velocity are below 10⁻¹² pointwise by
these bounds. Check (2) on p,b and
q(0) with allowance 2·10⁻¹² for each
test including replacement of Q(0).

## Finite checks before scoring

Use standard Python on one CPU with
integer and exact rational arithmetic.
No pilots. Do not vary the two settings,
cut, grids or tests during scoring.
Use [402's modes.csv](../402-branch/modes.csv)
and [427's shared.csv](../427-drift/shared.csv)
unchanged at those paths or the same
local filenames. Require their headers,
frequencies and parities, 449 rows
each, the first-row rate and eigenvalue
conventions of 427, and these exact
SHA-256 digests in that order on both
calculation routes,

    454305a7fe121e5e5ae2206deccbe0d4b76c571dc46b70369d182dc35073893c
    beda0acc7dc2efec56a3ae36538a2197063283c3720b8fde18fd6bc3eeb5f0a4

Use the verifications in [402](../402-branch/check.py)
and [427](../427-drift/check.py) for
(5). Check the stated rate bounds
using l,L with ±20r₀ and g with
±40r₀. Require .19+r₀<q(0)<.21−r₀.
The driver can import [branch.py](../402-branch/branch.py)
unchanged, local or from 402. The
checker is standalone on the tables.

### Construct a witness for each setting

Use all frequencies through |m|=224
in every degree. In each case start
with the q and degree-one rows above.
For j=2,…,20 in order and each j
take k=2,1,0 **in descending order**.
Let C*_{jk} be C_{jk} with only terms
of strictly smaller first degree
than j in each factor. Set

    b_k = j l+k g,    α_k=(k+1)g (b_k+b_{k+1}+1/2),
    β_k=(k+1)(k+2)g²,
    M_q h = −h_xx−h+2|q|²h+q² conj(h).

Solve the restricted rows of

    [M_q+b_k(b_k+1/2)] U_{jk}
       = −C*_{jk} − α_k U_{j,k+1} − β_k U_{j,k+2}.             (14)

Indeed the missing terms in C* give
the two potential terms of M_q. The
other two terms on the right come
from applying D twice and adding D/2.
Since q uses only even frequencies the
matrix preserves parity. Solve both
parity blocks, with both cases as
right sides. Each block uses increasing
frequency order. Apply [402's solver
and rounding](../402-branch/PLAN.md#propose-the-coefficients),
rounding exact matrix and right-side
entries to the 1/S grid before the
solve. This supplies a candidate only.

### Two tables

Both tables use integer entries,
case 0 for a=.45 and case 1 for a=.55.
Use increasing order in each index,
including k within j in the saved file.

* In `shape.csv` give case,j,k,m,u for
  j=2,…,20, k=0,1,2 and m=−224,…,224.
  Here u is S times the coefficient
  of U_{jk}. Use case outermost and m
  innermost for a total of 51,186 rows.
* In `handoff.csv` give case,m,field,
  step_velocity, with m=−192,…,192
  within each case, 770 rows. Store
  X_m,Y_m as in (12). The second array
  represents velocity divided by eight,
  as needed for local time on steps
  of length 1/8 in [395](../395-oneleft/PLAN.md#each-step-is-a-polynomial).
  Require absolute values at most 2S₀.

### Independent checks

Predict the tests (2), (6), (7), (11),
(12) and (13) all pass on both curves.
Check the inequalities used in (3),
the timing windows and signs of (4),
the logarithm and rate estimates, the
coefficient allowances leading to (8),
the mass and transport factors and the
sign margins following (11). Elementary
exponent estimates above may use
log 2<.7 by the positive Taylor terms
of exp(.7), and exp(−x)≥1−x,
exp(x)≥1+x for x≥0. Verify the
analytic implications by proof review.

Require all proposed Fourier coefficients
of each U_{jk} at most 2 in magnitude.
Use [402's signed packing](../402-branch/PLAN.md#independent-verification)
for spatial convolutions with base
2⁵³⁶ in the driver and 2⁵⁴⁴ in the
checker. For the shifted indices on
−224,…,224 the product of three arrays
starts at −672. Each coefficient of
the full cubic has numerator below

    (21·3)² 449² (2S)³ < 2⁵¹³

in absolute value since two choices
of all three indices determine the
third. Partial sums obey the same
bound. Test packing against direct
small signed convolutions including
both extreme allowed input values.

* In the driver form W₀ conj(W₀)
  first, then multiply by W₀. For
  (7) include the terms of every
  degree through 60, using k=0,1,2
  throughout. The linear time terms
  can use the diagonal and α_k,β_k
  of (14). Use exact integer products
  with common denominator S³.
* In the checker read the supplied
  witnesses. Reconstruct the degree
  one coefficients, using Horner's
  rule for c. Square W₀ before
  multiplying by its conjugate.
  Apply the time rule D directly
  twice. Check the absolute residual
  through |m|=672 including j>20.
  For (11) sum even and odd modes
  separately. For (12) evaluate the
  two degree polynomials for k=0,1
  at z=1, accumulating the derivative
  of the first by Horner's rule as
  well. Check adjacent rounding bounds.

Compare every header, row order,
entry and row count. Both calculations
must check each witness. No convergence
claim for the solver enters the proof.
Retain all misses, including equality
on a strict prediction. Mark any result
needing a failed hypothesis, unresolved
rounding or disagreement unresolved.
Keep the separate analytic early result
(3)–(4) independent of the finite
construction. Use all tests by default,
with extra reporting on `--details` in
the checker. Aim for minutes on one CPU.
