# 417 · Follow the inward motion at a two-turn switch

[414](../414-delays/) identifies the profile
at a switch away from keeping two turns.
On one side the dip fills and the motion
keeps both turns. On the other the dip
deepens. Can we tell whether it loses
one turn or both?

Here we reduce the latter question to
following a single wave. We propose to
certify its state when the leading change
at the dip reaches 1/16. A later study
can use these data to test the outcome.
The prediction here stops at that cut.

## Which wave?

Use the equation

    u_tt + u_t/2 = u_xx + (1−|u|²)u

on the ring of length 16π. Use the
[stationary dip of 410](../410-boundaries/PLAN.md#one-dip-of-each-winding-magnitude)
with winding +2 and its **one** shortest
arrow at 0, real and positive. Write Q
for this field and M_Q for its Hessian,

    M_Q h = −h_xx + (2|Q|²−1)h + Q² conj(h).

Restrict both field and velocity to
reflection with conjugation, so
u(t,−x)=conj(u(t,x)). In this space
[414](../414-delays/PLAN.md#single-dip)
gives exactly one negative eigenvalue
−y, simple, and an eigenfield P with
P(0)>0. Normalize it by P(0)=1 and put

    Λ=√(y+1/16)−1/4,        z=exp(Λt).

Our complete solution is selected by

    (u−Q,u_t) = −(z/16)(P,ΛP) + O(z²)   as t→−∞.           (1)

Use the H¹×L² norm over the whole ring.

* We predict that every inward departure
  in [Step 8 of 414](../414-delays/PLAN.md#step-8-two-sides-of-a-dip)
  at a two-turn dip has the same limiting
  motion up to a fixed time shift and the
  symmetries given below.
* Predict that |u|>.12 and the winding
  remains +2 for all t≤0 in (1). At t=0
  predict .19<u(0,0)<.24, u_t(0,0)<−.018
  and u(0,8π)>.9.
* At that time predict that the saved
  Fourier data approximate the true
  field and velocity with error below
  2⁻⁴⁵ in [the norm of 395](../395-oneleft/PLAN.md#an-error-bound-for-any-proposed-motion)
  and both characteristic errors below
  2⁻⁴² in [399's test](../399-singlezero/PLAN.md#why-the-errors-control-the-derivatives).

There are no new pilots or input tables.
We use analytic results and numerical
bounds from earlier work, particularly
the [dip enclosures of 410](../410-boundaries/dips.csv)
and [rates of 414](../414-delays/rates.csv).

## Why one solution suffices

On the reflected space the linear state
evolution at Q has norm at most
C exp(Λt) for t≥0 by [410](../410-boundaries/PLAN.md#exponential-splitting).
Existence and uniqueness for (1) follow
from exactly the argument of [410's
integral equation (3)](../410-boundaries/PLAN.md#analyticity-in-the-setting),
with both rates replaced by Λ. In detail,
take the prescribed term in (1) plus the
linear evolution integrated against the
quadratic and cubic remainder from −∞.
On an early half-line ending at t₀
the map contracts on a ball in the
norm sup exp(−Λt) times the state norm.
For fixed large ball radius the Lipschitz
constant is O(exp(Λt₀)/Λ), by integrating
exp(Λ(t−s)+2Λs) in s. The solution has
remainder O(z²). Any motion satisfying
(1) obeys this integral equation since
its propagated remainder from time r
vanishes as r→−∞. The same uniqueness
argument works with just o(z) in (1).
Continue to all later times by the
energy bound in 410.

For any two-turn dip apply translation
by 8π if needed to bring its minimum
to 0, conjugation if needed for winding
+2 and an overall sign for positive
value there. These operations preserve
reflection with conjugation as well as
the equation. They give Q by 410. On
an inward side [414's limit (10)](../414-delays/PLAN.md#a-complete-outgoing-motion-on-each-side)
then starts, for s→−∞, with

    −c exp(Λs)(P,ΛP) + o(exp(Λs))

relative to (Q,0), for a fixed c>0.
This uses simplicity, the inward sign
and the common rate jg=Λ there. Hence
that limit is (1) at t=s+log(16c)/Λ.
In particular the same solution applies
to the limiting family and the pure
launches at any sufficiently large
fixed T. This reduction does not require
knowing the location or order of a
switch.

## Verify the dip on all frequencies

We adapt the [absolute sum method of
402](../402-branch/PLAN.md#certify-the-starting-shape).
Keep the notation |q|₁ for the sum of
the absolute Fourier coefficients in
exp(imx/8), |q_x|₁ for the sum weighted
by |m|/8. Coefficients are real by
reflection with conjugation. **All**
integer m are allowed at every stage.
Imposing a parity here would remove
part of the stationary wave itself.

Use a proposed q supported on |m|≤M
with M=224. Write

    F(q) = −q_xx−q+q² conj(q),
    D = 1−∂xx,             M_q=D+V,
    V₀=2 |q conj(q)−1|₁ + |q²|₁.

Then |Vh|₁≤V₀|h|₁. Use a proposed
matrix B₀ with indices in I={−96,…,96}.
Let L equal B₀ on I and D⁻¹ elsewhere.
Compute

    b₀ = max(1, max_{j∈I} Σ_{i∈I} |(B₀)_{ij}|),
    k₀ = max_j Σ_{i∈I} |δ_{ij}−Σ_{h∈I} (B₀)_{ih}(M_q)_{hj}|
                    + V₀/(1+(97/8)²),
    (M_q)_{hj} = (h²/64−1)δ_{hj}
                        + 2(q conj(q))_{h−j}+(q²)_{h+j}.

The maximum in k₀ tests every integer
j through |j|=544. Larger input indices
cannot contribute to the indicated
rows since 96+2M=544. The remaining
rows of I_d−L M_q, with I_d the identity,
are bounded by the last term since
their first absolute index is 97.

Require, with r=2⁻⁸⁰,

    b₀≤10⁴,    k₀≤1/2,       |q|₁≤4,
    |F(q)|₁≤10⁻²²,           |L F(q)|₁≤r/4.                 (2)

Then Q=q+h exists with

    |h|₁≤r,    |h_x|₁ ≤
       (|F(q)|₁+V₀ r+3|q|₁ r²+r³)/2 < 10⁻²¹.

Indeed apply the [contraction in 402](../402-branch/PLAN.md#a-contraction-on-the-even-frequencies)
on this full real sequence space. For
the equation F(q+h)=0 take the map

    h ↦ −L F(q)+(I_d−L M_q)h
                     −L[h² conj(q)+2q|h|²+h|h|²].

On |h|₁≤r the nonlinear term has
Lipschitz bound b₀(6|q|₁r+3r²)<1/4.
By (2) the map contracts into the
ball. The low square block B₀ is
invertible by the k₀ bound, and at the
fixed point Dh has summable coefficients
by the high rows. This gives the equation
on every row, and the derivative bound
by |m/8|/(1+(m/8)²)≤1/2. The resulting
stationary wave is smooth.

Require the additional tests

    .27+r < q(0) < .29−r,        q(8π)>.96+r,
    Im q_x(0)>.6+10⁻²¹,
    (88/7)[1−Σ_m (q conj(q))_m²+500r] < 2.                 (3)

They identify Q uniquely. In fact
Q has positive current and nonconstant
radius. The stationary energy on this
ring is 4π times one minus the spatial
mean of |Q|⁴ by integration against Q.
The mean for q is the displayed sum by
orthogonality, with error below 500r
since 4(4+r)³<500. Thus the energy
is below 2, hence below 2E* in [410's
list](../410-boundaries/PLAN.md#the-stationary-list).
Current excludes zeros, so Q is a
single dip. Both 0 and 8π are critical
points of the radius by reflection.
In order they are the minimum and maximum
by (3) and the single excursion.
The minimum forces winding +2 by
410's two distinct minimum intervals
and the positive current. This identifies
the field in (1).

## Verify alignment with the growing field

Put A=Q(0)² and B=Q(8π)². Here the
[formula of 414](../414-delays/PLAN.md#single-dip)
is

    y = √(A²−AB+B²)−(A+B)/2,     .40<y<.41,
    Λ = √(y+1/16)−1/4,           .43<Λ<.44.

Take S=2¹⁶⁰. Use q instead of Q in
the two inputs for y. Round that
expression down to a multiple v of
1/S. Then take l equal to √(v+1/16)−1/4
rounded down the same way. Require
.40<v<.41 and .43<l<.44. We have

    |v−y|<20r,         |l−Λ|<20r.                           (4)

Each squared field value changes by
at most (2+r)r<3r since |Q|≤1. The
square root in y is a norm of the
input pair with unit coordinate vectors,
so its change is at most 6r. The
other term costs at most 3r. The
root for l has derivative below one
over this range and each rounding
costs at most r².

Test a proposed p with support through
|m|=M by

    p(0)=1,           |p|₁≤4,       |p_x|₁≤4,
    E = 8 [ |(M_q+v)p|₁+29r|p|₁ ] ≤ 2·10⁻¹⁹.              (5)

At each point the potential change
for M_Q versus M_q has operator norm
at most 3(2+r)r<9r. Thus (4), (5)
and √(16π)<8 give ‖(M_Q+y)p‖₂≤E.

In real L² write p=βP+w with w
orthogonal to P. The only negative
eigenvalue is simple and accounted
for by P. Hence M_Q+y is at least
y>.40 on this complement. There is
no need to separate even and odd
frequencies. Thus

    ‖w‖₂≤3E,      ‖w_x‖₂≤4E,      ‖w_xx‖₂≤10E.

For the first derivative use the
potential lower bound −1, giving
‖w_x‖₂²≤‖w‖₂ E+‖w‖₂². For the
second use the potential norm below
3 including y. As in [402](../402-branch/PLAN.md#the-mode-that-alternates),
the periodic inequality

    ‖h‖∞²≤‖h‖₂²/(16π)+2‖h‖₂ ‖h_x‖₂

gives ‖w‖∞≤5E and ‖w_x‖∞≤9E. Both
fields are real at zero, so β=1−w(0)>0.
Using P=(p−w)/β and (5) gives

    ‖P−p‖∞≤40E,        ‖P_x−p_x‖∞≤40E.                     (6)

This confirms the normalization and
the orientation of the launch even
if the proposed eigenvector was found
by an inaccurate linear solve.

## Verify the inward wave up to the cut

Use J=22 and finite Fourier series U_j
through |m|=M. Set U₀=q, U₁=−p/16 and
U_j=0 outside 0≤j≤J. Test the bounds

    H=Σ_{j=1}^J |U_j|₁ < .14,
    R_j = [jl(jl+1/2)−∂xx−1]U_j
                          + Σ_{a+b+c=j} U_a conj(U_b) U_c,
    Σ_{j=2}^{3J} |R_j|₁ < 10⁻¹⁷.                            (7)

Use W₀=Σ z^j U_j and form W by
replacing the first two fields with
Q and −P/16. By (2), (5), (6) the
total error of this replacement in
sup norm is at most 10⁻¹⁸ for the
coefficients and also for their
first spatial derivatives. The sum
of the sup norms of either list of
field coefficients is below 5.
The constant and linear coefficients
of the residual of W vanish by the
stationary and eigenfield equations.
For degrees two through 3J the total
cubic error in sup norm is at most
3·5²·10⁻¹⁸ by changing one factor at
a time. Replacing l by Λ in the linear
terms costs at most 20r(J²+J/2)H by
(4) since l+Λ<1. Thus for t≤0,

    |W_tt+W_t/2−W_xx−(1−|W|²)W| ≤ d z²,    d=10⁻¹⁶.       (8)

Also |W−Q|≤(.14+10⁻¹⁸)z, whence
.129<|W|<1.15. This is a bound on
one polynomial with corrected first
two coefficients. We use no convergence
of an infinite expansion.

### The comparison mass matters

For e=u−W and v_e=e_t+e/4 take

    Y_μ²=∫ [ |v_e|²+|e_x|²+μ²|e|² ] dx,      μ=9/8.

As long as Y_μ≤1/256 we have

    ‖e‖∞≤Y_μ,      Y_μ′ ≤ (113/144)Y_μ+8d z².

Indeed the pointwise bound uses the
periodic inequality above and
1/(48μ²)+1/μ<1. For the energy estimate
use [395](../395-oneleft/PLAN.md#an-error-bound-for-any-proposed-motion).
The mixed term with v_e and e has
matrix norm at most μ²+17/16 since
3(1.15+1/256)²<2(μ²+17/16). This
follows by averaging the derivative of
the cubic on the segment between the
two fields. The growth coefficient is
therefore at most

    (μ²+17/16)/(2μ)−1/4 = 113/144.

The integrated estimate for energy
solutions follows by finite-interval
approximation as in [402](../402-branch/PLAN.md#integrate-from-the-remote-past).
The chosen mass gives

    2Λ−113/144 > .86−113/144 > 1/16.

This particular margin with 402's
old mass 3/2 would require a faster
growing motion. Starting at time h
with Y_μ(h)=O(exp(2Λh)) by (1), let
h→−∞. The initial term tends to zero
and integration of the residual gives

    Y_μ ≤ 8d z²/(2Λ−113/144) ≤ 128d z².                    (9)

Apply this first up to any first time
with Y_μ=1/256. The strict bound
excludes such a time through t=0.
In particular |u|>.12 throughout.
The total field stays within .15
of Q, so winding remains +2 by a
straight-line deformation.

For the characteristic errors follow
the [transport estimate in 402](../402-branch/PLAN.md#integrate-from-the-remote-past).
Along either characteristic the decay
rate is 1/4 and the forcing is bounded
by 8Y_μ+d z² from the same field cap.
Indeed the derivative of
(17/16)u−|u|²u has norm below 8
there. The transported data from h
tend to zero in L² by (1). The spatially
continuous forcing from −∞ integrates
uniformly on compact time intervals by
(9), giving continuous representatives
and

    ‖v_e±e_x‖∞ ≤ 1025d z²/(2Λ+1/4) ≤ 1025d z².             (10)

### What to hand to the next calculation

Use [402's cut convention](../402-branch/PLAN.md#data-for-the-next-calculation)
at z=1. Put S₀=5·2⁹⁶. With nearest
integer rounding and ties upward, save

    A_m=nearest(S₀ Σ_j (U_j)_m),
    B_m=nearest((S₀/8) Σ_j jl (U_j)_m)

for |m|≤192 and use zeros outside.
Write f=A/S₀, g=8B/S₀ for the data
in Fourier coordinates. Require

    |f−Σ_j U_j|₁ ≤ 10⁻¹⁸,
    |∂x(f−Σ_j U_j)|₁ ≤ 10⁻¹⁸,
    |g−Σ_j jl U_j|₁ ≤ 10⁻¹⁸.                               (11)

Include all discarded frequencies in
these errors. Comparing f, f_x, g to
W, W_x, W_t at the cut gives sup
error below 10⁻¹⁷ each. Indeed the
exact first two fields cost at most
10⁻¹⁸ beyond (11) in field and slope
as above, and for velocity the extra
cost is at most Λ·10⁻¹⁸+20r J H.

At time zero now put e=u−f, e_t=u_t−g.
For comparison to W changing mass from
9/8 to 7/4 costs a factor of at most
14/9 in (9). The v_e and e_x terms are
unchanged and only the weighted field
term needs this factor. The cut error
in the new norm is below 32·10⁻¹⁷
since √(16π)<8 and

    8 √[(5/4)² + 1 + (7/4)²] < 32.

Changing to the cut data costs below
3·10⁻¹⁷ in each characteristic. Thus

    Y_{7/4} ≤ (14/9)128d+32·10⁻¹⁷ < 2⁻⁴⁵,
    ‖e_t+e/4±e_x‖∞ ≤ 1025d+3·10⁻¹⁷ < 2⁻⁴².               (12)

Both field and velocity have pointwise
errors below 10⁻¹² by the field bound
and averaging the two characteristics.
Test the three point predictions with
those allowances.

## Finite checks before scoring

Use standard Python, integers and exact
rational bounds. No tests of a candidate
before freezing the plan. Predict that
every check below passes. Keep all
misses, including equality on strict
tests. If a zero denominator, packing
failure or other control failure blocks
the proposal, record it. Failed checks
or a disagreement leave the affected
claims open.

### Files to supply

The driver `inbound.py` imports
[402-branch/branch.py](../402-branch/branch.py)
as `branch.py`. The independent verifier
`check.py` imports [402-branch/check.py](../402-branch/check.py)
as `check402.py`. Supply these unchanged
sources with the indicated names for
isolated runs. Each program also accepts
its corresponding original relative
path if the local name is absent. No
data from 402 are used.

Configure the imported driver functions
in memory with both parity ranges set
to all modes from −224 to 224 and the
core to all integers from −96 to 96.
Give both programs the current study
directory for their own data. Reuse
the unchanged elimination, derivative,
polynomial, packing and cut arithmetic
where applicable. In particular skip
the old parity, stationary identification,
growth, error and center checks. Apply
the ones above. The checker uses its
own mode indexing, full column tests
and bounds, with the checker of 402
for exact polynomial verification.

### Propose witnesses

Use the [matrix rules of 402](../402-branch/PLAN.md#propose-the-coefficients)
with grid step 1/S and increasing
indices. Round to nearest with ties
upward, including each entry to the
solver. Use its symmetric elimination
without pivoting, rounding each pivot
multiplier and each product before
subtraction, and rounding only at
division in back substitution. Form
untruncated products before selecting
rows. Use exact floors for v and l.

1. With θ=x/8 start q from the Fourier
   coefficients of

       exp(3iθ/2) [ (7/25) cos(θ/2)
           + i sin(θ/2) Σ_{j=0}^{79} binom(2j,j)(cos²(θ/2)/4)^j ].

   The cosine contributes 7/50 to
   each of m=1,2. The jth summand
   contributes, for k=0,…,2j, the value

       binom(2j,j) binom(2j,k) / 2^(4j+1)

   at m=2+k−j and its negative at
   m=1+k−j. Round after summation
   for each mode. Take ten Newton
   steps, solving M_q h=−F(q) on
   |m|≤224 and replacing q by q+h.
2. Solve the low block of M_q on I
   against the identity for B₀. Compute
   v,l using (4)'s floor rules.
3. Set the coefficient of index 1
   of p′ to one and solve all other
   rows of (M_q+v)p′=0 for the other
   coefficients through |m|=224.
   Normalize by the sum of the entries,
   rounding each quotient. Set the new
   coefficient at 1 to one minus the
   sum of the others. This gives p.
4. Keep U₁=−p/16 exactly. For j=2,…,22
   in order, solve on the full block
   through |m|=224

       [M_q+jl(jl+1/2)]U_j
           = −Σ_{a+b+c=j, a,b,c<j} U_a conj(U_b) U_c.

   This proposes the remaining fields.
   The proof needs only the checks on
   the witnesses, independent of the
   accuracy of these solves.

### Save four tables

Use signed integers in ASCII, comma
separators, no spaces, LF endings
including the final one.

* `modes.csv` with `m,q,p,v,rate`
  has 449 rows in increasing m from
  −224 to 224. Give m,S q_m,S p_m,
  S v,S l. Give v and rate columns
  on the first row only, then zeros.
* `inverse.csv` with `i,j,b` has
  37,249 rows giving i,j,S(B₀)_{ij}
  on I in increasing i then j.
* `curve.csv` with `j,m,u` has
  9,429 rows giving j,m,S(U_j)_m
  in increasing j from 2 through 22,
  then m from −224 through 224.
* `handoff.csv` with `m,field,step_velocity`
  has 385 rows giving m,A_m,B_m
  from −192 through 192 in order.
  The velocity is divided by eight
  before saving in units of 1/S₀.
  Record the digest of this exact file
  in any follow-up using these data.

### Independent verification

Check all headers, row counts, indices,
order, integer fields and zero rules.
Require every coefficient of q,p and
the U_j to have magnitude at most two
in field units. Both passes check all
test inequalities in (2)–(12), including
the constants used in their derivation,
the grid floors and rounding intervals
and the point forecasts. They use the
same cutoffs, without assuming any
Fourier coefficient vanishes by parity.
Take exact sums including all tails,
using the full supports through 3M
for cubic products. In |L F(q)|₁ use
the exact high denominators 1+m²/64.

The driver computes the low product
in k₀ by rows and sums absolute values
by column. Use q conj(q) times q for
the cubic in F(q) and 2(q conj(q))p
plus q² conj(p) for the potential terms
beyond −p in (5). For (7) multiply
W₀ by its conjugate first, then by W₀.
Compute the two sums in (11) directly.

The checker treats the saved data as
untrusted witnesses, without repeating
the elimination. Compute k₀ by applying
M_q to each unit column through
|j|=544 and multiplying the restricted
column by B₀. Compute F(q) with q²
first. Check the product derivative
using 2(p q) conj(q)+q² conj(p).
Verify the two adjacent grid points
for each root in (4) by squaring after
moving the remaining terms to the same
side and checking signs. For (7) square
W₀ before multiplying by its conjugate.
Reconstruct the two sums for (11) by
Horner recurrence for the value and
z derivative together at one, multiplying
the latter by l. Check both cut columns
including ties.

For (7) use the [signed integer packing
of 402](../402-branch/PLAN.md#independent-verification)
on the spatial coefficients with common
denominator 16S including U₁. The same
bound applies without any parity rule.
At fixed time degree and frequency any
two terms of the triple fix the third.
Thus each integer cubic coefficient
including any partial sum is bounded by

    (J+1)²(2M+1)²(32S)³ < 2⁵²².

This also covers the quadratic products.
Require input bounds for any packing in
the proposals too. Use base 2⁵³⁶ in the
driver and 2⁵⁴⁴ in the checker. Verify
small examples against ordinary products
including entries of magnitude 32S.
Use the entire time range 2 through 3J
in the residual even beyond the proposed
polynomial's degree.

Run all checks by default and allow
`--details` for printed margins. Allow
several minutes on one CPU, especially
for the enlarged systems in the driver.
