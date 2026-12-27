# 402 · Start the alternating motion in the remote past

[392](../392-crossover/) identifies which
motion dominates when two identical dips
first separate. [395](../395-oneleft/)
and [399](../399-singlezero/) settle a
finite launch with unequal dips. Can we
start a similar check for the **limiting
motion** that leaves the stationary wave
itself?

## Predictions

Use the damped complex equation on a ring
of length 16π,

    u_tt + u_t/2 = u_xx + (1−|u|²)u.

Repeat the [stationary dip of 355](../355-dip/)
twice. Write Q for the profile, with positive
current and Q(0)=Q(8π)>0 at its two shortest
arrows. Write P=P_B for the [fastest growing
field of 376](../376-periods/), normalized
by P(0)=1, P(8π)=−1. Put

    M_Q h = −h_xx+(2|Q|²−1)h+Q² conj(h),
    M_Q P = −y P,         Λ(Λ+1/2)=y,     Λ>0.

At time t set z=exp(Λt). Use the solution
characterized by

    (u−Q,u_t) = −(z/16)(P,ΛP)+O(z²)     as t→−∞.           (1)

Errors here are in H¹×L² with integrals
over the full ring. Changing the sign
just shifts space by 8π.

* Predict that (1) selects a unique complete
  solution. It is the limit of the alternating
  departures in 392 at a common clock time.
* Predict the solution has two turns for
  every t≤0, with |u|>.04 throughout.
  At time zero predict the following
  strict bounds on the real center values.

| Center | Field | Velocity |
| --- | --- | --- |
| 0 | .11 to .16 | below −.02 |
| 8π | .24 to .30 | above .02 |

* At time zero predict that the Fourier data
  in `handoff.csv` approximate this solution
  with error Y<2⁻⁴⁵ in the norm of 395,
  and both characteristic errors below
  2⁻⁴² in the [test of 399](../399-singlezero/PLAN.md#why-the-errors-control-the-derivatives).

Time zero in this study is the moment
the **leading** alternating amplitude is
1/16. The solution started moving in the
remote past. We leave the later crossings
and final winding for a separate study.
No earlier solution tables, new pilots
or forward time runs enter this test.

## Why this solution is the limit

Keep the notation of 392. On the repeated
cell the slower rate is λ, with
0<λ_A<λ<Λ<2λ. Take initial states
(u−Q,u_t) with growing coefficients c,b
in the equal and alternating directions.
Suppose b<0 tends to zero and

    |c|/|b|^(λ/Λ) → 0,    ‖(u−Q,u_t)‖ ≤ D(|c|+|b|)

for a fixed D. These include the dominant
alternating launches of 392 and pure
alternating launches. Shift time by

    T=log(1/(16 |b|))/Λ.

On every fixed time window the states at
T+t converge in H¹×L² to (1). To see this,
use the [two-term estimate of 392](../392-crossover/PLAN.md#two-growing-terms-in-the-nonlinear-estimate)
with size |c| exp(λs)+|b| exp(Λs) at
original time s. Its proof works with
|c|+|b| replacing ε in the initial norm
and the linear remainder. Indeed the size
grows at least at rate λ and bounds
(|c|+|b|) exp(λ_A s) for s≥0. The
quadratic error estimate uses 2λ>Λ.

At T+t the size tends to z/16, the equal
term vanishes and the linear remainder
vanishes since λ_A<λ. For every sufficiently
negative fixed t the size therefore lies
below the small departure threshold. The
[compactness argument of 392](../392-crossover/PLAN.md#when-the-two-launch-coefficients-compete)
gives a complete limit along a subsequence,
with (1) by the quadratic error. The same
uniqueness argument there applies with
exp(Λt) as the small size. The norm of
the difference divided by exp(Λt) at an
earlier time h is O(exp(Λh)). The integral
estimate multiplies this by at most a
constant times exp(C∫ₕᵗ exp(Λs) ds) for
fixed sufficiently negative t. Taking
h→−∞ proves equality there, then at all
later times. This also proves convergence
of the whole sequence. Pure launches give
existence. Reflection x↦−x followed by
conjugation preserves Q and P as in 392,
so uniqueness gives this symmetry of u,
including reality at the two centers.

## Certify the starting shape

Use real Fourier coefficients in exp(imx/8)
and write |h|₁ for their absolute sum.
Products use convolution and conjugation
reverses the indices. The sup norm is at
most |h|₁ and the norm of a product in
this space is at most the product of the
norms. Write |h_x|₁ for the sum weighted
by |m|/8. In the following, every sum over
the polynomial data includes its whole
support. All omitted coefficients are zero.

### A contraction on the even frequencies

Seek Q among fields with **even m** and
real coefficients, so they repeat after
8π and obey the reflection symmetry.
The phase and translation modes iQ,Q_x
have imaginary coefficients and lie outside
this real space. We will verify the inverse
estimate we need directly.

Let q be a proposed finite series and set

    F(q)=−q_xx−q+q² conj(q),        D=1−∂xx,
    M_q=D+V,      Vh=2(|q|²−1)h+q² conj(h).
    V₀=2 |q conj(q)−1|₁ + |q²|₁.

Thus |Vh|₁≤V₀ |h|₁. Take J₀={even m,
|m|≤96}. Use a proposed real matrix B
on J₀. Let L act as B on this block
and as D⁻¹ on all other even modes. Use
the following column bounds, with maximum
over the possible input columns j.

    b₀=max(1,max_j Σ_{i∈J₀} |B_{ij}|),
    k₀=max_j Σ_{i∈J₀} |δ_{ij}−Σ_{h∈J₀} B_{ih} (M_q)_{hj}|
                 + V₀/(1+(98/8)²).                          (2)

Here j in the first line belongs to J₀.
In the second line use **all** even j.
The low-row sum is zero outside
|j|≤96+2M for cutoff M on q, since

    (M_q)_{hj}=(h²/64−1)δ_{hj}
          +2(q conj(q))_{h−j}+(q²)_{h+j}.

The last term of (2) bounds the remaining
rows of I−L M_q, since the identity and
the diagonal part cancel there. Require

    b₀≤10⁴,      k₀≤1/2,      |q|₁≤4,
    |L F(q)|₁≤r/4,            r=2⁻⁸⁰,
    |F(q)|₁≤10⁻²².                                        (3)

In particular the finite square matrix B
is invertible since its product with the
low square block of M_q differs from the
identity by norm below one. On |h|₁≤r
solve by the map

    h ↦ −L F(q)+(I−L M_q)h
                 −L [h² conj(q)+2 q |h|²+|h|²h].

The combined linear operator is bounded
on the full sequence space by (2).
The nonlinear part has Lipschitz constant
at most b₀(6|q|₁ r+3r²)<1/4, by expanding
differences of products. Thus the map is
a contraction of the closed ball into
itself. At a fixed point the tail equation
expresses the high coefficients via D⁻¹
of an absolutely summable sequence. Thus
Dh is absolutely summable too. Invertibility
on the low block and the nonzero diagonal
elsewhere give F(q+h)=0. The resulting
classical solution Q=q+h is smooth by the
equation. Since (|m|/8)/(1+m²/64)≤1/2,

    |Q−q|₁≤r,     |Q_x−q_x|₁≤
      [ |F(q)|₁+V₀ r+3|q|₁ r²+r³ ]/2 <10⁻²¹.              (4)

### Identify this stationary solution

Require

    .19+r < q(0) < .21−r,       q(4π)<−.95−r,
    Im q_x(0)>.6+10⁻²¹,
    (44/7)[1−Σ_m (q conj(q))_m²+500r] < 1.25.              (5)

The first three checks give nonconstant
radius and positive current. For a stationary
wave the energy on one 8π cell equals
2π times one minus the spatial mean of
|Q|⁴, by integration against Q. The mean
for q is the displayed sum of squares.
The error is at most 4(4+r)³ r<500r.
Hence (5) identifies the dip by [355](../355-dip/PLAN.md#which-stationary-waves-can-cost-at-most-125).
At zero and 4π the field is real with
imaginary derivative. These two extrema
of the radius must be the minimum and
maximum in that order since there is
only one excursion. This fixes phase
and translation as well.

### The mode that alternates

Define

    A=Q(0)²,    B₁=Q(4π)²,    C=2−A−B₁.

From [376](../376-periods/PLAN.md#two-nearby-rates-and-one-very-slow-one)
and its [eigenvalue bounds](../376-periods/bands.csv)
we have

    y=√(A²−AC+C²)−(A+C)/2,   .45<y<.46.
    Λ=√(y+1/16)−1/4,        .46<Λ<.48.

Take S=2¹⁶⁰. Compute a rational estimate
v of y by replacing Q by q in A,B₁,C
and the formula for y, then rounding down
to a multiple of 1/S. Put l equal to
√(v+1/16)−1/4 rounded down on that same
grid. Require .45<v<.46, .46<l<.48.
Both errors satisfy

    |y−v| < 20r,       |Λ−l| < 20r.                        (6)

Indeed A and B₁ change by at most 3r
each, C by at most 6r since |Q|≤1.
The root in y is a norm of the pair
with coordinate vectors of unit norm,
so that y changes by at most 3/2 times
the sum of the coordinate errors before
rounding. The derivative of the root for
Λ is less than one throughout the range
and 1/S=r².

Use a proposed p with **odd m** and real
coefficients. Require

    p(0)=1,       |p|₁≤4,         |p_x|₁≤4,
    E=8 [ |(M_q+v)p|₁ + 29r |p|₁ ] ≤ 2 · 10⁻¹⁹.           (7)

This E bounds ‖(M_Q+y)p‖₂. Indeed at
each point the difference of the two
potentials has operator norm at most
3(2+r)r<9r, and √(16π)<8.

Use the real L² product and write p=βP+w,
w perpendicular to P. Both p and P reverse
under translation by 8π. On that subspace,
the only other negative eigenvalue of M_Q
is −y_A with 0<y_A<10⁻¹², by 376. The
nearby eigenvalue −y_C belongs to the
other subspace. Hence M_Q+y on this
orthogonal complement has spectrum above
.44. In particular

    ‖w‖₂≤3E,       ‖w_x‖₂≤4E,      ‖w_xx‖₂≤10E.

For the first derivative use the quadratic
form and ‖w_x‖₂²≤‖w‖₂ E+‖w‖₂² since
the potential is bounded below by −1.
The second derivative follows directly
using potential norm at most 3 including y.
For any periodic h use

    ‖h‖∞² ≤ ‖h‖₂²/(16π)+2‖h‖₂ ‖h_x‖₂.

It follows that ‖w‖∞≤5E and ‖w_x‖∞≤9E.
Now β=1−w(0)>0. Substituting
P=(p−w)/β yields

    ‖P−p‖∞ ≤ 40E,       ‖P_x−p_x‖∞ ≤ 40E.                  (8)

## Follow the motion up to time zero

Use a finite polynomial of degree J=22
in the growing amplitude z. Write

    W=Q−z P/16+Σ_{j=2}^J z^j U_j,
    W₀=q−z p/16+Σ_{j=2}^J z^j U_j = Σ_{j=0}^J z^j U_j.

Here U₀=q, U₁=−p/16. The U_j are finite
Fourier series. The first two terms of W
use the **exact** fields. Its residual in
the wave equation therefore has zero
constant and linear coefficients by the
two equations for Q and P. The polynomial
W₀ is used to estimate the other coefficients.

### A bound on all later terms

Require

    H=Σ_{j=1}^J |U_j|₁ < .14.
    D_j = Σ_{a+b+c=j} U_a conj(U_b) U_c,
    R_j = [j l(j l+1/2)−∂xx−1] U_j + D_j,
    Σ_{j=2}^{3J} |R_j|₁ < 10⁻¹⁷.                            (9)

Set U_j=0 for j>J. By (4), (7), (8),
the sum of the sup errors in replacing
q,p by Q,P in W₀ is at most
r+40E/16<10⁻¹⁸. The same bound on their
derivative errors uses 10⁻²¹+40E/16.
The sum of the sup norms of the coefficients
for either list is below 5.

In all cubic coefficients together the
sum of the sup errors is at most
3·5²·10⁻¹⁸ by changing one factor at a
time. For the linear terms of degree at
least two only l changes, at a total cost
at most 20r(J²+J/2)H since l+Λ<1.
Consequently the **pointwise** residual
satisfies

    |W_tt+W_t/2−W_xx−(1−|W|²)W| ≤ d z²,
    d=10⁻¹⁶,                 0<z≤1.                        (10)

Also |W−Q|≤(.14+10⁻¹⁸)z. This gives
|W|<1.15 everywhere for t≤0 and
|W|>.049 using (5).

### Integrate from the remote past

For e=u−W put v_e=e_t+e/4 and

    Y_μ²=∫ ( |v_e|²+|e_x|²+μ² |e|² ) dx,       μ=3/2.

With Y_μ≤1/256 the same [estimate as in
395](../395-oneleft/PLAN.md#an-error-bound-for-any-proposed-motion)
gives ‖e‖∞≤Y_μ and

    Y_μ′ ≤ (41/48) Y_μ + 8d z².

Indeed 3(1.15+1/256)² < 2(μ²+17/16)
and (μ²+17/16)/(2μ)−1/4=41/48. This
integrated estimate also holds for energy
solutions by approximation on any bounded
time interval, as in [355](../355-dip/PLAN.md#what-compactness-gives-without-the-lower-barrier).
By (1) the initial error at any sufficiently
negative h is O(exp(2Λh)). Starting at h
and letting h→−∞ eliminates this term since
2Λ−41/48>1/16. Thus

    Y_μ(t) ≤ 8d z²/(2Λ−41/48) ≤ 128d z².                   (11)

This stays strictly below 1/256, so by
continuity the estimate holds through time
zero. In particular |u|>.04 and the wave
stays homotopic to Q through nonzero fields,
giving two turns.

To control the two characteristic errors
v_e±e_x use the [transport equations in
399](../399-singlezero/PLAN.md#why-the-errors-control-the-derivatives).
Apart from the decay term at rate 1/4
their forcing is bounded by 8Y_μ+d z²
in sup norm. Solve along the two straight
characteristics. The translations of the
initial data at h multiplied by the decay
factor tend to zero in L² by (1).
The forcing is continuous in space and
time by H¹ embedding and its integral
converges uniformly from −∞ on bounded
time intervals by (11). This representation
holds in L² by the translation formula
for the forced transport equation, obtained
first for smooth data and then by density.
Thus both characteristic errors have
continuous representatives and

    ‖v_e±e_x‖∞ ≤ 1025d z²/(2Λ+1/4) ≤ 1025d z².             (12)

In particular the time and space derivatives
used below are continuous. Equations
(10)–(12) apply to a single proposed
polynomial without needing convergence of
an infinite power series.

## Data for the next calculation

At t=0 set z=1. Use M=224 for all proposed
series through (9), then save only |m|≤192
to match the [polynomials in 395](../395-oneleft/PLAN.md#each-step-is-a-polynomial).
Set S₀=5·2⁹⁶. For each saved m define

    A_m = nearest integer to S₀ Σ_j (U_j)_m,
    B_m = nearest integer to (S₀/8) Σ_j j l (U_j)_m.

Round halfway cases up. Use zero for both
outside this range. At the cut put

    f=A/S₀,      g=8B/S₀.

Here A and B denote the Fourier arrays
in this section. Require

    |f−Σ U_j|₁ ≤ 10⁻¹⁸,
    |∂x(f−Σ U_j)|₁ ≤ 10⁻¹⁸,
    |g−Σ j l U_j|₁ ≤ 10⁻¹⁸.                               (13)

Include every discarded frequency.
Thus f, f_x and g approximate W, W_x
and W_t at the cut to within 10⁻¹⁷ each
in sup norm. For velocity the extra cost
is at most Λ·10⁻¹⁸+20r J H. For the field
and derivative use the errors after (9).

Now take e=u−f and e_t=u_t−g at this
cut. The change in characteristic errors
from (12) is below 3·10⁻¹⁷. The change
in Y_{7/4} is below 32·10⁻¹⁷ by the three
component bounds, the triangle inequality
and √(16π)<8. For the earlier comparison
with W increase (11) by a factor 7/6
to change the mass. Therefore

    Y_{7/4} ≤ (7/6)128d + 32·10⁻¹⁷ < 2⁻⁴⁵,
    ‖e_t+e/4±e_x‖∞ ≤ 1025d + 3·10⁻¹⁷ < 2⁻⁴².              (14)

The field and velocity errors are each
below 10⁻¹² at every point. For velocity
use the characteristic average and the
field bound divided by four. Test the
center forecasts using f,g with these
allowances. This completes the estimates
to be supplied to a later study.

## Finite challenges before scoring

Use standard Python on one CPU. Use integers
and exact rational bounds throughout. The
new numerical forecasts are untested.
The preceding proof and the uses of earlier
studies require review. Retain misses on
each hypothesis, including equality on
strict comparisons. Retain diagnostics if
a proposed series fails. If a division by
zero or a coefficient outside the packing
bounds prevents a proposal, record the
failure and stop. A failed hypothesis or
disagreement leaves the conclusions using
it open.

### Propose the coefficients

The construction here only supplies
witnesses. The checks in (2)–(14) must
pass on the actual saved numbers. No
convergence assumption on a matrix solver
or Newton iteration enters the proof.

For the proposals represent coefficients
as integers in units of 1/S with S=2¹⁶⁰.
Use nearest rounding with ties toward
positive infinity except for v,l, where
we specified floors. When forming matrices
or right sides evaluate each expression
exactly from the current coefficients,
rounding at entry to the solver. Keep
all harmonics through |m|=M=224 of the
required parity, in increasing order.
The restricted matrix uses the corresponding
rows and columns. Products are ordinary
linear convolutions before restriction.

Use symmetric elimination without pivoting.
For a pivot k compute each multiplier
A_ik/A_kk rounded to the working grid.
Subtract its product with the pivot row
from row i>k on the trailing upper triangle
and from every right side. Round each
product to the grid before subtraction.
Use symmetry for lower entries in subsequent
steps. In back substitution compute the
numerator with exact products and round
the quotient once. Use the same rule
for any number of right sides.

1. For q start from the repeated part
   of [395](../395-oneleft/PLAN.md#launch-and-predictions).
   With θ=x/8 use

       exp(iθ) [cos(θ)/5+i sin(θ) Σ_{j=0}^{23} binom(2j,j)(cos²(θ)/4)^j].

   Expand by binomial coefficients and
   round each frequency. Take ten steps,
   solving M_q h=−F(q) on the even
   frequencies and replacing q by q+h.
   Use the last q for the rest of the work.
2. On J₀ solve the low square matrix of
   M_q against the identity, taking its
   solution columns as the proposal B.
   Compute v and l from q by integer
   square roots with (6)'s floor rules.
3. On the odd frequencies seek a vector
   p′ by fixing p′₁=1 and solving all
   other rows of (M_q+v)p′=0 for the
   remaining coefficients. Divide by the
   sum of the entries and round, then set
   p₁ to one minus the sum of the others
   to restore the exact normalization.
4. Keep U₁=−p/16 exactly. For j=2,…,22
   in order solve

       [M_q+j l(j l+1/2)] U_j
           = −Σ_{a+b+c=j, a,b,c<j} U_a conj(U_b) U_c

   on the frequencies m with m−j even.
   This is the equation R_j=0 restricted
   to those frequencies before proposal
   rounding. It defines all remaining
   U_j used for the cut.

### Save four tables

Store signed integers with these fields
and row orders.

* `modes.csv` has 449 rows. Give m,
  S q_m, S p_m, S v, S l in increasing
  m from −224 through 224. Give the two
  scalar entries on the first row alone
  with zeros below them.
* `inverse.csv` has 9,409 rows. Give i,j,
  S B_ij in increasing i then j on J₀.
* `curve.csv` has 9,429 rows. Give j,m,
  S (U_j)_m in increasing j from 2 through
  22 then m from −224 through 224.
* `handoff.csv` has 385 rows. Give m,A_m,B_m
  in increasing m from −192 through 192.
  Use header `m,field,step_velocity`,
  ASCII, comma separators, no spaces and
  LF line endings including the final one.
  The last column represents velocity
  divided by eight in units of 1/S₀.
  For later reuse record the digest of
  this exact table in the later study.

### Independent verification

Check all integer fields, headers, ordering,
row counts and zero conventions. Require
q to vanish at odd indices, p at even
indices and each U_j at m−j odd.
Require every coefficient of q,p and U_j
to have magnitude at most 2 in field units.

Both passes check (2)–(9) with the explicit
tests (3), (5), (7), (9) and the scalar
ranges and floors from (6). Check all
numerical inequalities used for (4),
(6), (8), (10)–(14), the two cut arrays
including the rounding convention and
(13), and both center forecasts with
the stated allowances. For |L F(q)|₁
use the exact sum, including every tail
frequency through 3M. Use exact rationals
in the estimates including the denominators
1+m²/64. Check the upper bounds in (3)
and (7) even if a weaker estimate might
suffice. Predict that all tests pass.

* The driver uses (2) by forming the
  finite matrix product and summing
  absolute values by column. Use full
  products for the residual of q and
  the formula 2(q conj(q))p+q² conj(p)
  for the potential terms beyond −p.
  For the cubic coefficients in (9)
  form W₀ conj(W₀) first, then multiply
  by W₀, retaining all degrees through 3J
  and all harmonics through 3M.
* The checker reads the proposals as
  untrusted witnesses. It need not reproduce
  the elimination. Check (2) by applying
  the derivative to each even unit column
  through |j|=544, truncating to J₀
  before multiplying by B. Check the
  residual of q as q² times its conjugate.
  Use both terms of the product derivative
  applied directly to p. For v,l check the
  two adjacent grid points by exact squaring
  after moving all other terms to the same
  side and checking signs. For the cut
  reconstruct both sums by evaluating W₀
  and its z derivative together by Horner
  recurrence at z=1, then multiply the
  derivative by l. Check each stored
  rounding interval including ties.
  For (9) square W₀ first, then multiply
  by its conjugate. Check the full residual
  independently including all coefficients
  outside the proposed support.

For (9) represent all U_j exactly with
common denominator 16S. Use signed integer
packing for the spatial products as in
[395](../395-oneleft/PLAN.md#check-the-proposed-polynomials).
For fixed time degree and frequency,
specifying two input indices of each kind
determines the others, so the integer cubic
coefficients have magnitude bounded by

    (J+1)²(2M+1)²(32S)³ < 2⁵²².

This covers intermediate partial sums
and also bounds the smaller quadratic
products. Use base 2⁵³⁶ in the driver,
2⁵⁴⁴ in the checker, and compare small
signed examples to ordinary convolutions
including entries of magnitude 32S.
Use this packing in proposals only when
its input bounds hold. Keep the scalar
matrix and cut calculations separate.

Run all these checks by default. Also
accept `--details` to print the main
bounds and margins to aid review. Expect
seconds to a few minutes on one CPU.
