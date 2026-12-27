# 427 · Which way does a switch move?

Change the preparation time in
[410](../410-boundaries/). If a
setting is just on the edge between
keeping two turns and losing one,
does a longer preparation push the
edge left or right?

We predict a direction and a rate
for **every simple switch at a dip**.
Two terms nearly cancel at equal
weights. Because their decay rates
are different, the cancellation need
not last even when the two rates
are extremely close.

## Prediction and scope

Keep exactly the [launches of 410](../410-boundaries/PLAN.md#choose-comparable-motions).
Take the complex wave

    u_tt + u_t/2 = u_xx + (1−|u|²)u

on the 16π ring with reflection and
conjugation. About the repeated dip Q
use the H¹×L² state X=(u−Q,u_t). The
two growing fields P_C and P_B both
have value one at the first minimum,
x=0. At x=8π their values are one and
minus one. The rising states are

    G_C=(P_C,λP_C),   G_B=(P_B,ΛP_B).

Write δ=Λ−λ, ρ=Λ/λ. By [392](../392-crossover/rates.csv)
at damping 1/2 we have

    .46<λ<Λ<.48,       1.72·10⁻⁷<δ<1.73·10⁻⁷.

Use the two fixed signs σ,τ from 410.
In shifted time s=t−T the pure launch is

    X(−T)=A exp(−λT)G_C+B exp(−ΛT)G_B,
    A=σ(1−a),       B=τa,         0≤a≤1.                     (1)

Compare with the complete motion Z(s,A,B)
of 410 with leading terms A exp(λs)G_C
and B exp(Λs)G_B in the remote past.

Take any setting a₀ giving a single dip
as the final profile of the complete
motion. Either winding magnitude is
allowed. Write d for its contact order
from [422](../422-counting/PLAN.md#count-near-the-original-dip-changes).
In particular a₀ is interior. Put

    ν=3λ−Λ,        λ < λ+2δ < ν.

For d=1 the unique nearby pure switch
at a_T should satisfy

    a_T−a₀ = D(T,a₀) + O(exp(−νT)),
    D(T,a) = σ a exp(−λT) [H a² exp(−2δT) − L(1−a)²]
                        / [1−a+ρa].                          (2)

We predict L,H>0 as specified below.
The same error bound should hold on
differentiating (2) once in T. Thus
for large T the switch approaches a₀
strictly increasingly when σ=+1 and
strictly decreasingly when σ=−1. In
both cases this is independent of τ.
The half-ring shift changes τ to −τ
and preserves all switch locations
even at fixed T, exchanging the sites.

At d=2 any changes that survive near
a₀ should also lie on the side −σ.
They need not obey the second term
in (2). We give bounds below for all
orders. We do not assume a sign rule
at standing waves, or infer that all
contacts are simple. This study will
not locate a₀. Its finite checks concern
the coefficients of (2), including
cancellation in D. They do not give
a numerical error constant or a
preparation time guaranteeing its
prediction for an actual switch.

## Why the correction has only two terms at this scale

Use spatial means and the real
plane product. Define

    N_C = mean |P_C|²,          N_B = mean |P_B|²,
    I_C = −3 mean (Q·P_C)|P_C|²,
    I   = −mean [2(Q·P_B)(P_C·P_B)+(Q·P_C)|P_B|²],

    c20 = I_C / [N_C (2λ+1/2) λ],
    c02 = I   / [N_C (2λ+1/2) (2Λ−λ)],
    c11 = 2I  / [N_B (2Λ+1/2) λ],

    L = ρ c20−c11,              H = −ρ c02.                  (3)

Let S(t) be the linearized evolution at
Q. Its two growing projections have
scalar coefficients, for j=C,B,

    l_j(w,v) = mean P_j·[v+(λ_j+1/2)w] / [(2λ_j+1/2)N_j],

where λ_C=λ and λ_B=Λ, by
[392](../392-crossover/PLAN.md#data-and-predictions).
Use their sum ΠX=Σ_j l_j(X) G_j.
On the reflected space the complementary
evolution obeys

    ‖S(t)(1−Π)‖ ≤ K exp(−bt),     t≥0,      b>0.

Indeed [376](../376-periods/PLAN.md#count-all-growing-directions)
gives one more growing field and two
zero fields before reflection. All
three reverse under conjugation after
reflection. For iQ and Q′ this follows
directly. In [376, (3)](../376-periods/PLAN.md#the-two-columns-for-every-root)
for the third field, the signed square
root of |Q|²−min|Q|² is odd. The
numerator of W there is fixed by
the symmetry, as is Q, so both fields
of that span reverse. The remaining
positive spectrum has a gap by compact
resolvent. Apply the [decay argument
of 410](../410-boundaries/PLAN.md#exponential-splitting)
including the decaying parts of the
two negative modes kept here.

### The complete motion to second order

Use bounded amplitudes A,B, allowing
complex extensions in the sense of
[410](../410-boundaries/PLAN.md#analyticity-in-the-setting).
The same integral contraction works
for independent amplitudes in any
fixed bounded ball, by taking s₀
sufficiently negative. At s≤s₀ write

    Z₁(s)=A exp(λs)G_C+B exp(Λs)G_B,
    F(w,v)=(0,−2(Q·w)w−|w|²Q−|w|²w).

In the complexification all real
products are extended bilinearly.
Let F₂ omit the cubic term. Then

    Z(s)=Z₁(s)+∫_{−∞}^s S(s−r) F₂(Z₁(r)) dr
                   + O(exp(3λs)).

Indeed Z−Z₁=O(exp(2λs)) by (3) of
410. Thus F(Z(r))−F₂(Z₁(r)) is
O(exp(3λr)), which integrates with
‖S(s−r)‖≤K exp(Λ(s−r)). The error
also holds for both first amplitude
derivatives on smaller balls by
Cauchy's formula.

The half-ring shift fixes Q,P_C and
negates P_B. Thus l_C sees only the
two squares in the quadratic term,
and l_B sees only the mixed product.
In particular no A² contribution can
grow at rate Λ in the second projection.
Taking the products gives the numerators
I_C,I and 2I respectively. In the last
one both cross terms enter. Since
l_j S(t)=exp(λ_j t) l_j, integration
of a forcing exp(κs) gives the factor
1/(κ−λ_j). This proves, with
X₁=exp(−λT), X₂=exp(−(λ+2δ)T),

    exp(λT) l_C Z(−T,A,B)
      = A + c20 A² X₁ + c02 B² X₂ + O(exp(−2λT)),
    exp(ΛT) l_B Z(−T,A,B)
      = B + c11 AB X₁ + O(exp(−νT)).                        (4)

The larger error scale exp(−(2λ−Λ)T)
from [414](../414-delays/PLAN.md#step-9-how-close-are-the-finite-launch-switches)
would arise in the second line from
the missing square.

## Match at one fixed time

The formulas at launch alone need
not predict a switch. We prove that
two adjusted amplitudes suffice to
follow the nonlinear motions to much
smaller error.

Write Y_T(s) for the pure motion
from (1). Choose s₀<0 fixed and
sufficiently negative. Use a small
complex neighborhood of a₀ throughout.
On −T≤s≤s₀ both motions have size
O(exp(λs)), uniformly in all large T
by [414, Step 9](../414-delays/PLAN.md#step-9-how-close-are-the-finite-launch-switches).
This also holds for the complete
motion with amplitudes varied in a
fixed small ball. At s₀ the pure and
complete states with the original
amplitudes are within O(exp(−ΔT)),
Δ=2λ−Λ>0, by the same estimate.

At this fixed time solve for adjusted
amplitudes U,V by

    Π Z(s₀,U,V) = Π Y_T(s₀).                                 (5)

For the inverse, take the two scalar
projections scaled respectively by
exp(−λs₀), exp(−Λs₀). By (4) with
T replaced by −s₀ the map of amplitudes
is identity plus an analytic perturbation
with derivative as small as desired.
Use contraction on a small closed ball
around (A,B) by subtracting this
perturbation from the new right side.
Thus U,V depend analytically on a and
differ from A,B by O(exp(−ΔT)), allowing
constants depending on s₀.

### A decaying difference

Let R(s)=Y_T(s)−Z(s,U,V). Its stable
projection at −T has size O(exp(−2λT))
since both leading fields belong to Π.
Its growing projection vanishes at s₀.
The forcing difference is bounded by
K exp(λs)‖R(s)‖. Integrate the stable
part forward and the growing part
backward. For −T≤s≤s₀ this gives

    ‖R(s)‖ ≤ K exp(−2λT−b(s+T))
        + K ∫_{−T}^s exp(−b(s−r)) exp(λr) ‖R(r)‖ dr
        + K ∫_s^s₀ exp(−λ(r−s)) exp(λr) ‖R(r)‖ dr.

In the norm sup exp(b(s+T))‖R(s)‖
the two integral bounds cost at most
K exp(λs₀)(1/λ+1/b) times this norm.
Their K can be chosen independent of
s₀, since only the linear estimates
and size bounds for bounded amplitudes
are used. Take s₀ negative enough to
make the factor less than half. Thus

    ‖R(s)‖ = O(exp(−2λT−b(s+T))),
    ‖Π R(−T)‖ = O(exp(−3λT)).                                 (6)

For the second estimate use only the
last integral at s=−T. At any later
**fixed** s beyond s₀ the difference
is O(exp(−(2λ+b)T)), by the finite-time
analytic dependence of 410 on a possibly
smaller complex neighborhood. Cauchy's
formula gives the same bound for the
first derivative in a there.

At the launch, use (4) on U,V and
(6) for both projections, noting
exp(ΛT) exp(−3λT)=exp(−νT).
The two amplitude errors are now
O(X₁). Substitute this estimate in
the quadratic products in (4) to get

    U=A−c20 A² X₁−c02 B² X₂ + O(exp(−νT)),
    V=B−c11 AB X₁ + O(exp(−νT)).                              (7)

### Differentiate in preparation time

Here a dot denotes a derivative in
T **at fixed shifted time** s. The
derivative of Y_T solves the variational
equation along Y_T with initial state

    Ẏ_T(−T) = F(Y_T(−T)).                                   (8)

Indeed let x(T) be the launch vector
(1) and Φ_t the flow in displacement
coordinates. With a small change h
compare, at elapsed time s+T, the
initial data Φ_h(x(T+h)) and x(T).
The derivative of the first at zero is
x′(T) plus the full vector field at x(T).
The linear part cancels x′(T) exactly.
These data are smooth in space. The
time derivative at h=0 follows directly
from the linear generator on H²×H¹ and
the integral of the continuous forcing.
Small negative h is also allowed by
local contraction using the wave group
backward over a short interval. For
example the undamped free wave gives
a bounded group on compact time intervals
by Fourier series, and damping, the
potential and the polynomial remainder
are locally Lipschitz additions in the
state space. This argument needs no
time analyticity for general waves.

The initial value in (8) is O(exp(−2λT)).
Propagation to s₀ using ‖S(t)‖≤K exp(Λt)
and the integrable bound O(exp(λs))
on F′(Y_T) gives Ẏ_T(s₀)=O(exp(−ΔT))
by Gronwall as in 414. The inverse in
(5) then gives U̇,V̇=O(exp(−ΔT)).
Write Z here with arguments s,U,V.
Then Ż=O(exp(λs−ΔT)) and its stable
part at −T is O(exp(−2λT−ΔT)), by
the first amplitude derivatives of
the expansion before (4).

The derivative Ṙ has zero growing part
at s₀, stable initial part O(exp(−2λT))
and forcing

    F′(Y_T)Ṙ + [F′(Y_T)−F′(Z)] Ż.

Its norm is bounded by K exp(λs)
times ‖Ṙ‖+‖R‖. Thus the same weighted
estimate, now with the term from R
already bounded by (6), proves (6)
for Ṙ as well. The later fixed-time
estimate also extends to Ṙ by the
variational equations with bounded
derivatives over that interval.

At s=−T take the projections of (8)
and scale them as in (4). The quadratic
terms now carry factors λ, 2Λ−λ and λ
respectively since no integration is
used. For Ż the same scaling gives
(U̇,V̇) up to O(X₁) times their size,
by amplitude differentiation in (4)
with the observation time held fixed.
Since Π Ṙ(−T)=O(exp(−3λT)) we get
(U̇,V̇)=O(X₁) first, then

    U̇=λ c20 A² X₁+(2Λ−λ)c02 B² X₂ + O(exp(−νT)),
    V̇=λ c11 AB X₁ + O(exp(−νT)).

This proves (7) with its differentiated
error. Derivatives of the errors in a
are again bounded on smaller disks.

## Translate back to the setting

Near any interior setting write

    U = σ(1−a′) exp(λh),      V = τa′ exp(Λh).

Indeed for fixed signs the function

    g(a)=log a−ρ log(1−a)

has g′(a)=1/a+ρ/(1−a)>0 and takes
every real value there. Use

    g(a′)=log(τV)−ρ log(σU)

then recover h from either equation.
Both functions are analytic on a local
complex extension. For the complete
motion this change of variables gives
the original arc at a′ with the clock
advanced by h. This follows by uniqueness
at negative times in 410, since translating
time multiplies the two leading amplitudes
by the indicated factors.

Taylor expansion of the logs in (7)
gives, uniformly near a₀,

    g(a′)−g(a) = σ [ L(1−a)X₁−H a² X₂/(1−a) ]
                       + O(exp(−νT)),
    a′ = a−D(T,a)+O(exp(−νT)),         h=O(X₁).              (9)

Both statements allow one T derivative
with the same error since X₁² decays
faster than exp(−νT). They also allow
differentiation in a on a smaller disk.
The vanishing dependence on τ in D
comes from the square in U and division
by B in the log of V.

### The local test

At a sufficiently late fixed shifted
time use the [scalar dip test of
422](../422-counting/PLAN.md#a-scalar-test-valid-on-a-whole-neighborhood)
at the limiting dip. On the complete
motion at a′ and with the time shift h
its value takes the form

    (a′−a₀)^d J(a′,h),          J(a₀,0)≠0,

with J analytic. Indeed dependence
on both parameters at this fixed time
is analytic by the amplitude formulas.
For every fixed sufficiently small
h the order in a′−a₀ is the same d
by the checkpoint invariance in
[414, Step 3](../414-delays/PLAN.md#step-3-read-the-first-failure-of-the-local-test).
Thus each lower coefficient vanishes
identically in h. This is the [varying
time argument of 422](../422-counting/PLAN.md#from-ratios-to-a-count-of-changes).

Pass to the pure launch at the same
fixed time. By (6) and its derivative
estimates the test divided by J(a′,h)
is now

    (a′−a₀)^d + O(exp(−(2λ+b)T)),                            (10)

also with the first derivatives of the
error in a and T. Indeed the scalar test
has locally bounded first and second
derivatives and the state derivatives
of the two matched curves are bounded.
Every nearby change is a real zero,
and conversely, by 422. Equations
(9) and (10) imply that each of them
satisfies

    a−a₀ = D(T,a₀)+O(exp(−νT)+exp(−(2λ+b)T/d)).

Here D(T,a)−D(T,a₀)=O(X₁|a−a₀|),
which can first be absorbed to bound
|a−a₀|, then substituted in the same
estimate.

For d=1 there is exactly one switch
by 422. The a derivative of (10) is
1+O(X₁), so this switch depends
differentiably on T. By implicit
differentiation it has derivative

    ∂_T D(T,a_T)+O(exp(−νT))
        = ∂_T D(T,a₀)+O(exp(−νT)),

using the O(X₁) bound on ∂_a∂_T D
in the second step. This proves (2)
and its derivative assertion. Since
b>0, at both d=1 and d=2 the error
in the displacement is o(X₁). Thus
with L positive every such nearby
change has sign(a−a₀)=−σ eventually.
For d=1 the dominant term in ∂_T D
has sign σ. For d=2 this argument
does not give monotonicity or force
a change to survive.

## Where the terms cancel

Suppose L,H are positive. For fixed
T≥0 the sign inside the brackets of
(2) changes from negative to positive
at

    a_c(T) = 1/[1+√(H/L) exp(−δT)].                           (11)

Thus a_c increases to one, even if
the rate difference is tiny. At
equal weights the comparison is
between H exp(−2δT) and L. We predict
H slightly larger than L. Treating
the rates as identical inside the
brackets would then give the wrong
eventual sign here. This compares
terms of the expansion. A switch at
one half, or a reversal of its actual
drift at any particular T, is not a
consequence.

## Finite checks before scoring

Use integers and rational enclosures
in standard Python, on one CPU. No
pilot calculations or trajectory
simulations. Check all headers, row
orders, lengths and fields. Keep any
missed forecasts, including equality
on a strict test. Treat any failed
control, unresolved rounding or
disagreement as unresolved for the
affected conclusions.

### One more eigenfield

Use [402's modes.csv](../402-branch/modes.csv)
unchanged. Accept the same local name
or the sibling file. Require its exact
header, 449 rows, frequency order,
parities and SHA-256 digest

    454305a7fe121e5e5ae2206deccbe0d4b76c571dc46b70369d182dc35073893c

on both routes. Use the [verification
of 402](../402-branch/check.py) for
the stationary solution Q and its
finite approximation q. The proposal
code may use [branch.py](../402-branch/branch.py)
unchanged, local or from that sibling.
The checker imports neither program.

Take r=2⁻⁸⁰ and S=2¹⁶⁰. In exp(imx/8)
the input fields have real coefficients
in units of 1/S for −224≤m≤224. Use
even m for q and odd m for the input
p_B. Write

    a=q(0)²,       b=q(4π)²,        c=2−a−b,
    f(x,y)=√(x²−xy+y²)−(x+y)/2.

Round f(a,b) and f(a,c) **down** on
the same grid of spacing 1/S to get
v_C,v_B respectively. For each v
round √(v+1/16)−1/4 down on that grid
to get t_C,t_B. Require .45<v<.46,
.46<t<.48 in each case and check the
B pair against the input first row,
with zeros in those columns thereafter.

For the new field p_C use all even
m in this range. Use the [proposal
rule of 402](../402-branch/PLAN.md#propose-the-coefficients),
step 3, replacing v by v_C and the
odd block by this even block. Fix
the coefficient of frequency zero to
one instead of frequency one. Solve
the other rows with the same rounding
and elimination, normalize by the sum
and apply the exact final adjustment
to frequency zero. Use no other modes.
Store `shared.csv` in the input order
with four columns m,p_C,v_C,t_C.
Put the last two values only on the
first row and zero elsewhere, using
1/S units for all entries except m.

For both fields p=p_C,p_B with their
respective v check

    p(0)=1,     |p|₁≤4,     |p_x|₁≤4,
    8 [|(M_q+v)p|₁ + 29r |p|₁] ≤ 2·10⁻¹⁹,                   (12)
    M_q p = −p_xx−p+2|q|²p+q² conj(p).

Here |·|₁ sums absolute Fourier
coefficients. Include **all** frequencies
of the products. By [402, (4) and
(6)–(8)](../402-branch/PLAN.md#certify-the-starting-shape)
this gives

    ‖Q−q‖∞ ≤ r,              |λ−t_C|, |Λ−t_B| < 20r,
    ‖P_j−p_j‖∞, ‖(P_j−p_j)_x‖∞ ≤ 8·10⁻¹⁸      (j=C,B).

To check the use for C, f in both
cases changes by at most 3/2 times
the sum of the two coordinate errors,
each at most 3r for a,b and 6r for c.
Both roots are thus controlled as in
402. For (12) in the even block,
the complement of P_C has nonnegative
spectrum for M_Q by 376. The spectral
gap for M_Q+f(Q(0)²,Q(4π)²) there
exceeds .44, so all the perpendicular
estimates of 402 apply unchanged.
The within-block check avoids dividing
by the tiny gap between C and B.

The driver uses integer square roots
and dense convolutions for the tests.
Use squared integer comparisons at
adjacent grid points in the checker.
There compute each potential times p
by shifted products of the nonzero
modes, using the coefficient of p_j
in output row i,

    2(q conj(q))_{i−j}+(q²)_{i+j}.

The checker verifies the supplied
witness directly and needs no solver.

### The four products and the drift constants

In `coefficients.csv` give 14 rows,
each with index from 0, lower and
upper bounds in units of 10⁻²⁴,
rounding outward and retaining exact
integers. Use the following order.

    N_C, N_B, I_C, I, λ, Λ, δ, ρ, c20, c02, c11, L, H, H/L.

Use **stored bounds** for previous
rows in every later expression. Before
rounding the first four rows evaluate
the means in (3) exactly on q,p_C,p_B.
Use symmetric allowances 10⁻¹⁶ for
N_C,N_B and 12·10⁻¹⁵ for I_C,I.
Indeed all field magnitudes are below
five. Replacing two slots costs at
most 2·5·8·10⁻¹⁸, and replacing four
at most 4·5³·8·10⁻¹⁸ before the
total multiplier of three.

For λ and Λ take ±20r around t_C,t_B.
Use plain interval arithmetic on δ,ρ
and (3) as written, treating all
occurrences independently. The driver
can construct dot products by Fourier
convolution using conjugation as
index reversal, then take the zero
coefficient of each product. In the
checker use sums of squares for N
and pair p_C with

    −2|p|² q − p² conj(q)

for p=p_C,p_B respectively to obtain
the other two means. Indeed this is
−2(q·p)p−|p|²q. Use exact rational
endpoints in the driver and integer
cross products in the checker to test
the stored floors and ceilings with
their neighbors.

Require positive norm and rate bounds
and the rate inequalities of the first
section. Predict both I_C,I strictly
negative and

    .01<L<10,    .01<H<10,     1<H/L<1.0002.

Predict widths below 10⁻⁸ in every
row. Require L positive for the last
row and for the next table. In case
of a failed prerequisite keep the
earlier checks and report the skipped
conclusions explicitly.

### Compare the two contributions

In `balance.csv` take 12 rows with T in
the following order,

    0, 1, 10, 100, 1000, 10000, 100000,
    1000000, 2000000, 4000000, 8000000, 16000000.

Use the stored intervals throughout
again. Include T then lower and upper
endpoints in units of 10⁻¹⁸ for each
of these, rounding outward and keeping
exact integers,

    q_T=exp(−2δT),        R_T=(H/L) q_T,
    a_c=1/(1+√R_T),       M_T=(H q_T−L)/(4(1+ρ)).

M_T is D(T,1/2)/(σ exp(−λT)).

Finish each row with three signs
of D(T,a)/σ at a=.45,.50,.55 in
that order. Use ±1 for strict signs,
zero for unresolved including a tie.
Compare the entire stored a_c interval
to the setting. Check the same signs
by R_T a² compared to (1−a)² using
the stored R_T interval and at .50
also using M_T. Require each comparison
to be strict.

For x=2δT≤6, use exp(−x)=1/exp(x)
in the driver. Truncate the positive
series at degree n≥64, bounding the
tail by the next term divided by
1−6/(n+2). Use consecutive even
and odd truncations of exp(−x) in
the checker from degree 64 on. The
terms decrease in that tail. At zero
use one exactly. Refine through degree
128 and the next term if necessary.
Require unique outward rounding at
each endpoint. For a_c use bisection
and exact squares on the driver grid.
Test each stored bound and its neighbor
by the sign of (1−u)²−u² R_T at the
appropriate R_T endpoint in the checker.

Predict on the stored bounds

* widths below 10⁻⁸ throughout,
  with a_c increasing strictly between
  successive rows, .499<a_c(0)<.5,
  .54<a_c(1000000)<.55 and
  .93<a_c(16000000)<.95,
* negative signs at .45 throughout,
  positive at .50 initially and negative
  there for every T≥1000 in the table,
* positive signs at .55 through 1000000,
  negative thereafter.

Require R_T positive throughout.
Use all tests by default, with
`--details` on the checker for the
eigenfield bounds, drift coefficients
and sign comparisons. Aim for seconds
on one CPU.
