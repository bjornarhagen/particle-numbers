# 366 · How long before the inward kick loses a turn?

[359](../359-kicks/) starts at a stationary
one-turn wave and pushes its shortest arrows
inward. The wave must hit zero eventually.
As the kick shrinks the delay tends to infinity.
Can we predict its leading term, even if the
direction of the kick changes at every size?

## Predictions

Use the same continuous ring of length L=8π,
the same stationary dip Q with winding +1 and
the same energy E and critical energy E* as
[355](../355-dip/). Fix damping γ>0,

    u_tt+γ u_t = u_xx+(1−|u|²)u.

Put r=|Q|, ρ=r², e=Q/r, and choose coordinates
so Q(0)=a is real and is the shortest arrow.
Use the unit L² eigenfunction p in 359 with
positive radial component there,

    M p=−σ² p,       M=−∂xx+(ρ−1)Id+2Q⊗Q,
    λ=(√(γ²+4σ²)−γ)/2,        μ=γ+λ.

Treat complex values as real vectors. Use the
state U=(w,v)=(u−Q,u_t) with norm

    ‖U‖²=‖w‖₂²+‖w_x‖₂²+‖v‖₂²

in periodic H¹×L², with ordinary integrals.
The signed initial size in the growing motion is

    α = (⟨v(0),p⟩+μ⟨w(0),p⟩)/(λ+μ).

Take **any family** with ‖U(0)‖≤Dε and
|α|≥κ ε as ε decreases to zero, for fixed
D,κ>0. Allow both position and velocity to
vary. We predict the following uniformly in
those choices, using natural logs.

* For α<0 the first time τ with a zero anywhere
  on the ring satisfies

      τ = T + O(1) = log(1/ε)/λ + O(1),
      T = log(1/|α|)/λ.

  The final winding is zero. For α>0 the wave
  keeps winding +1 **without a zero** for all
  sufficiently small ε.
* There are two nonconstant solutions U₋,U₊
  defined for all real times such that on any
  fixed bounded interval of s,

      ‖U(T+s)−U_sign(α)(s)‖ = O(ε log(1/ε)).

  They depend on the sign, Q and γ only.
  Each approaches the dip in the remote past
  with U_±(s)=±exp(λs)(p,λp)+O(exp(2λs)).
  This normalization determines each uniquely.
* The growth coefficient satisfies
  .16<σ²<.491. At γ=1/2 predict that the
  coefficient of log(1/ε) is between 2 and
  4.6. We will check bounds at several other
  damping values too.

The inward conclusion concerns the first zero.
We give no limit for τ−T, no assertion of a
simple crossing at that time and no count of
later zeros. Without the projection hypothesis
the claim would fail. Small rotations of Q at
rest stay at rest indefinitely, for example.

The two kicks in 359, including their velocity
errors, meet the assumptions. In their notation
|⟨v(0),p⟩|>2⁻¹⁵ ε so one can take D=2 and
κ=2⁻¹⁵/(γ+2). For γ=1/2 we can take κ=2⁻¹⁷.
These statements require the exact stationary
dip. No numerical input tables or pilots.

## An upper bound from a scalar equation

Write m(w)=⟨w,Mw⟩ using the form on H¹.
[359](../359-kicks/PLAN.md#there-is-exactly-one-negative-direction)
gives .16<σ²≤1 and m≥0 on p's L² orthogonal
complement. To improve the upper bound use
the radial equation of [355](../355-dip/PLAN.md#only-one-dip-has-the-required-period-and-phase),

    (ρ′)²=2(ρ−A)(B−ρ)(C−ρ),   A=a²,   B=max ρ,
    A+B+C=2,      0<C−B<10⁻⁶.

Set f=√(C−ρ), a strictly positive smooth
periodic function. Then

    (f′)²=(ρ−A)(B−ρ)/2,     f″=(ρ−(A+B)/2)f.

The second identity follows by differentiation
where f′≠0 and extends through the extrema by
continuity. Thus −f″+(ρ−1)f=−C f/2. Expanding
and integrating by parts gives

    m(w)+C‖w‖₂²/2
       = ∫ [ f² |(w/f)′|² + 2(Q·w)² ] ≥ 0.

In particular σ²≤C/2=(2−A+(C−B))/4<.491
since a>.19. At γ=1/2 the two bounds on σ²
give the claimed range by λ(γ+λ)=σ².

## Separate the growing part of the linear motion

Write S(t) for the state evolution of
z_tt+γz_t+Mz=0 and G=(p,λp). With
C₀=16+4/γ we claim for all t≥0 and initial
states X=(w,v),

    ‖S(t)X−exp(λt) α(X) G‖ ≤ C₀ ‖X‖,
    ‖S(t)X‖ ≤ C₀ exp(λt) ‖X‖.                              (1)

Here α(X) is the linear functional defining α.
It suffices to check unit X. The p component
of S(t)X is

    exp(λt) α(X) G + exp(−μt) β(X) (p,−μp),
    β(X)=(λ⟨w,p⟩−⟨v,p⟩)/(λ+μ).

Since λ≤1 and λ+μ≥2σ>.8, |α(X)|≤1+1/.8.
The bound ‖p′‖₂≤1 gives ‖G‖≤2. The second
term has norm at most

    (1+λ)(2+μ)/(λ+μ) ≤ 2(1+2/.8)=7.

Let Y be the displacement on the orthogonal
complement. Its quadratic energy
q(Y)=‖Y_t‖₂²+m(Y) decreases from at most
three, with derivative −2γ‖Y_t‖₂². For the
initial bound, the velocity projection can
only reduce its norm. Also

    m(w−⟨w,p⟩p)=m(w)+σ²⟨w,p⟩²
               ≤ ‖w′‖₂²+3‖w‖₂².

Let b(t)=‖Y(t)‖₂². The equation gives

    b″+γ b′=2‖Y_t‖₂²−2m(Y)≤2‖Y_t‖₂².

Integrate once. We have b(0)≤1, |b′(0)|≤1,
and ∫₀^∞ 2‖Y_t‖₂² dt≤3/γ since m(Y)≥0.
Thus b′+γ b≤1+γ+3/γ and

    b≤1+1/γ+3/γ²,
    ‖(Y,Y_t)‖² ≤ q(Y)+2b ≤ (3+4/γ)².

The last line follows from m(Y)≥‖Y_x‖₂²−b.
All the integrated identities follow for
energy data by smooth approximation as in
[359](../359-kicks/PLAN.md#bound-the-nonlinear-remainder),
projecting away p for each approximation.
Adding the component bounds gives (1). In
particular zero eigenvalues cause no growth
in this estimate.

## Follow the departure from the dip

The exact displacement solves

    w_tt+γw_t+Mw=F(w),
    F(w)=−2(Q·w)w−|w|² Q−|w|² w.

The [pointwise bound in 359](../359-kicks/PLAN.md#how-much-of-the-kick-acts-in-this-direction)
gives ‖w‖∞≤‖U‖. For any two states U,V with
norms at most one, writing w,y for their
displacements, we have

    ‖F(w)‖₂ ≤ 4‖U‖²,
    ‖F(w)−F(y)‖₂ ≤ 9 max(‖U‖,‖V‖) ‖U−V‖.

The derivative at radius h≤1 has norm at
most 6h+3h² by the product rule. As in 355
the solution is continuous in the state norm,
exists for all positive times, and obeys

    U(t)=S(t)U(0)+∫₀ᵗ S(t−r)(0,F(w(r))) dr.               (2)

Here bounded multiplication by the potential
in M allows the same linear construction as
in 359. For the compactness argument below,
the full energies remain bounded uniformly
by the initial bounds and dissipation.

Write H=D/κ, z(t)=|α| exp(λt)=exp(λ(t−T)).
Take any positive l≤λ and put

    P=16 C₀³ H²/l.

Choose a fixed small δ>0 with
2C₀Hδ≤1 and Pδ<C₀H. Throughout t≥0 with
z(t)≤δ we have

    ‖U(t)‖ ≤ 2C₀ H z(t),
    ‖U(t)−S(t)U(0)‖ ≤ P z(t)².                            (3)

To prove this assume the first through time t.
Use (1) in (2), with the nonlinear term bounded
by 16 C₀² H² z(r)². The resulting integral
has size at most P z(t)² since
∫₀ᵗ exp(−λ(t−r)) dr≤1/l. This gives the
second bound. The linear term has norm at
most C₀ H z(t), so the first estimate improves
strictly and holds by continuity. It follows
in particular that

    ‖U(t)−sign(α) z(t)G‖ ≤ C₀Dε + P z(t)².                (4)

We may take ε small enough that the whole
interval through t=T+s₀ is covered, where
s₀=log(δ)/λ. There α has magnitude at most
3Dε at launch and z(T+s₀)=δ.

### An explicit checkpoint

Set J=P+1. Use the following strict inequalities,

    2C₀Hδ < 1/16,       Pδ < C₀H,       Jδ < 1/256,
    3δ < 2⁻³¹,           (5J+34)δ < γl/4.                  (5)

They all hold for sufficiently small δ. Require
also C₀Dε≤δ². This implies 3Dε<δ. The wave
cannot reach zero through the checkpoint since
the first bound in (3) puts the arrow tips within
1/16 of Q. At the checkpoint (4) gives

    ‖U−sign(α) δG‖ ≤ Jδ²,       ‖U‖≤3δ.

For a state X=(w,v) set q(X)=‖v‖₂²+m(w).
The norm of the bilinear form for q is at most
two. The energy expansion in 359 gives

    E−E* ≤ δ² q(G)/2 + (5J+34)δ³ < −γλ δ²/4.              (6)

Indeed q(G)=λ²−σ²=−γλ. The quadratic error
is at most Jδ²(3δ+2δ), and the higher terms
cost at most (5/4)(3δ)³. The last inequality
uses l≤λ.

On |x|≤2⁻¹⁴ we have e·p>1/128 by 359. Hence
sign(α)e·w>δ/256 there. For α>0 this gives
|Q+w|>a there, and the same holds everywhere
else since r−a>2⁻³¹ outside this interval.
For α<0 use the center, where

    |Q+w|² < a²−2aδ/256+9δ² < a².

Here 9δ<.19/256 follows from (5). The
[strict rule of 355](../355-dip/PLAN.md#reading-the-winding-below-the-threshold)
now proves both final counts. It excludes
any future zero for the outward sign. For the
inward sign the field converges to a constant
of unit length. It must hit zero somewhere
after this checkpoint.

## Why the extra wait is bounded

We have a family of checkpoint states with
bounded H¹×L² norms. Such a bound alone does
not give compactness in that norm. What
matters is that the checkpoint times tend
to infinity. The [compactness argument in
355](../355-dip/PLAN.md#what-compactness-gives-without-the-lower-barrier)
applies to all trajectories with a common
bound on launch energy. Their free damped
parts tend uniformly to zero. The forced
parts are bounded in H²×H¹ by the uniform
H¹ bound on the force in the mass-one equation.
Thus on any sequence with ε→0 the states
at T+s₀ have convergent subsequences in
H¹×L².

If τ−T were unbounded above along such an
inward sequence, take a subsequence with
τ−T tending to infinity and convergent checkpoint
states. A limit still has energy strictly below
E*, winding +1 and minimum strictly below a
by the fixed gaps in (5) and (6). Thus at
some fixed additional time it has minimum
above 1/2 and winding zero. By continuity
the approximating waves then have winding
zero too, forcing an earlier zero. This is
a contradiction. We obtain τ=T+O(1), using
τ>T+s₀ for the lower bound. The comparison
κ ε≤|α|≤3Dε gives the claimed coefficient
of log(1/ε).

## Two limiting motions with a common clock

To construct the two complete solutions, start
for example from U(0)=±εG. Here α=±ε and
‖U(0)‖≤2ε. For each fixed integer n≥1 extract
a subsequence of states at T−n converging by
the compactness just used. Take a diagonal
subsequence for all n. Continuous dependence
on every finite forward interval gives a
consistent solution U_±(s) for all real s and
uniform convergence on compact s intervals.
By (4) we get for sufficiently negative s,

    U_±(s)=±exp(λs)G+O(exp(2λs)).

This determines each uniquely. For two solutions
with that behavior and the same sign let
d(s)=exp(−λs) times the norm of the difference.
Apply (1), (2) and the force difference estimate
on [b,s] with s sufficiently negative. For a
fixed constant C independent of b this gives

    d(s) ≤ C₀ d(b)+ C ∫_b^s exp(λr) d(r) dr.

The integral inequality bounds d(s) by
C₀ d(b) exp(C exp(λs)/λ), by differentiating
the right side. Since d(b)→0 as b→−∞, the
solutions agree and remain equal by uniqueness.
The same energy and minimum arguments at negative
s as in (5)–(6) give their future limits. They
connect Q to a unit constant for the inward
sign and to a uniform one-turn equilibrium for
the outward sign. Both initial expansions have
a nonzero leading coefficient, so neither
solution is stationary.

### A rate of approach for general directions

Return to any allowed family. Compare U(t) with
V(t)=U_sign(α)(t−T). Decrease δ in (5) if
needed so that ‖V(t)‖≤3z(t) for z(t)≤δ.
Its initial state is αG+O(ε²). For 0≤t≤T+s₀
put

    d(t)=exp(−λt) ‖U(t)−V(t)‖.

The growing part of S(t)U(0) cancels S(t)αG
exactly. By (1) the remaining linear difference
after the exponential weight costs at most
C ε exp(−λt)+C ε². By (3) both states are
bounded by a constant times z(t), so (2)
gives, enlarging C as necessary,

    d(t) ≤ C ε exp(−λt) + C ε² + B(t),
    B(t) = C ε ∫₀ᵗ exp(λr) d(r) dr.

The integral of C ε exp(λt) over this interval
is at most Cδ/(κλ). Thus in

    B′ ≤ C ε exp(λt) B + C² ε² + C² ε³ exp(λt)

the integrating factor and its reciprocal are
bounded independently of ε. Integration yields
B(t)=O(ε²(1+t)). Multiplying back by exp(λt)
gives ‖U(t)−V(t)‖=O(ε(1+T)) throughout this
interval. From s₀ to any fixed later s, the
solution map is Lipschitz on the states in
question by the common energy bound and the
force difference estimate with a larger constant.
Indeed H¹ bounds the maximum displacement and
the force has bounded derivative on any fixed
ball of displacements. Using (1) and (2) on
this fixed interval gives a bounded multiplier.
This proves the stated rate.

This control alone cannot give convergence of
first zero times after the shift. A limiting
wave could touch zero even if nearby waves miss
that contact. The bounded extra wait used only
a later difference in winding.

## Finite challenges before scoring

Use standard Python, integers and fractions only.
Take j=−6,…,6 in increasing order and γ=2^j
throughout. Independently check every field
and both counts of 13 rows. Keep prediction
misses and leave any unresolved comparisons
or disagreements open.

### How much does the positive scalar function buy?

For x>0 write

    R(x)=(γ+√(γ²+4x))/(2x).

This is the reciprocal growth rate at σ²=x.
It strictly decreases in x since x R²=γR+1.
Compare the old lower estimate R(1), the
improved lower estimate R(.491) and the upper
estimate R(.16) for the coefficient of log(1/ε).

In `rates.csv` save j and all three in order,
in billionths. Round both lower estimates down
and the upper one up. Include an indicator
for R(.491)>2R(1) on the unrounded values.
The driver uses integer square roots for bounds,
recognizing exact squares and tightening the
bounds as needed. The checker verifies rounding
by testing the quadratic at adjacent grid points.
It can compare R(.491) against 2R(1) by using
R(1)²=γR(1)+1 and reducing to a linear test
in R(1). Use the quadratic at a rational cut
to verify this test.

Require the three bounds strictly ordered in
each row and each column of coefficients
strictly increasing in j. At γ=1/2 require
the bracket inside (2,4.6). Predict more than
a doubling of the lower estimate **exactly for
j≥3**. These estimates bracket the coefficient,
without approximating the unknown σ by either
extreme.

### How small must the prescribed departure be?

For the directions in 359 take D=2 and
κ=2⁻¹⁵/(γ+2). Use l=(4/25)/(γ+1), valid
since λ<1 and λ(λ+γ)>.16. Set δ=2⁻ᵐ.
Find the least m from 1 through 256 passing
all five tests (5). For success take
ε≤2^(−2m−16), verifying C₀D≤2¹⁶ in each
case. The checkpoint lies **m log(2)/λ**
before T.

In `exits.csv` store j,m, the exponent 2m+16
and the five indicators in (5) in order at
m−1, with 1 for pass and 0 for failure. If
no m passes, store −1 for both m and the
exponent and use the indicators at m=256.
The driver uses fractions and searches upwards.
The checker can rearrange (5) into five strict
lower bounds on 2^m and check just m and
its predecessor because each test is monotone.
For a missing m check the last allowed value.

Predict all 13 settings pass with m<80 and
the smallest m occurs uniquely at γ=1.
Predict m strictly decreases up to that
setting and strictly increases afterward.
At γ=1/2 predict m≤66. The proof does not
require these cutoffs to be accurate forecasts.

Check the numerical inequalities for C/2 and
the two parts of (1), the force and energy
estimates in (3)–(6) and the radius controls.
For (1) check the coefficients of 1,1/γ and
1/γ² in the squared estimate on the orthogonal
complement. The compactness and limiting orbit
arguments require proof review. No numerical
zero search enters the tables.
