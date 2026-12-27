# 392 · Will two dips still move together?

The two fastest motions in [376](../376-periods/)
have almost the same growth rate. The faster
one deepens one dip and fills the other. The
slower one changes them together. How much
of the faster motion can we allow and still
predict the final turn count? If the two
dips start moving together, can we tell when
one changes direction?

## Data and predictions

Take two copies of the [8π dip](../355-dip/)
on a ring of length 16π. Write Q for this
stationary two-turn wave, with Q(0)=Q(8π)=a
real and positive at the two minima of |Q|.
Use any fixed damping γ>0 in

    u_tt+γu_t=u_xx+(1−|u|²)u.

Write U=(w,v)=(u−Q,u_t) with the usual
H¹×L² norm, using integrals on the full ring
without division by length. A minimum means
the minimum of |u| on one cell, using the
closed intervals of length 8π centered at
0 and 8π. They meet at the old maxima.

Let P_C,P_B be the two [growing fields of
376](../376-periods/PLAN.md#the-two-columns-for-every-root)
rescaled so both have value 1 at 0. At 8π
they have values 1 and −1 respectively.
Denote their growth rates by λ and Λ. Use

    d=Λ−λ,      p=Λ/λ=1+d/λ,
    G_C=(P_C,λ P_C),      G_B=(P_B,Λ P_B).

The third rate λ_A is much smaller. In
particular 0<λ_A<λ<Λ<2λ. For X=C,B with
rate λ_X define the launch coefficient

    α_X=[⟨v(0),P_X⟩+(γ+λ_X)⟨w(0),P_X⟩] /
         [(γ+2λ_X)⟨P_X,P_X⟩],

using real L² inner products. Write c=α_C,
b=α_B. Use ε=|c| tending to zero through
positive values. Assume ‖U(0)‖≤Dε for a
fixed D. We allow the directions to change.

* For some fixed κ>0, when **|b|≤κ ε^p**
  all sufficiently small launches have the
  following outcomes. If c>0 both turns
  survive forever with no zero. If c<0
  the final winding is zero. The first
  time an arrow reaches zero in that case
  is log(1/ε)/λ+O(1).
* When **|b|/ε^p→∞**, at a fixed small
  departure defined below one minimum has
  grown and the other has shrunk. This
  holds even if both initially shrink.
* For c/ε fixed and b/ε^p tending to a
  finite real number, resetting the clock
  to zero at log(1/ε)/λ gives convergence
  on fixed time windows to a nonlinear
  solution determined by these two numbers.
* For a pure launch U(0)=c G_C+b G_B,
  |b|=ε^q and **1<q<p** fixed, both minima
  start moving the same way. Exactly one
  reverses direction and returns through
  a before the small departure. We predict
  the times, with errors tending to zero,

      return    = (q−1) log(1/ε)/d + o(1),
      reversal  = return − log(p)/d + o(1).                (1)

Here final winding means the count is defined
and constant for all sufficiently late times.
We give no numerical κ, no bound on how small
ε must be and no general final count when
the minima separate. Crossing a is different
from hitting zero. At reversal one minimum
switches direction. At return through a it
passes the old minimum. At departure the
growing terms reach a fixed small total
size. Both turns remain through that time.
Any later loss requires a zero.
The exponent p marks the
competition at departure. We do not claim
a sharp boundary in b for final winding.

## Two growing terms in the nonlinear estimate

Use A=min |Q|², B=max |Q|², C=2−A−B and

    S(x,y)=√(x²−xy+y²),       F(x,y)=S(x,y)−(x+y)/2,
    y_A=F(B,C),      y_C=F(A,B),      y_B=F(A,C).

The [spectral count of 376](../376-periods/PLAN.md#count-all-growing-directions)
gives just the three negative eigenvalues
−y_X of the real operator

    M w=−w_xx+(|Q|²−1)w+2(Q·w)Q

with rates λ_X solving λ_X(γ+λ_X)=y_X.
Use [376's bounds](../376-periods/bands.csv)
on y, independent of γ. They give

    0<y_A<10⁻¹²,     .45<y_C<y_B<.46.

In particular Λ/λ<y_B/y_C<2 for all γ>0.
The two fields are smooth and distinct
eigenvalues give L² orthogonality.

Write L(t) for the state evolution of
w_tt+γw_t+Mw=0. For t≥0,

    L(t)U(0) = c exp(λt) G_C + b exp(Λt) G_B
                 + O(ε exp(λ_A t)),
    ‖L(t)‖ ≤ K exp(Λt).                                    (2)

On each negative mode solve the scalar
oscillator. Its growing coefficient is
exactly α_X, and the other solution decays.
On the orthogonal complement the quadratic
energy is nonnegative. The [boundedness
argument of 366](../366-escape/PLAN.md#separate-the-growing-part-of-the-linear-motion)
applies unchanged. The projected quadratic
form increases by at most ‖w‖₂² on removing
the three negative directions since y_B<1.
All constants here may depend on γ and D.

Set

    z(t)=ε exp(λt)+|b| exp(Λt).

Define departure to be the unique positive
time when z reaches a fixed sufficiently
small η>0. It exists for all small ε since
|b|=O(ε), and tends to infinity. Through
departure we have

    ‖U(t)‖=O(z(t)),      U(t)=L(t)U(0)+O(z(t)²).            (3)

Indeed the force beyond the linear terms is

    f(w)=−2(Q·w)w−|w|²Q−|w|²w.

As in [366](../366-escape/PLAN.md#follow-the-departure-from-the-dip),
its L² norm is O(‖U‖²) on the unit ball
and it has Lipschitz constant O(h) on balls
of radius h≤1. In the integral formula

    U(t)=L(t)U(0)+∫₀ᵗ L(t−r)(0,f(w(r))) dr

use z(r)≤z(t) exp(−λ(t−r)) for 0≤r≤t.
Then

    ∫₀ᵗ exp(Λ(t−r)) z(r)² dr ≤ z(t)²/(2λ−Λ).

If the linear estimate costs K₀ z(t), assume
the full one costs 2K₀ z through t. The
last bound makes the integral strictly
smaller than K₀ z(t) for η sufficiently
small, closing the estimate by continuity.
This also proves the second part of (3).
All arrows remain nonzero through departure
by H¹ embedding, and the winding is two.

### When the opposite changes dominate

Suppose |b|/ε^p→∞. At departure the first
term ε exp(λt) in z is at most
(η ε^p/|b|)^(1/p)→0. Therefore

    t=log(η/|b|)/Λ + o(1),
    U(t)=sign(b) η G_B + O(η²) + o(1).

Here ε exp(λ_A t) tends to zero too. The
two minima equal a±sign(b) η+O(η²)+o(1),
with the plus at 0. Indeed for the smooth
field Q+sP_B the minimum on each cell has
derivative ±1 at s=0 and bounded second
derivative nearby. The minimum is interior,
unique and nondegenerate at s=0 by the
simple radial root A, so this follows from
the implicit function theorem. A further
H¹ error changes the minimum by at most a
constant times that error. Choosing η small
fixes both signs.

## When the two launch coefficients compete

Fix the sign σ=c/ε. Put T=log(1/ε)/λ and
suppose b/ε^p→r finite. Then U(T+s) converges
in state norm uniformly on bounded s intervals
to the unique solution U_{σ,r} defined for
all real s with

    U_{σ,r}(s)=σ exp(λs) G_C + r exp(Λs) G_B
                        + O(exp(2λs))   as s→−∞.           (4)

In particular the error is smaller even
than the faster exponential at early times.

The [energy and compactness proof in 355](../355-dip/PLAN.md#what-compactness-gives-without-the-lower-barrier)
works on this ring too. The energy

    E=∫ [ (|u_t|²+|u_x|²)/2 + (1−|u|²)²/4 ] dx

bounds the state norm, up to fixed constants,
and decreases at rate γ‖u_t‖₂². At times
tending to infinity a sequence of solutions
of uniformly bounded initial energy has a
strongly convergent subsequence of states.
The free damped part decays and the forced
part is bounded in H²×H¹. Apply this at
T−n for each positive integer n and take a
diagonal subsequence. Continuous dependence
on finite forward intervals gives a complete
limiting solution and convergence on compact
time intervals. For fixed sufficiently
negative s we have

    z(T+s)=exp(λs)+(|b|/ε^p) exp(Λs) ≤ η

eventually, and ε exp(λ_A(T+s))→0. Hence
(2) and (3) give (4).

For uniqueness let V be the difference of
two such solutions. Starting at time h<s
with s sufficiently negative, use the
integral formula and the force difference
estimate to get, with g(s)=exp(−Λs)‖V(s)‖,

    g(s)≤K g(h)+K₁∫ₕˢ exp(λv) g(v) dv.

Gronwall's inequality bounds the right side
by K g(h) exp(K₁ exp(λs)/λ), tending to
zero as h→−∞ since 2λ>Λ. This proves
uniqueness, hence convergence along the
full sequence. Existence for any given
σ,r follows by taking pure launch data
c=σε, b=r ε^p.

### The outcomes persist near equal motion

For r=0 the solution of (4) is the
[complete solution in 366](../366-escape/PLAN.md#two-limiting-motions-with-a-common-clock)
repeated twice, up to a time translation
for the changed normalization of P_C. The
sign is unchanged because P_C(0)=1. The
repeated positive solution has no zero
and tends to a uniform twist with phase
gradient 1/4. The repeated negative solution
approaches a unit constant. Repetition
preserves the equation exactly.

We need the endpoints to resist small
changes on the full ring, without requiring
repetition. Each has an open neighborhood
from which all future states have no zero
and the same winding as that endpoint.
For clarity, here is the local argument of
[170](../170-settle/PLAN.md#why-the-limiting-phase-settles)
without an assumption of small total energy.
Write k=0 or 1/4, ρ=√(1−k²), and near
the corresponding orbit of twists set

    u=exp(ikx) ζ (ρ+g+ih).

Here g,h are real, ζ is the unit phase of
the nonzero mean of exp(−ikx)u, and h has
mean zero. Put W=g+ih and X=‖W_x‖₂²+‖g‖₂².
Then ‖W‖₂²≤64 X by the first nonzero
frequency 1/8. Expansion at the stationary
energy E_k gives

    E−E_k = ‖u_t‖₂²/2 + ‖W_x‖₂²/2 + 2k∫g h_x
            + ρ²‖g‖₂² + ρ∫g |W|² + ∫|W|⁴/4.

The mixed term costs at most 4k²‖g‖₂²+
‖h_x‖₂²/4, with ρ²−4k²>1/2. The cubic
costs at most 64‖W‖∞ X. Thus the energy
excess controls X+‖u_t‖₂² for small X by
embedding. Choose a small fixed boundary
X+‖u_t‖₂²=δ₀ on and inside which the mean
stays away from zero and ‖W‖∞<ρ/2. States
sufficiently close start inside with energy
below every boundary value. Energy decrease
keeps them inside, proving the claim.

Now take any sequence with ε→0 and b/ε^p→0.
Pass to a constant sign subsequence. At
T+s₁ for some fixed positive s₁ the limiting
motion is in that open neighborhood, so the
same holds for all sufficiently late members
of the sequence. For s≤s₀ sufficiently
negative, from launch through T+s₀, (3)
keeps all arrows away from zero and still
making two turns. In the positive case the
limiting motion has a positive minimum on
the compact interval [s₀,s₁], so no zero
can occur in the approximating waves there.
In the negative case a zero is necessary in
that interval since the winding is zero at
its end. This gives both the permanent count
and the claimed first-zero time bound.

The two times s₀,s₁ here can be fixed using
|b|/ε^p≤1 in the early estimate and just
the two r=0 limits at the late end. Thus
there are fixed κ>0 and ε₀>0 for which all
the conclusions hold with these times for
|b|≤κ ε^p and 0<ε<ε₀. Otherwise choose
failures with both κ and ε₀ tending to zero,
contradicting the sequence argument.

## A reversal before the dips separate

For the pure launches in (1) use the
stronger state norm H³×H². The estimates
(2) and (3) apply in this norm. Indeed it
is equivalent to the sum of the energy
space norms of (w,v) and (Mw,Mv). Recover
the second derivatives from M since its
potential is smooth. Applying M commutes
with L(t) on such states, first on finite
eigenfunction sums and then by density in
this norm. For the density, the spectral
projections converge in the form norm H¹
after adding a constant to M to make it
positive and in L². Apply also to Mw,Mv.
The force has quadratic size in H² by the
product rule, and is locally Lipschitz
there. The same integral contraction gives
local solutions and continuation while
bounded in this norm. The pure data have
size O(ε) in it and contain no third mode.

The sharper norm controls the displacement
and its first two spatial derivatives
uniformly. It controls the velocity in C¹.
For the error in acceleration use the
equation, which gives a uniform O(z²)
error too. These bounds follow from the
one-dimensional embedding H¹ into C⁰.
Also the transformation u(x)↦conj(u(−x))
fixes Q by its initial value and imaginary
derivative at zero. It fixes P_B and P_C
by [their formulas](../376-periods/PLAN.md#the-modes-that-alternate),
since the signed square roots for B and C
are even about zero. It preserves the
equation and fixes the solution by uniqueness.
The two centers 0 and 8π are therefore real
and positive through departure, and the
length has zero spatial derivative there.
For small η these points remain the unique
minima in their cells. Strict convexity of
the length holds in small fixed neighborhoods
and the rest has a fixed positive gap for Q.

Multiply each minimum change from a by the
sign of c. Write

    v₁=ε exp(λt),      v₂=ε^q exp(Λt),      z=v₁+v₂.

One signed change is v₁+v₂+O(z²) with
derivative λv₁+Λv₂+O(z²)>0 throughout.
The other change f satisfies

    f^(j)(t)=λ^j v₁−Λ^j v₂+O(z²),       j=0,1,2.            (5)

It belongs to the center at 0 if b and c
have opposite signs, and at 8π otherwise.
Let

    t₀=(q−1)log(1/ε)/d,     t₁=t₀−log(p)/d,
    Z=ε^(1−(q−1)/(p−1)).

Then v₂/v₁=exp(d(t−t₀)), and at t₀ we have
v₁=v₂=Z→0 because q<p. Both times tend to
infinity, and any fixed time after t₀ still
precedes departure for small enough ε.

For j=0,1 divide the leading term in (5)
by z. The result

    λ^j [1−exp(d(t−t_j))]/[1+exp(d(t−t₀))]

is strictly decreasing, positive before
t_j and negative after it. Choose disjoint
fixed small windows around t₁ and t₀.
Outside its own window each displayed
quantity stays bounded away from zero.
Thus for η small enough (5) gives those
same signs there. In the window around
t₁ the leading term for j=2 divided by z
is strictly negative and bounded away from
zero, taking the value −λd/(1+1/p) at t₁.
Shrink that window first if needed. This
gives one reversal, and the sign of f′ in
the later window gives one return. In each
window z=O(Z). The corresponding leading
term divided by z has nonzero derivative
at its root, so both time errors are O(Z).
This proves (1), including uniqueness up to
the fixed departure.

The time between the two events is set by
the difference between equal **velocities**
and equal **displacements** in the linear
terms. For the velocity balance the required
amplitude ratio is 1/p. For the displacement
balance it is one. Growth at rate d of this
ratio costs a time

    h=log(p)/d=∫₀¹ dx/(λ+d x).

Thus 1/Λ<h<1/λ and the lag tends to 1/λ₀
as both rates approach the same positive
λ₀. This is a property of the leading lag.
The small launch limit above is at fixed
rates, without a uniform error as d→0.

## Resolve the small rate difference

The bounds on C−B in 376 differ by a
factor of ten. We can narrow them using
the [period in 355](../355-dip/PLAN.md#only-one-dip-has-the-required-period-and-phase).
Put

    k=√(A/2),     δ=C−B,     B=1−k²−δ/2,     C=1−k²+δ/2.

Take as given the previous brackets from
[373](../373-span/PLAN.md#growth-rate-and-both-roots),

    k ∈ [151566170,151566898]/2³⁰,      10⁻⁷≤δ≤10⁻⁶.

Define the integral

    I(x,y)=∫₀^∞ ds / √[(s²+x²)(s²+y²)]   for x,y>0.

Substitution s=y tan θ gives the integral
of 1/√(x² cos²θ+y² sin²θ) from 0 to π/2.
Alternatively put t=s−xy/s. Then
dt/ds=√(t²+4xy)/s and
(s²+x²)(s²+y²)=s²(t²+(x+y)²). Thus

    I(x,y)=2I(2√(xy),x+y)=I(√(xy),(x+y)/2)

by evenness in t and rescaling. Iterating
the geometric and arithmetic means from
x≤y gives nested bounds on a common positive
limit M(x,y). Indeed the new difference
is at most half the old one. Continuity
gives I(x,y)=π/(2M(x,y)).

The period of Q is 8π=2√2 I(√δ,√(C−A)).
Hence

    M(√δ,√(1−3k²+δ/2))²=1/32.                             (6)

At fixed k the left side increases strictly
with δ, by the integral formula. At fixed
δ it decreases strictly with k. Thus bracketing
δ at the endpoints of the k interval suffices.

Once we have λ and the gap d we can compute
the exponent excess R=p−1 and the lag h.
For another interpretation, halve both
launch coefficients. At the shifted clock
time T the ratio of the two **linear**
amplitudes is |b|/ε^p, multiplied by 2^R
by this halving. It takes N=1/R such
halvings to double the ratio, allowing a
fractional last halving. This calculation
uses the linear terms beyond the small
departure only as a scale for the initial
coefficients. The predictions on actual
nonlinear motion use (2)–(5).

## Checks and challenges before scoring

Use standard Python only, with exact integers
and fractions except for the explicit
outward rounding below. No pilots or input
tables. Compare all saved fields, order and
row counts. Keep misses including equality
on strict predictions. A failed required
check or disagreement leaves the affected
conclusion open. The convergence and timing
claims require proof review. The tables
contain bounds on coefficients and limits.
They do not simulate the wave equation.

### A narrow period bracket

Find the consecutive multiples of 10⁻¹³
straddling (6) for each of the two fixed
endpoints of k. Search the stated δ range
by bisection. Require strictly opposite
signs at those consecutive multiples, tested
by enclosing the common mean between the
smaller and larger iterates. Use the smaller
δ endpoint for the lower k and the larger
δ endpoint for the upper k. Predict that
the resulting δ interval lies strictly
inside (4.8·10⁻⁷,5.1·10⁻⁷) and its upper
bound is less than 1.00002 times its lower.

The driver uses ordinary means with integer
square roots. The checker works with squared
inputs X,Y, replacing them by

    √(XY),     (X+Y+2√(XY))/4.

It verifies all four neighboring signs
directly from the stored outer endpoints.
Obtain its roots by bisection with squared
comparisons. For this section alone use
up to 16 iterations and round square roots
outward to multiples of 10⁻³⁶. If necessary
double both precision and iteration count
until resolved.

### Two close growth rates

Use damping γ=2^i with i=−6,…,6 in order.
Start from the k bracket above and the new
δ bracket. Use interval operations throughout
with opposite endpoints on subtraction
and positive division, including in repeated
uses of an interval. Keep exact rational
endpoints except for each square root, which
round outward to multiples of 10⁻³⁰, retaining
exact endpoints when possible. Compute in
the following order.

1. Form A=2k² and B,C as above. For X=B,C
   take S_X=√((X−A)²+A X). Use

       y_C=S_B−(A+B)/2,      y_B=S_C−(A+C)/2,
       g=δ[(B+C−A)/(S_B+S_C)−1/2].

   By [376](../376-periods/PLAN.md#two-nearby-rates-and-one-very-slow-one)
   we have g=y_B−y_C. Evaluate B+C−A as
   written, retaining the common δ for g.
2. Use

       L_C=√(γ²+4y_C),      L_B=√(γ²+4y_B),
       λ=2y_C/(γ+L_C),      d=2g/(L_C+L_B),      R=d/λ.

   Require positive ordered bounds for all
   three results and R<1.
3. Round λ,d,R outward in units of 10⁻²¹.
   **Use these stored bounds** in all steps
   that follow. Take N=1/R. Enclose h by

       [1−R_hi/2, 1−R_lo/2+R_hi²/3] / λ.

   Indeed integrate 1−Rx ≤ 1/(1+Rx)
   ≤ 1−Rx+R²x² over [0,1].

In `rates.csv` store i, then lower and upper
endpoints of δ in units of 10⁻¹³, λ,d,R
in units of 10⁻²¹, h in units of 10⁻¹² and
N in whole halvings. Round all bounds outward.
The driver uses integer square roots. The
checker uses bisection by exact squared
comparisons and tests the adjacent grid
inequalities for the final endpoint roundings.

Require positive ordered stored bounds.
Predict strictly separated decrease in λ,d,N
and increase in R,h at every next i. Predict
2·10⁻⁷<R<6·10⁻⁷ on all rows. At γ=1/2
predict

    3.5·10⁻⁷<R<3.9·10⁻⁷,     2.143<h<2.145,
    2,600,000<N<2,800,000.

### Which launches change direction?

For each damping take j=1,…,10 in order
and q=1+j/2²⁴. For pure launches with
|b|=ε^q compare

    H=(q−1)/d,     J=(q−1)/R

using the stored intervals. The two quantities
are linked by J=λ H. For J<1, H is the
coefficient of log(1/ε) in the return time,
and J is the limiting ratio of that time to
T. For J>1 the opposite coefficient satisfies
|b|/ε^p→0, so the permanent count rule applies.
H then comes only from extrapolating the two
linear terms.

In `launches.csv` save 130 rows, giving
i,j, lower and upper H then J rounded
outward in billionths, and a code. Give
1 for J strictly below one, 0 for strictly
above and −1 if undecided by the rounded
bounds. The driver compares rounded endpoints.
The checker compares j with the thresholds
from R using integer products, allowing for
the billionth rounding, and checks both
coefficient intervals by adjacent comparisons.

Predict no undecided rows, an initial
nonempty run of 1 followed by at least one
0 in each group, with the number of 1s
nondecreasing in i. Predict four of them
at i=−6, six at i=−1 and nine at i=6.
