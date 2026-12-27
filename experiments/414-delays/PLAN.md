# 414 · How long does the wave wait near a change?

[410](../410-boundaries/) leaves six possible
profiles at a boundary of the initial
two-turn outcome. Could the change take
place at a standing wave with two zeros?
We predict **no**. At the boundary the
wave keeps two turns and approaches a
single dip. At some such boundaries,
adjusting the launch to opposite sides
really does give different numbers of
surviving turns.

Halving the distance to a change should
add a predictable wait. The extra time
approaches an integer multiple of one
of five constants. We give sharper
conclusions at a two-turn boundary.

## Predictions

Use exactly the [four arcs of 410](../410-boundaries/PLAN.md#choose-comparable-motions),
including reflection with conjugation,
length 16π and damping 1/2. Our equation
and energy are

    u_tt + u_t/2 = u_xx + (1−|u|²)u,
    E = ∫ [ (|u_t|²+|u_x|²)/2 + (1−|u|²)²/4 ] dx.

An arc takes 0≤a≤1 from shared motion
of the two dips to alternating motion
with the two signs fixed. Use **either**
the complete limiting family **or** the
pure launches at one fixed sufficiently
large T. These have different functions
of a. Use their respective clocks from
410 or any fixed shift thereof.

A change a₀ means discontinuity of the
final stationary profile as in 410. It
lies in (0,1). Write V for that final
profile at a₀ and E_V for its energy.
Call a change a **switch of the two-turn
count** if one side has final winding
of absolute value two and the other side
has final winding of absolute value
below two throughout sufficiently close
punctured intervals on the respective
sides.

1. At every change, choose a fixed
   sufficiently small η>0. For h=a−a₀
   tending to zero on either side, the
   time of reaching energy E_V−η is

       t(h) = (j/μ) log(1/|h|) + C_±(η) + o(1).            (1)

   Here μ is a positive growth rate at V
   and j a positive integer, the same on
   both sides. The constants may differ
   between sides. The extra wait per
   halving tends to j log(2)/μ.
2. Let d be the first nonzero order at
   a₀ in [410's analytic test (9)](../410-boundaries/PLAN.md#one-local-decision-about-convergence)
   at a fixed sufficiently late time.
   At either single dip, j=d. At a
   standing wave with two zeros we give
   bounds on j in terms of d. The two
   possible outgoing limits there have
   symmetry forcing the same absolute
   winding on the two sides, either zero
   on both or one on both. These settings
   are isolated among **all** changes.
3. Every boundary of a uniform two-turn
   outcome is a two-turn dip of matching
   winding and sign at zero. There are
   finitely many settings with a final
   two-turn dip. They are switches of
   the two-turn count exactly at odd d.
   On each arc starting with outward
   shared motion, the number of such
   switches is odd, in particular at
   least one. At the first such switch
   the dip has winding +2 and the shorter
   arrow at either 0 or 8π.
4. Near any such odd-order switch a₀ of
   the complete family, the pure launches
   at large T have at least one switch
   within

       O(exp(−(2λ−Λ)T/d))                                    (2)

   of a₀, with λ,Λ from 410. At d=1
   there is just one in a sufficiently
   small fixed neighborhood.

Here all final counts associated to
profiles of positive minimum are also
permanent windings of the evolving wave,
by convergence. Our time in (1) is for
an energy test. It need not be the time
of a zero. These predictions use the
**exact** displacement h from a change.
We give no numerical value of a₀, no
choice of T known to be large enough,
and no general upper bound on d.

## Step 1. Count the possible growing directions

Use the real state space H¹×L² fixed
by reflection with conjugation. For a
stationary V write

    M w=−w″+(|V|²−1)w+2(V·w)V,
    μ(y)=√(1/16+y)−1/4.

An eigenvalue −y<0 of M gives one
growing state (P,μ(y)P) since
μ(μ+1/2)=y. Only single dips and standing
waves need consideration by [410](../410-boundaries/PLAN.md#three-levels-of-changes).
Its [kernel and splitting argument](../410-boundaries/PLAN.md#no-neutral-direction-remains-in-that-subspace)
gives no zero modes in this subspace,
and exponential decay on the stable
part of the linear state evolution.

### Single dip

Write ρ=|V|², A=min ρ, B=max ρ,
C=2−A−B. For either absolute winding
l=1,2 there is one simple negative
eigenvalue by [376 on one period](../376-periods/PLAN.md#the-motions-identical-in-every-cell).
Its magnitude from [the two-column
formula](../376-periods/PLAN.md#the-two-columns-for-every-root)
is

    y_l = √(A²−AB+B²)−(A+B)/2.                              (3)

The period in that proof is the least
period of the radius. The phase advances
by 2πl up to sign, so the variation in
the moving frame is periodic for either
l. To see directly why the growing mode
is present in our reflection subspace,
translate the minimum to zero by 8π
if needed, take positive winding by
conjugation, and make the value at the
minimum positive by an overall sign.
These operations preserve the subspace.
Let j₀>0 be the spatial current and put

    f=√(C−ρ),      H=(A+B)/2,
    P=−r f V−(iV′+(j₀/C)V)/f,    r=3j₀/[C(3H+y_l)].

This eigenfield is fixed by reflection
with conjugation. At the minimum
V′=i(j₀/A)V and

    P(0)=f(0) V(0) (j₀/(CA)−r)>0

since 3H+y_l>3A. Thus a positive
coefficient of this growing state
initially raises the minimum to first
order.

### Two zeros

Use [410's scalar wave](../410-boundaries/PLAN.md#profiles-with-zeros)
v, with V=v real even, or V=iv with
v real odd. It satisfies

    v(x+8π)=−v(x),     ρ=v²,   max ρ=B,
    C=2−B,             δ=C−B,    0<δ<10⁻⁶,
    2v′²=(B−ρ)(C−ρ),   v″=(ρ−1)v.

The operators parallel and perpendicular
to the fixed line of V are

    M_r=−∂xx+3ρ−1,        M_p=−∂xx+ρ−1.

On [0,8π] real variations are even
at each endpoint (Neumann) and imaginary
ones odd (Dirichlet). Even variations
have no restriction at an endpoint in
the form domain.

Put f_B equal to the **signed** square
root of B−ρ, changing sign at every
extremum of v. Put f_C=√(C−ρ)>0.
The first is smooth since B−ρ has
simple quadratic zeros, and changes
sign under translation by 8π. The
second is 8π periodic. Differentiation
gives

    f_B″=(ρ−C/2) f_B,         f_C″=(ρ−B/2) f_C,
    M_p f_B=−(B/2) f_B,       M_p f_C=−(C/2) f_C,
    M_r(v f_C)=(3B/2) v f_C.                                (4)

For example the extra cross term
−2v′f_C′ in the last identity equals
(B−ρ)v f_C. Also ρ″=3ρ²−4ρ+BC,
so on the ordered basis 1,ρ the
matrix of M_r is

    [−1  −BC]
    [ 3    3].

Its negative eigenvalue has magnitude
√(4−3BC)−1. Use the three names

    y_B=B/2,      y_C=C/2,       y_R=√(1+3δ²/4)−1           (5)

only for standing waves.

For the dimension bounds below, a
nonvanishing real solution of a scalar
eigenvalue equation on the interior of
an interval gives a form lower bound by
that eigenvalue. Require Dirichlet
conditions where this solution vanishes
at an endpoint, Neumann where it has
zero derivative and nonzero value.
Indeed writing a test function as the
solution times g and integrating by
parts leaves the integral of the
solution squared times |g′|² after
subtracting the eigenvalue term. Use
tests vanishing near any Dirichlet
endpoints first, then density.

* **Real even V.** The interval starts
  and ends at extrema, with a single
  zero of v halfway. The radial space
  has Neumann conditions. The matrix
  gives a negative there. Imposing a
  zero at the midpoint leaves only
  positive form by v f_C on each half.
  The perpendicular space has Dirichlet
  conditions. Here f_B is odd about
  zero and supplies a negative. Imposing
  a zero at the midpoint leaves a
  nonnegative form by v itself on each
  half, since M_p v=0. We can drop
  the endpoint restrictions at the
  original extrema for this last bound.
  Thus both negatives are simple, of
  magnitudes y_R and y_B.
* **Imaginary odd V.** The interval
  starts and ends at zeros and v has
  one sign inside. On the radial space
  with Dirichlet conditions, M_p has
  nonnegative form by v, so M_r has
  no negatives. Perpendicular variations
  have Neumann conditions. Both f_B
  and f_C are now even, giving two
  negatives. Imposing zero at both
  endpoints leaves nonnegative form.
  So the only negatives have magnitudes
  y_B and y_C, both simple.

Each additional zero restriction in
this argument costs at most one real
dimension. These conclusions concern
the reflected problem throughout.

## Step 2. No exact tie between standing-wave rates

The following is the arithmetic input
to our proof. For algebraic 0<z<1 the
hypergeometric value

    F(z)=Σ_{n≥0} [binom(2n,n)/4ⁿ]² zⁿ

is transcendental by [Huber and Wüstholz,
Proposition 19.3](https://arxiv.org/pdf/1805.10104#page=192).
This is their function with parameters
1/2,1/2,1 since the rising product
starting at 1/2 divided by n! is
binom(2n,n)/4ⁿ. We apply it only
inside the disk of convergence.

The length of **one** scalar excursion
between zeros, by 410, is

    8π = 2√2 ∫₀^{π/2} dt/√(C−B sin²t)
       = π√(2/C) F(B/C).

Indeed expand the reciprocal square
root and integrate the uniformly
convergent series. The integral of
sin^(2n) t is π/2 times binom(2n,n)/4ⁿ
by integration by parts. Since
B=1−δ/2, C=1+δ/2, algebraic δ would
give algebraic 0<B/C<1 and at the
same time F(B/C)=8√(C/2) algebraic.
Therefore δ is transcendental.

In either pair the faster growth rate
divided by the slower one is irrational.
Otherwise fix the rational ratio r>1.
Replace δ by a variable z. Then

    μ(y_B)−r μ(y_R)    or    μ(y_C)−r μ(y_B)

is an algebraic function over the field
of rational functions with rational
coefficients, analytic on an interval
containing [0,10⁻⁶]. It is nonzero as
a function since at zero it is 1/2 or
(1−r)/2 respectively. Thus it satisfies
a polynomial relation in z and its
value with rational coefficients and
with constant coefficient in the value
a nonzero polynomial of z. For example
use the minimal polynomial and clear
denominators, extending the identity by
continuity. Vanishing at δ is impossible.

Consequently for any positive number g
at most one positive integer j has jg
equal to a growing rate at V. This
includes the single-rate case trivially.
It will let us identify the symmetry
of the motion leaving a standing wave.

## Step 3. Read the first failure of the local test

Fix a change and take time zero from
now through Step 6 at the fixed late
checkpoint of [410's local test](../410-boundaries/PLAN.md#one-local-decision-about-convergence).
We may take it as late as needed for
the following arguments. Write Y(t,h)
for the displacement state (u−V,u_t)
at setting a₀+h and y(t)=Y(t,0).
Use H(t), P_s, P_u as in that proof,
for the linearized state evolution
and its stable and unstable projections.
Write μ_max, μ_min for the greatest
and least growing rates. In particular

    ‖H(t)‖≤K exp(μ_max t)    for t≥0.

The nonlinear part N of the state
equation has the polynomial form from
410 with Q replaced by V.

At this checkpoint Y(0,h) depends
analytically on h. Let Z(t,h) be
the motion obtained from the stable
graph (8) of 410 with initial stable
data P_sY(0,h). This curve is analytic
in h even in a norm of exponential
decay on t≥0. Indeed if the stable
estimate is K exp(−βt), use the norm
sup exp(βt/2) ‖Z(t,h)‖. In the two
convolutions the decaying kernels
still have bounded integrals after
weighting, since β/2<β. Choose the
ball radius sufficiently small and
then the checkpoint sufficiently late.
Contraction and analytic dependence
follow by the same uniform iteration.
The resulting trajectory is the one
of 410 by uniqueness in the unweighted
ball. In particular y(t)=Z(t,0) decays
exponentially.

Now

    Y(0,h)−Z(0,h)=h^d c+O(|h|^(d+1)),       c≠0             (6)

with c in the unstable space. The
order d≥1 is finite since the local
test is analytic and cannot vanish
identically near a change. Take Taylor
coefficients Y_k(t), Z_k(t) in h,
including division by k!, on any fixed
finite interval. For k<d the coefficients
are equal by evolution from matching
initial coefficients. In particular
they decay exponentially with time.

At order d the difference w=Y_d−Z_d
satisfies

    w(t)=H(t)c+∫₀ᵗ H(t−s) B(s) w(s) ds,
    B(s)=N′(y(s))=O(exp(−βs/2)).

Here and in the coefficient argument
B(s) denotes a bounded operator. This
solution cannot stay bounded. If bounded,
it would satisfy 410's two-integral
formula with linear forcing B(s)w(s)
and zero stable data. By taking the
checkpoint late, sup ‖B(s)‖ is small
enough for that map to contract in
the unweighted bounded norm. Its only
fixed point is zero, contrary to c≠0.

### A linear estimate for the later coefficients

Consider the same integral equation for
w with arbitrary starting data, adding
to B(t)w(t) the prescribed forcing

    exp(νt)(f+O(exp(−εt))),       ν≥0,   ε>0.

If ν equals a growing rate assume the
projection of f there vanishes. We will
use the following alternatives.

* For some growing rate μ>ν,

      w(t)=exp(μt)(p+O(exp(−ct)))

  with p a nonzero growing eigenvector
  and c>0.
* Otherwise

      w(t)=exp(νt)(p+O(exp(−ct)))

  for some p, possibly zero, and c>0.
  If ν differs from every growing rate
  then p is determined by f. Its stable
  projection is

      ∫₀^∞ exp(−νr) H(r) P_s f dr

  and its projection at rate μ is the
  projection of f there divided by ν−μ.
  If ν equals a growing rate the same
  formulas hold on all other parts.

Here and below positive exponents in
error estimates may shrink from one
use to the next. We prove the estimate
to keep track of the very slow mode
in (5).

First put m=max(μ_max,ν). For any
small ξ>0 the norm of w is O(exp((m+ξ)t))
by the forward integral and Gronwall,
since B is integrable after the common
exponential is removed from the solution
and the evolution estimate. Choose
0<ξ<β/8.

If m>ν is the greatest rate still
under consideration, the projection
at that rate, multiplied by exp(−mt),
has a limit with exponentially small
error. The integrand for its variation
is bounded by a constant times

    exp((ξ−β/2)t)+exp((ν−m)t).

If this limit vanishes, represent that
projection by the negative integral of
its forcing from t to infinity, with
kernel exp(m(t−s)). Retain this formula
for each rate discarded in this way.

If the limit is nonzero the first
alternative holds. Indeed all discarded
parts by the tail formula, and all lower
parts by forward integration, are then
O(exp((m−c)t)) for small c>0. If the
limit is zero, put m′ equal to the
maximum of ν and all remaining rates.
Improve the upper bound on w to
O(exp((m′+ξ)t)) as follows. Given
O(exp(bt)) with m′+ξ<b≤m+ξ, the total
forcing is

    O(exp((b−β/2)t)+exp(νt)).

All discarded rates are at least m,
so their tail integrals keep this bound.
On the remaining parts the forward
evolution costs O(exp(m′t)). Integrating
there gives a common new bound with
exponent max(m′+ξ,b−β/4). This strict
slack absorbs any factor t from equal
exponents. Finitely many improvements
suffice. This also justifies the bound
used above at each new greatest rate.

At the end, with greatest remaining
exponent at most ν, the total forcing
is exp(νt)(f+O(exp(−ct))). After division
by exp(νt), the stable and slower parts
have decaying forward kernels, and
the faster discarded parts have
decaying backward kernels. Integrating
the constant forcing gives the displayed
formulas with exponentially small error.
At equality of rates the normalized
projected derivative is exponentially
small by the assumption on f, so that
component also has a limit with
exponentially small error. This proves
both alternatives.

Apply this first with ν=0 and f=0 to
the unbounded difference at order d.
For some rate μ₀ and eigenvector p≠0,

    Y_d(t)=exp(μ₀t)(p+O(exp(−ct))).                          (7)

Indeed Z_d decays. In particular no
extra power of t is needed at this
first growing order.

This also pins d for **any** sufficiently
late fixed checkpoint. It is the first
order of the actual trajectory's Taylor
coefficients that is unbounded forward
in time. Shifting the checkpoint by
any further fixed amount simply restricts
those same coefficient functions to a
later interval. The argument applies
equally to a pure launch at fixed T,
including a test time chosen using the
limiting family whenever the stable
trajectory is already sufficiently
small there.

## Step 4. Find the rate per power of the adjustment

Take any finite integer N≥d so large
that

    (N+1) μ_min/d > μ_max.

For a standing wave this may be a huge
number. We need existence of a finite
expansion, with no proposed computation
through all these orders.

We claim that for some rate μ and
integer j,

    d≤j≤d μ_max/μ_min,         g=μ/j ≥ μ_min/d,

the coefficients through N have the form

    Y_k(t)=exp(kg t)(p_k+O(exp(−ct))),      1≤k≤N,          (8)

where p_k=0 for k<j, and p_j≠0 lies in
the growing direction for μ. Moreover
every p_k is fixed by each linear
symmetry of the equation that preserves
the reflected space and fixes V and p_j.
For this last statement it suffices to
consider signs, conjugation and spatial
translations, including their compositions.

Start with j=d, g=μ₀/d by (7). Suppose
orders through k−1 have the required
form. The integral equation for Y_k
has the same B(t) as above. Its added
forcing consists of products of two
or three earlier positive-order
coefficients, with orders summing to k.
The operations are the quadratic and
cubic terms of

    N(y+W)−N(y)−N′(y)W.

This follows by expanding the integral
on any fixed time interval. These
operations are bounded multilinear maps
in the state norm and their coefficients
converge exponentially to the ones at
y=0. Thus the added forcing has the
form in the linear estimate with ν=kg.
The leading vector f is fixed by the
same symmetries as the previous leading
vectors since the operations at zero
commute with those symmetries.

By Step 2 there is no growing rate
equal to kg since jg is already one
and k>j. If the second alternative
holds we obtain (8) also in degree k
with the same g, preserving symmetry
by the displayed formulas. Indeed the
linear evolution and its projections
commute with the symmetries fixing V.
If the first holds at a rate μ′>kg,
replace j by k and g by μ′/k. All
previous normalized limits then vanish
with exponentially small error because
g increased. The new leading vector
is the eigenvector at μ′. This starts
the symmetry assertion again.

This proves (8) by induction. In
particular j=d with a single rate.
Even with two rates there can be at
most one replacement, since it requires
a strictly faster rate. We need no
lower bound on how far apart two
unequal exponents are, and no
assumption of a nonzero first derivative
in (6).

## Step 5. Follow the expansion for a growing time

Let z(t)=|h| exp(gt). While z≤ε₀ for
a fixed sufficiently small ε₀, we have

    Y(t,h)=y(t)+Σ_{k=1}^N h^k Y_k(t)+O(z(t)^(N+1)).         (9)

The Taylor statement at a fixed time
alone would not justify (9). Denote
the truncation by W. Its initial error
is O(|h|^(N+1)) by analyticity. In its
integral equation the discrepancy in
the force is O(z^(N+1)), since terms
through order N cancel, the sum is
finite and (8) bounds every coefficient.
If ‖Y−W‖≤z, then

    ‖N(Y)−N(W)‖ ≤ C(‖y(t)‖+z) ‖Y−W‖.

This uses a local bound near the origin.
The coefficient in parentheses has a
uniformly bounded time integral since y
decays and the integral of z through
this interval is at most ε₀/g.

Divide the difference estimate by
z(t)^(N+1). The kernel from the
linear evolution is now bounded by

    K exp(−[(N+1)g−μ_max](t−s)),       t≥s,

with strictly positive decay. Its
integral bounds the contribution of
the discrepancy. Gronwall with the
integrable Lipschitz coefficient gives
a uniform bound on the quotient, using
ε₀≤1 throughout. Reducing ε₀ so this
bound times ε₀^N is below one closes
the assumption by continuity. This
proves (9).

### A complete outgoing motion on each side

Put D_h=log(1/|h|)/g. For either fixed
sign e=sign h, shift time to D_h+s.
As h tends to zero we have convergence
of states on compact s intervals to a
complete outgoing motion X_e(s) relative
to V. Its expansion at s→−∞ is

    X_e(s)=Σ_{k=1}^N e^k exp(kg s) p_k
                   + O(exp((N+1)g s)).                      (10)

Here e^k means the kth power of the sign.

Indeed the initial energies at the
fixed checkpoint are bounded. As in
[410's shifted convergence](../410-boundaries/PLAN.md#shifted-convergence-and-energy),
precompactness at each shifted negative
integer, diagonal selection and forward
continuous dependence give a complete
subsequential limit. For fixed s with
exp(gs)≤ε₀, (8)–(9) give (10) with
one uniform remainder constant.

Two motions satisfying (10) are equal.
On an early interval the sizes are
O(exp(μs)) and the difference at a
starting time r is O(exp((N+1)gr)).
Propagate it forward using H and
Gronwall as in 392. After removing
exp(μ_max s) from the difference its
bound at a fixed early s is at most

    C exp(((N+1)g−μ_max)r)
                        exp(C ∫ᵣˢ exp(μv) dv).

It vanishes as r→−∞. This proves
uniqueness, hence convergence along
the whole side. In particular applying
any symmetry of Step 4 that fixes
the leading state preserves (10),
so the complete motion has that
symmetry. Keeping only the first
nonzero order here could miss a faster
mode when jg<μ_max.

## Step 6. Fix the energy clock

The total state (V,0)+X_e is nonconstant
by p_j≠0 and has energy tending to E_V
in the remote past. Its energy strictly
decreases over every positive interval.
Otherwise dissipation makes the solution
stationary there, hence everywhere by
uniqueness in either time direction.
Local backward uniqueness follows from
[408's local argument](../408-peaks/PLAN.md#put-the-profile-at-the-limiting-event).

Take η strictly between zero and the
smaller of the two drops by shifted
time zero. Thus each complete motion
meets E_V−η at a unique time s_e.
By convergence on fixed windows, for
every small ζ>0 the motions with that
sign of h meet the same energy between
D_h+s_e−ζ and D_h+s_e+ζ for all small
enough |h|. Monotonicity excludes any
earlier meeting. This proves (1) with
the fixed checkpoint time added back.
Subtract (1) at h and h/2 for the
halving limit.

## Step 7. Can a standing wave border two surviving turns?

At such a change the outgoing state of
(10) uses just one leading direction,
with the same rate on both sides. Its
overall sign does not affect the following
restrictions.

| V | Leading variation of the field | Symmetry preserved in the outgoing motion | Final absolute winding |
| --- | --- | --- | ---: |
| Real even | Radial, y_R | Real field | 0 |
| Real even | Imaginary multiple of f_B | u(x+8π)=−u(x) | 1 |
| Imaginary odd | Real multiple of f_B | u(x+8π)=−u(x) | 1 |
| Imaginary odd | Real multiple of f_C | u(x+8π)=conj(u(x)) | 0 |

Indeed in every row both V and the
leading state are fixed by the indicated
operation, using (4) and the half-period
sign change of v. The velocity variation
is just a real multiple of the field
variation. All operations preserve the
reflected space. Thus Step 5 applies.

To justify the last column, the complete
outgoing motion stays below E_Z at each
finite time. By [410's list and
convergence](../410-boundaries/PLAN.md#what-happens-at-long-times)
it converges to an individual stationary
profile on that list, with the indicated
symmetry. A standing wave is excluded
by strict energy decrease. A single dip
is excluded too. In the first row a
real nonvanishing wave has zero winding,
and in the other rows the magnitude
repeats after 8π. The remaining uniform
profiles are constant in the first and
last rows. In the last row this follows
because conjugation reverses winding.
The middle rows require odd winding,
so only ±1 remain.

Each side therefore leads to a uniform
profile. Choose a **fixed** late shifted
time by which that outgoing motion has
entered the open stable neighborhood of
its profile in the reflected space from
[410](../410-boundaries/PLAN.md#one-local-decision-about-convergence).
By Step 5 the entire sufficiently small
punctured side enters it as well. Every
state there converges to that same
uniform profile. This rules out any later
departure, even after a second long wait.
Thus the standing-wave change is isolated
among all changes. In particular no
standing-wave change is a boundary of
a uniform two-turn outcome.

### Finiteness at the two upper levels

There are finitely many standing-wave
changes by compactness of the change
set, the strict local maximum property
of 410 and the absence of a higher
level of changes. Even a standing-wave
profile attained on a locally constant
interval would require a strictly higher
level at an endpoint of a maximal such
interval. Indeed the endpoint would be
a change and all sufficiently near
other final energies would have to be
lower. The two arc endpoints are uniform.
Thus **every** standing-wave occurrence
is a change.

In the same way a locally constant interval
giving a two-turn dip would require a
standing-wave change at one of its ends.
Step 7 forbids this since the nearby
outcomes there are uniform. So every
two-turn dip occurrence is a change.
An accumulation of distinct such
changes would have to be a standing-wave
change by 410, again impossible. Thus
the settings giving two-turn dips are
finite. Accumulation of changes giving
one-turn dips at a two-turn dip is still
open.

## Step 8. Two sides of a dip

If V has one dip, normalize the growing
state as in Step 1 so that positive
coefficient raises the minimum. Then
j=d. Call a side outward if the first
nonzero term e^d p_d in (10) has positive
coefficient and inward otherwise.

Write m for the signed winding of V,
l=|m|, a_l for the minimum, E_l for
the dip energy. At a sufficiently early
fixed time in (10) the total field has
winding m and the same sign as V at
zero. The minimum is strictly above
a_l on the outward branch, strictly
below a_l on the inward one. To see
this, the smooth leading variation raises
or lowers the length to first order
at the minimum. The minimum is unique
and nondegenerate by the simple turning
root in 410, so the smooth perturbed
minimum has that same derivative. The
remaining terms are of smaller order
in the uniform norm by H¹ embedding.

At that fixed time the total energy is
strictly below E_l by Step 6. All these
strict tests transfer to the corresponding
side of the actual settings by Step 5.
Apply [410's neck inequality](../410-boundaries/PLAN.md#the-neck-inequality-on-the-longer-ring).

* On the outward side the motion can
  never leave the set with minimum above
  a_l, winding m and this sign at zero.
  It converges to the matching uniform
  twist, by the stationary list and
  energy below E_l.
* On the inward side it can never enter
  such a set for **either** winding sign
  of magnitude l or either sign at zero.
  Thus it cannot converge to any uniform
  twist of that winding magnitude. At
  l=1 it must converge to a unit constant.
  At l=2 it ends with absolute winding
  zero or one. The list also permits a
  one-turn dip in this last case.

The reasoning also applies to the
complete outgoing waves themselves.
On the inward side, a later zero after
that checkpoint is necessary by the
winding change. We give only the energy
clock in (1).

### Actual switches are forced

At every boundary of a given uniform
two-turn profile the limit is a two-turn
dip with matching winding and sign at
zero by [410](../410-boundaries/PLAN.md#the-sign-follows-from-late-exits)
and Step 7. There are finitely many
such dip settings. Between consecutive
ones the status of belonging to each
uniform two-turn outcome is constant,
since there is no boundary of that
outcome there. No standing-wave or
one-turn dip setting can give a
two-turn switch, by Steps 7 and 8.

Immediately on the two sides of any
two-turn dip the two decisions in
Step 8 apply. At odd d one side has
the matching uniform two-turn outcome
and the other ends with smaller winding
magnitude. At even d both sides have
the same decision. An isolated dip
between two outward sides leaves the
same uniform profile on both sides.
This proves the parity rule. Along
an arc starting with outward shared
motion the two-turn status starts on
and ends off, so an odd number of
switches is necessary. The initial
uniform twist has winding +2 with
positive value at zero by [392's
no-zero result](../392-crossover/PLAN.md#the-outcomes-persist-near-equal-motion)
and reflection. Thus up to and including
the first switch the two-turn profiles
keep these signs. In particular the
first switch must approach one of
the two +2 dips with positive value
at zero.

## Step 9. How close are the finite-launch switches?

Fix an odd-order two-turn switch a₀
of the complete arc. Compare (1) and
(2) of [410](../410-boundaries/PLAN.md#two-versions-of-the-prediction)
using their common shifted clock s.
Write Δ=2λ−Λ>0. At each fixed s,
on a small complex disk around a₀,
the two states differ by

    O(exp(−Δ T)).                                            (11)

Indeed at s=−T the difference is
O(exp(−2λT)) uniformly there by
[410's analytic expansion](../410-boundaries/PLAN.md#analyticity-in-the-setting).
Up to a fixed sufficiently negative
s₀ both displacements from the repeated
dip are O(exp(λs)). For the complete
motion this follows from that expansion,
and for the pure launch the integral
bootstrap of 410 holds with complexified
coordinates too. Propagate their
difference forward using the bound
K exp(Λ(s−r)) from 410. After division
by exp(Λs), the Lipschitz coefficient
in Gronwall is O(exp(λs)), integrable
uniformly from −T. Thus (11) holds at
s₀. The finitely many contraction steps
to the chosen time in 410 are locally
Lipschitz in initial data and analytic
in the parameter on a smaller disk.
This gives (11) there, without any
growth of the number of steps with T.

At the fixed late checkpoint of (6)
use the same local test and the same
one-dimensional unstable coordinate
at V for both curves. Denote the scalar
test functions by f(h), f_T(h). By
the graph contraction, ψ is locally
Lipschitz since the difference of the
initial stable terms in its integral
formula is bounded by K times the data
difference, and the remaining map has
Lipschitz constant below 1/2. Hence on
a sufficiently small complex disk

    f(h)=c₀ h^d+O(|h|^(d+1)),       c₀ real nonzero,
    f_T(h)−f(h)=O(exp(−ΔT)).

For all large T in a sufficiently small
fixed real neighborhood, convergence
to a two-turn dip is equivalent to
f_T(h)=0. Passing the test implies
convergence to V directly. For the
converse use [the exit argument of
410](../410-boundaries/PLAN.md#one-local-decision-about-convergence)
with a sequence T→∞ and h→0 if needed.
Failing the test requires exit from
the ball. On each fixed time interval
after the checkpoint the trajectories
converge to the one staying within a
quarter of its radius, by (11). The
exit times relative to the checkpoint
tend to infinity. If approaching **any**
two-turn dip, the exit energies would
be at least E_V, hence tend to E_V by
dissipation and comparison at each
fixed time. Precompactness gives a
limit on the boundary of the ball.
It is nonstationary, so it loses energy
over a fixed interval, contradicting
the exit energy limit and required
final energy. This proves the uniform
neighborhood assertion.

At h=±K exp(−ΔT/d) for a sufficiently
large fixed K, f_T has opposite signs.
By the Cauchy integral formula its dth
derivative converges to that of f
uniformly on a smaller closed disk.
This derivative stays nonzero there
after shrinking the disk. Hence by
Rolle's theorem there are at most d
distinct real zeros in that neighborhood,
and at least one zero of odd order
between the two test settings by the
change of sign. At each zero the same
checkpoint may be used in (6), since
the motion on the stable graph remains
small and decays exponentially with
the uniform bounds there. Thus an
odd-order zero is a switch by Step 8.
This proves (2) and local uniqueness
for d=1. It supplies no absolute
position of the limiting switch.

## What would someone timing the wave see?

For a fixed side put h_n=h₀/2ⁿ with
h₀ nonzero and small, and J=j log(2)/μ.
By (1),

    t(h_n) = nJ+constant+o(1).

Suppose instead the energy is read once
per unit of time from a common clock.
Stop at the first sample at or below
E_V−η. This rounds the time up on that
grid. If J is not an integer the measured
extra waits eventually take only the two
values floor(J), floor(J)+1. Both recur.
Indeed the true increments tend to J,
so eventually no other rounded differences
are possible. Their average tends to J
by telescoping, forcing limiting fractions
1−{J} and {J} respectively. Here {J}
is the fractional part. Thus discrete
readings can keep giving different
increments even when the actual wait per
halving converges.

For any fixed positive integer n₀ the
average over n₀ consecutive late
increments differs from J by at most
1/n₀+o(1), by rounding only the two ends.
In particular averages over 256 and
2²⁷ late increments eventually have
errors below .005 and 10⁻⁸ respectively.
We test below which rates and integers
can be distinguished at those tolerances.

This uses exact halving relative to the
actual boundary. A fixed error in a₀
can eventually exceed the adjustment
itself. It may even put the observations
on the wrong side. Nor do we bound the
number of earlier halvings needed to
see these predictions. The rate tests
are a way of interpreting well-controlled
launches with known boundary. Locating
it remains a separate problem.

## Finite checks before scoring

Use standard Python with integer and
rational bounds. Take as given the
enclosures of 410 with the constants
below. No input files or new pilots.
The finite tests concern rates and
reading resolution. They cannot show
which change occurs first, locate it,
estimate the actual d without data, or
replace review of the analytic proof.

### Five clocks

In `rates.csv` use rows 1,2,3,4,5 in
order for y₁,y₂,y_B,y_C,y_R. After
the row number give the two standing
δ endpoints below as integers in units
of 10⁻³⁸. Use two zero placeholders
for the dips. Then give lower and upper
endpoints for y and for μ in that order,
rounded outward to multiples of 10⁻⁴⁸
and stored as integers in those units.

For the dips use [410's outer k
endpoints](../410-boundaries/dips.csv)

    [2276003154,2276049542]/2³⁵,
    [6840840672,6840887334]/2³⁵.

With A=2k², B=1−k²−δ/2 use δ between
zero and 10⁻⁶ from 410. In (3) y_l
decreases in A and increases in B
by [376](../376-periods/PLAN.md#the-two-columns-for-every-root).
Use the upper k and upper δ together
for the lower endpoint of y and the
two lower inputs together for the upper.

For the standing profiles find consecutive
multiples of 10⁻³⁸ bracketing δ between
zero and 10⁻⁶. By the excursion length
and the [mean identity of 392](../392-crossover/PLAN.md#resolve-the-small-rate-difference)
this requires signs at the endpoints of

    M(√δ,√(1+δ/2))²−1/32,

with M the common arithmetic-geometric
mean. Indeed the same 8π length equation
applies with k=0. Require strictly
negative then positive. The expression
increases by the integral formula there.

Use these stored endpoints for (5).
The first y_B decreases in δ. The other
two increase. For all five rows use
the **stored y intervals** in μ(y)
at corresponding ends since μ increases.

The driver uses bisection in δ and
ordinary arithmetic and geometric
means. The checker verifies both signs
using the squared iteration

    (X,Y) → (√(XY), (X+Y+2√(XY))/4).

In these iterations only allow up to
20 steps with outward rounding to
multiples of 10⁻⁸⁰. Use the smaller
and larger means to bound the common
limit. The driver uses integer square
roots, the checker bisection with
squared comparisons.

For the y and μ bounds the driver
takes positive square roots directly
using 80 decimal places with outward
rounding, retaining exact roots on
the grid. Require both sides of each
such root enclosure to give the same
final rounding for that endpoint.
The checker compares adjacent grid
points by squaring the translated
quantities for (3) and y_R, and by
μ(μ+1/2)=y for the rates. Use exact
rational comparisons for y_B,y_C.

Require strict positivity. Predict
on the stored intervals

    3·10⁻⁷ < δ < 3.2·10⁻⁷,
    .49 < μ(y₁) < .50,    .43 < μ(y₂) < .44,
    .4999999 < μ(y_B) < .5 < μ(y_C) < .5000001,
    6·10⁻¹⁴ < μ(y_R) < 8·10⁻¹⁴.

Check strict separation of every pair
of rates. Predict that for either dip
or either angular rate of a standing
wave the ratio μ_max/μ is below
1.000001 whenever that rate applies.
This refers to the other rates present
at the **same profile**. A rate divided
by itself is exactly one. In the imaginary
standing case this also bounds j/d by
Step 4 and forces j=d for d≤10⁶.
For a real standing wave predict

    6·10¹² < μ(y_B)/μ(y_R) < 8·10¹².

### Can the readings distinguish them?

During review before freezing the plan,
we caught an inconsistency in the first
draft. The proposed upper bound 11.4
for the first eight short delays omitted
that eight times the second dip's delay
exceeds 12.8. Thus a lower bound of
12.4 at j=9 would not separate all the
later possibilities. We include j=9
in the comparisons and bound j≥10
separately. No scoring preceded this
correction.

In `readings.csv` give 45 rows ordered
first by rate number 1 through 5, then
j=1,…,9. Record both indices and the
two endpoints of j log(2)/μ, using
opposite ends of the **stored rate**
interval. Round outward to integer
units of 10⁻¹⁰. Use the first 96 terms
of 2Σ_{k≥0} (1/3)^(2k+1)/(2k+1) for
log 2 in the driver with tail bounded
by twice the next term, by integrating
the geometric series. In the checker
use Σ_{k≥1} 2^(−k)/k through k=256
with tail at most 2⁻²⁵⁶. Verify the
adjacent rounding inequalities.

Next give the two integer increments
under unit time sampling, lower first,
using the stored intervals. Require
strict containment between successive
integers to report this pair. Otherwise
use two zeros and record a miss.
Last give two counts, using tolerances
.005 then 10⁻⁸. For each tolerance
expand **each** stored interval by that
amount at both ends. Count how many
of the 45 expanded intervals meet
the present expanded interval, including
itself and any touching at an endpoint.

The driver uses integer grid arithmetic
and checks all pairs. The checker finds
the possible increments by bracketing
the original lag intervals strictly
between the reported integers and
checking adjacency, or testing for a
contained integer on a miss. Use counts
of left and right endpoints in sorted
order for the intersections. Compare
every header, entry, order and row count.

Predict on the stored intervals

* For j=1 the two dip increments before
  sampling lie in (1.40,1.42) and
  (1.60,1.61) respectively. Both angular
  ones lie in (1.38,1.39), and the
  slow one lies between 9·10¹² and
  11·10¹².
* All 45 pairs of sampled increments
  resolve. At tolerance .005 the only
  distinct rows meeting are the two
  angular rows of the same j, for every
  j. At 10⁻⁸ every count is one.
* Every j=9 row is strictly separated
  from all rows through j=8 after
  expanding each by .005. The lowest
  possible increment at j=10, using
  the greatest of the five
  stored upper rate endpoints and a
  lower bound for log 2, exceeds 13.8.
  Every upper endpoint at j≤8 except
  those of the slow motion is below
  12.9. Thus discrimination of the
  short delays through j=8 also excludes
  any larger integer. For the slow row,
  comparisons against arbitrarily
  high integers of the other rates
  are outside the test.

Keep every forecast miss including
equality on strict comparisons. A
failed control, disagreement or
undecided numerical bound leaves the
affected conclusion open. Aim for
seconds per program on one CPU.
