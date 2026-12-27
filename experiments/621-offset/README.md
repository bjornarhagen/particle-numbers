# 621 · Is the blind instrument unique?

**Yes, among smooth real receivers
with positive initial profile.**
Fix the two rotating carriers
of [619](../619-movie/).
For their matched nonconstant
receiver G the two intensity movies
agree forever. Every other positive
preparation reveals the difference
somewhere by the ninth time
derivative, even allowing arbitrary
initial receiver velocity. Adding
a constant to the squared profile
breaks the tie.

| Initial receiver | First different derivative somewhere on the ring |
| --- | ---: |
| G at rest | Never |
| Nonconstant change in squared value | 7 |
| Constant change in squared value, nonconstant initial rate of change of intensity | 8 |
| Constant change in squared value, constant initial rate, at least one nonzero | 9 |

All rows assume a positive start
and a nonconstant matched profile.
The ninth-order bound with initial
velocity improves the plan.
Allowing zeros and both signs, only
G, −G and the zero receiver, all
at rest, stay blind.
The classification holds for a
fixed pair of carrier launches.

## Setup

Here are the equations on the ring
of length 96, for real C and complex v.

    □=∂tt−∂xx,       U=C²,       I=|v|²,
    □C=(1−U−2I)C,   □v=f v,     f=1−2U−16I.

Observe U everywhere for any positive
duration starting at launch. Call a
receiver blind to the pair if the
two movies agree. Write B=C(0),
D=C_t(0), S=B² for its smooth
initial data and squared profile.
Subscripts numbered from zero count
ordinary time derivatives at launch.
Primes denote spatial derivatives.

Start from a [stationary solution
of 619](../619-movie/README.md#a-patterned-receiver-that-can-miss-a-distinction-forever)

    C=G(x)>0,   v=V(x) exp(±iωt),   V=A(x)exp(iθ(x)),
    A>0,        θ′=j/A²,              J=ωj≠0.

Write Y=G² and f_old=1−2Y−16I₀.
Then G″=(Y+2I₀−1)G and
(∂xx+f_old)V=−ω²V. These profiles
are real analytic from the ordinary
equations. We use the same two
carrier launches V,P=±iωV with
every B,D. For Δ denoting the plus
case minus the minus case, a
nonzero ΔU_k at one site suffices
to separate the movies. No time
analyticity assumption is needed.

## The first varying coefficient

Let g=f−f_old. Suppose g₀,…,gₙ₋₁
are spatial constants, the same
for both signs. The list is empty
when n=0. Then gₙ also agrees for
the signs but may vary spatially.
We claim

    ΔI_k=0 for k<n+5,     ΔI_(n+5)=32J gₙ′,
    ΔU_k=0 for k<n+7,     ΔU_(n+7)=−128 S J gₙ′.

Use the real dot product on complex
values. The quantities V·V, V·P=0,
P·P, V·V′ are independent of the
sign, while V′·P=±J and V·P′=∓J.
Write L=∂xx+f_old. It acts on both
V and P by −ω². The recurrence is

    v_(k+2)=L v_k+Σ[r=0,…,k] binom(k,r) g_r v_(k−r).

Through order n+1, the derivatives
are constant linear combinations
of V,P with the same coefficients
for both signs. The next two add
respectively

    gₙ V,    g_(n+1)V+(n+1)gₙ P

to such combinations. At order n+4
the only term involving a first
spatial derivative of V or P from
the product rule is 2gₙ′V′. At
order n+5 these terms are

    2g_(n+1)′V′+2(n+1)gₙ′P′.

All other terms at these two orders
are combinations of V,P with common
coefficients. This accounting holds
inductively. As long as I agrees
through an order, the C equation
gives agreement through two more,
so all g coefficients needed for
the next recurrence agree.

In I_(n+4) the extra term uses
only V·V′. In I_(n+5) the two
terms sensitive to the sign give

    4gₙ′[(n+1)V·P′+(n+5)P·V′]=±16J gₙ′.

The receiver first gains a possible
difference −2B ΔI_(n+5) in C_(n+7).
Squaring proves both formulas.

## Resting receivers

First let B>0 and D=0. Since
g₀=−2(S−Y), order seven separates
every spatially nonconstant change
in S. For S=Y+δ with δ constant
we also have g₁=0. If δ=0 the
matched solution already proves
blindness. Otherwise use

    v₂=(−ω²−2δ)V,      I₂=−4δI₀,
    U₂=2δ(1−2Y−δ−2I₀+G′²/S),
    g₂=−4δ(1−δ+H),
    H=−2Y−18I₀+G′²/S.

Indeed U₂=2BB″+2(1−S−2I₀)S and
BB″=GG″+δG′²/S. At a maximum
of G, stationary balance gives
I₀≤(1−Y)/2. At a minimum it
gives the opposite inequality.
Consequently

    H(at max G) ≥ 7 max Y−9,
    H(at min G) ≤ 7 min Y−9.

Nonconstant G forces g₂ to vary.
This proves the ninth-order claim.
It also gives two quantitative
lower bounds. Write osc for the
maximum minus the minimum. On
the shorter arc between extrema
the length is at most 48. Hence

    max |ΔU₇| ≥ 256 min(S) |J| osc(S−Y)/48,
    max |ΔU₉| ≥ 3584 min(S) |Jδ| osc(Y)/48
                 for a constant offset δ.

These are derivative differences.
Extracting them from a noisy movie
requires extra assumptions. For a
small time t the leading term uses
the factor tᵏ/k!, and the gap can
approach zero as the change in
instrument shrinks.

### Zeros and sign changes

Still at rest, allow any smooth
real B and keep G nonconstant. If
B vanishes identically, C stays
zero. Otherwise ΔU₇=0 requires
(S−Y)′=0 wherever S>0. This set
must be dense. Indeed, at a boundary
of the interior of the zero set,
all derivatives of S vanish. Such
a boundary point is also approached
by sites with S>0. All positive
derivatives of S there agree with
those of Y. Passing to the limit
forces analytic Y to be constant,
a contradiction.

So S=Y+δ globally by continuity.
If S has zeros, δ=−min Y<0. At
a minimum of G, use U₂=0 directly,
without dividing by S. Then

    g₂/(−4δ)=−16I₀≤−8+8 min Y
                      =1−δ+7 min Y−9.

The maximum argument still applies
and g₂ varies. Its derivative is
nonzero on an open set, meeting
S>0. Thus order nine suffices
even in this case. If S is positive,
continuity fixes the sign of B,
and replacing B by −B leaves U
unchanged. Exactly **0,G,−G** are
blind at rest.

## Positive starts with initial motion

Take B>0 and now let D be arbitrary.
For agreement through order seven
we need the same constant offset δ.
Also I₁=0 so g₁=−2U₁. For agreement
through eight we need U₁=2BD=d
constant. Then U₂ gains 2D²,
giving

    g₂=−d²/S−4δ(1−δ+H).

For δ≤0 the two terms reinforce
each other when comparing max G
to min G. Both increase or stay
equal, with at least one strict
increase unless δ=d=0. Thus nine
suffices there. For δ>0 and d=0
we already know nine suffices.

Finally take δ>0 and d≠0 and
suppose g₂ is constant. We have
I₃=−4d I₀ from v₃=(−ω²−2δ)P−2dV.
Differentiate

    U_tt=U_xx+(U_t²−U_x²)/(2U)+2(1−U−2I)U

once, using U₁=d and substituting
the same equation for U₂. This
gives

    U₃=d(4−6S−8I₀+Y″/S),
    g₃=−2d(4−6S−40I₀+Y″/S).

At extrema of G the last bracket is

    14Y−16−6δ+(−20+2Y/S)G″/G.

The coefficient of G″/G is negative.
Thus the bracket is strictly larger
at max G than min G, giving a
tenth-order distinction. The only
blind positive preparation remains
B=G,D=0.

### A sharper result after the plan

**Nine also suffices in this last
case.** The order-ten calculation
above gives a conditional bound.
In fact g₂ cannot be constant on
an open arc where G′≠0.

Suppose it were. With W=G′²
and κ=d²/δ, its equation gives
for some constant K

    72I₀=K−8S+(4W+κ)/S.

Use S as coordinate on that arc.
Write a subscript S for differentiation
with respect to it. The ordinary
equation for G becomes

    W_S=G″/G=S−δ+2I₀−1
       =7S/9+K/36−δ−1+W/(9S)+κ/(36S).

Solve the linear equation and
substitute into the intensity.
For constants b,c,e one obtains

    W=7S²/17+bS−κ/4+e S^(1/9),
    I₀=−3S/34+c+e S^(−8/9)/18.

Now enforce the **carrier** equation.
Since I₀=A² and θ′=j/A² it implies

    2I₀ I₀″−(I₀′)²=4(2Y+16I₀−1−ω²)I₀²+4j².

Use I₀″=I₀,SS (S′)²+I₀,S S″ and

    (S′)²=4(S−δ)W,     S″=2W+2(S−δ)W_S.

Both sides are finite Laurent
polynomials in S^(1/9). Equality
throughout the arc forces identical
coefficients, by multiplying by a
large enough power to clear negative
exponents. The highest terms already
contradict this. Those of (S′)²
and S″ are 28S³/17 and 42S²/17.
Put a=−3/34, the coefficient of S
in I₀. After removing a common
factor 4a², the coefficients of
S³ on the left and right are

    (2·42−28)/(4·17)=14/17,
    2+16a=10/17.

Only a polynomial identity is at
issue. No physical continuation of
I₀ outside the arc is assumed.
Every nonconstant G has a suitable
arc. This proves the sharper bound.

### Any real initial position and velocity

The post-plan result also covers
arbitrary real B,D. Nonvanishing
B has fixed sign and the simultaneous
change (B,D) to (−B,−D) leaves U
unchanged. For B with zeros but
not identically zero, agreement at
order seven still implies S=Y+δ
with the nonzero sites dense. The
argument above used no velocities.
Agreement at order eight then gives
(2BD)′=0 on this dense set and
so everywhere. A zero of B forces
the constant 2BD to be zero.
Continuity implies D=0 everywhere.
The resting argument applies.

Finally take B identically zero.
Suppose I agrees through order r−1.
Then C agrees through r+2 since
the forcing difference at order r
is multiplied by B. At the next
order, the product rule gives

    ΔC_(r+3)=−2(r+1)D ΔI_r,
    ΔU_(r+4)=−4(r+4)(r+1)D² ΔI_r

with all lower U differences zero.
Here g₀=2Y, so ΔI₅=64J Y′.
Thus ΔU₉=−216 D² ΔI₅. If D is
nonzero on any arc, Y′ is nonzero
somewhere on that arc by analyticity
and nonconstancy of Y. This completes
the classification for nonconstant G.

## Exceptions and scope

If G is constant, the stationary
equations make A constant and
θ′=k constant. For arbitrary B,D,
vanishing ΔU₇ gives
S′=0 wherever B≠0 and S′=2BB′
already vanishes elsewhere. Thus
B is constant. For nonzero constant
B, agreement through eight similarly
requires D constant. If B=0, then
g₀=2Y and g₁=0 are constant, and
g₂=−4D²−16I₂ with I₂=4Y I₀
constant. So the same calculation
with r=7 gives

    ΔI₇=−128J(D²)′,    ΔU₁₁=−352 D² ΔI₇.

Vanishing of the latter requires
(D⁴)′=0, again forcing D constant.
This order-eleven exception follows
from the equations for a uniform
background. A separate check of
the derivative formula appears below.

All constant preparations are blind.
Write v=exp(iθ)z(t) and C=C(t).
The two ordinary systems differ
only by conjugating z and its
velocity. The −k²z term respects
this symmetry.

If ωj=0 the two launches are
identical or related by one
reflection, invisible for every
receiver. We assume positive A
throughout. We have not classified
complex receivers or other carrier
pairs.

## Exact tests

All [predictions](PLAN.md) passed.
The [24 local tests](tests.csv) use
the stationary ordinary equations
to generate derivatives in x at one
point. They give the following first
nonzero differences in U at that point.

| Case | Change | Order | Absolute difference |
| ---: | --- | ---: | ---: |
| 1 | Added spatial slope in S | 7 | 256 |
| 2 | Added spatial slope in U₁ | 8 | 256 |
| 3 | δ=3/4 at rest | 9 | 480 |
| 4 | δ=−3/16 at rest | 9 | 210 |
| 5 | δ=3/4 and d=1 | 9 | 544 |
| 6 | Same with a tuned carrier slope | 10 | 848/9 |

In case 6 use G′=m, V′=q+i b
as in the plan. At this point
g₂′=17m/2+54q, so q=−17m/108
annuls that slope and gives
g₃′=53m/36. The directly computed
ΔU₁₀ equals −128 S J g₃′ here.
The proof using n=3 assumes g₂
constant in space, a stronger
hypothesis than this local test.
These examples need no periodic
extension. An order-ten first
difference at one site is consistent
with the sharper result. Other sites
already distinguish the carriers.

All [16 controls](controls.csv)
agreed through order ten. They use
matched and zero receivers, zero
current or zero temporal frequency.
The [driver](offset.py) differentiates
products by the binomial rule. The
[checker](check.py) independently
multiplies two-variable Taylor series
through total degree ten, converts
back to ordinary derivatives and
compares with the slope formulas.
Both use rational arithmetic.

An extra check after the plan used
control 2 with D=d+x/7 instead of
zero, for d=−2,0,3/5. In the driver
replace vel by [d,1/7,0,…] and in
the checker replace r by that same
array of ten rationals. With the
four choices of m,b as before,
both calculations confirmed
ΔU₉=−216d²·64b m in all 12 cases.
These supplemental evaluations are
separate from the saved tables.

Another post-plan check used local
plane waves V=exp(ikx)/2 with
k=±3/2 and ω=5/2. They solve the
stationary equations with G²=1/2.
They are local data, without a
periodicity requirement on the
length 96 ring. All 18 exact pairs
gave the stated eleventh derivative,
including zeros. To reproduce from
the project root, run this in a
fresh Python process.

```python
from fractions import Fraction as Q
from itertools import product
from runpy import run_path
from pathlib import Path
src=Path('experiments/621-offset')
driver=run_path(str(src/'offset.py'))
evolve=driver['movie']
evolve.__globals__['N']=12  # Only the in-memory copy.
for k,d,l in product((Q(3,2),Q(-3,2)), (Q(1),Q(0),Q(-2)), (Q(-3),Q(0),Q(2,5))):
 w=Q(5,2)
 pos=[Q(0)]*13
 vel=[d,l]+[Q(0)]*10
 x=[Q(1,2)*[1,0,-1,0][j%4]*k**j for j in range(13)]
 y=[Q(1,2)*[0,1,0,-1][j%4]*k**j for j in range(13)]
 assert w*w==k*k+4
 u,v=(evolve(pos,vel,x,y,a) for a in [w,-w])
 gap=[a-b for a,b in zip(u,v)]
 assert not any(gap[:11])
 J=w*k/4
 assert gap[11]==-352*d*d*(-128*J*2*d*l)
```

Run the original planned tests
from the same project root.

    python run.py 621
    python -B experiments/621-offset/check.py --details
