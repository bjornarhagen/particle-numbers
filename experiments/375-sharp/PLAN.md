# 375 · How much does a little more room cost?

[367](../367-extent/) pins down the exponential
rate of the photon budget for telling three
turns from four. Its upper and lower bounds
still differ by a factor growing like the
21st power of the size. We predict that the
missing factor multiplying the exponential in
the true budget is exactly a **square root**
up to constant factors.

## Predictions

Keep the [steady clouds and instruments of
367](../367-extent/PLAN.md#predictions). The
camera knows the axis, the global coefficient
bound K>0 and a radius H holding at least half
the light in projection. It observes independent
photon positions drawn in proportion to the
brightness. It can see the projection down
the axis or even the full three-dimensional
positions. For either instrument let T(X,ε)
be the least photon count allowing one rule
with error probability at most ε on **every**
allowed cloud. Use X=√K H and keep K fixed
when changing H. The bounds below are uniform
in K. All logarithms are natural.

Write F(X)=√X exp(2X). We predict, for X≥64
and 0<ε≤1/4, that

    2⁻⁶ exp(−70) ≤ T(X,ε) / [F(X) log(1/ε)]
                 ≤ 2^89 exp(70).                            (1)

In particular at fixed accuracy in this range

    log T(X,ε) = 2X + (log X)/2 + O_ε(1).

This last statement holds for any fixed
0<ε<1/2. Both the size dependence and the
high-accuracy dependence in (1) are sharp
up to fixed factors. The constants are loose.
We give no limit for the quotient.

For an increase s≥0 in the allowed size and
the same instrument, K and ε as in (1), the
cost ratio T(X+s,ε)/T(X,ε) is between

    exp(2s) √(1+s/X) / C    and    C exp(2s) √(1+s/X),
    C=2^95 exp(140).                                        (2)

It is also at least one by nesting the classes.
For s→∞ the logarithm of the ratio divided by
s tends to two. For example increasing X by
(log X)/2 multiplies the budget by a factor
of order X. Even a **fixed** addition of 104
to X, a vanishing relative change at large X,
will guarantee more than eight times the cost.
For a fixed addition the constant uncertainty
in (2) persists. We do not claim a limiting
multiplier exp(2s).

## Enough photons for every cloud

Use the [dimension change in 361](../361-disks/PLAN.md#move-the-radius-power-into-the-dimension).
Measure all lengths in units of 1/√K from
now on. Write n=2m+2, so n is eight or ten,
and let r be the length of the first n
coordinates, z the last coordinate. The
amplitude divided by r^m gives a positive
function D on this space with

    |ΔD|≤D,     0<‖D‖₂<∞,     ∫_{r≤X} D² ≥ ‖D‖₂²/2.

The same fractions of D² and of image light
lie in corresponding cylinders and disks by
r^(n−1)=r·r^(2m). Put p=n+1 for the dimension.
We will bound the light fraction in r≤1/2
using a nonnegative source

    q=D−ΔD,          0≤q≤2D.

Let H_t be convolution with

    h_t(x)=(4πt)^(−p/2) exp(−|x|²/(4t)).

As in [361](../361-disks/PLAN.md#a-height-estimate-from-positive-gaussian-averages)
we have D≤exp(1) H₁D and

    D=G*q,        G=∫₀^∞ exp(−t) h_t dt.                    (3)

Indeed −∂_t[exp(−t)H_t D]=exp(−t) H_t q.
Integrate in L², using continuity at zero,
the L² contraction and exponential decay at
infinity. The first inequality follows from
∂_t H_t D≥−H_t D. Both D and ΔD are in
L² so the identities with derivatives follow
by convolution as in 361. Inequalities here
may be used almost everywhere. Nonnegative
integrands allow all the splittings below.

### How much source must stay nearby?

Write e=exp(1). The kernel for H₁D in terms
of q is

    J=∫₀^∞ exp(−t) h_{t+1} dt.

Its integral is one and its second moment
is ∫₀^∞ exp(−t) 2p(t+1) dt=4p. Partition
the nearby region into cells

    k≤r<k+1,    j≤z<j+1,
    k=0,…,⌊X⌋+32,    j any integer.

The remaining source is at distance at least
32 from every point with r≤X. Its contribution
through eJ there has L² norm at most

    e (4p/32²) ‖q‖₂ < ‖D‖₂/3.

Indeed truncate J to distances at least 32,
use its second moment to bound the integral,
and use the L² convolution bound by that
integral. This last bound follows directly
from Cauchy–Schwarz with the kernel as weight
and translation invariance of the integral.

On each nearby cell replace q by its volume
mean. Write Q for the resulting function,
zero elsewhere. The near contribution through
J is bounded pointwise by 128 times a convolution
of Q with a kernel of integral one. To see this
take y,y′ in the same cell at the same angular
direction. Then |y−y′|²≤2. Completing the
square for u≥1 gives

    h_u(x−y) ≤ 2^(p/2) exp(|y−y′|²/(4u)) h_{2u}(x−y′)
             ≤ 128 h_{2u}(x−y′).

Average the right side in y′ over the cell's
radius and height with measure r^(n−1) dr dz,
normalized to one. Integrate the inequality
against q in y. Since q is independent of
angle, the integral of q in radius and height
at each direction gives the same mean after
normalization. Integrate in angle and then
in t with u=t+1. This gives the claimed
convolution using h_{2(t+1)} in place of
h_{t+1} in J.

By the half-light condition and D≤e H₁D,

    ‖D‖₂/√2 ≤ ‖D‖₂/3 + 128 e ‖Q‖₂,
    ‖D‖₂ ≤ 2^11 ‖Q‖₂.                                      (4)

The averaging loses only a fixed factor even
if the light is spread over many heights.

### How much reaches the small disk?

Consider one cell with t=k+1. At a point x
with r≤1/2 and |z−j−1/2|≤√t/2, every y in
this cell satisfies

    |x−y|² ≤ (t+1/2)²+t ≤ t²+9t/4.

In (3) integrate over times u between t/2
and t/2+√t/2. We have u≤t and

    u+|x−y|²/(4u) ≤ t+(u−t/2)²/u+9t/(16u) < t+2.

Using 4π<16 and p≤11 gives

    G(x−y) ≥ 2⁻²³ t^(−n/2) exp(−t−2).

Let V_n be the volume of the unit n-ball.
For n=8,10 we have V_n≥1. Indeed slicing
off two coordinates gives V_n=2π V_{n−2}/n
starting at V₂=π, so use π>3. The cell has
volume V_n[t^n−(t−1)^n]≥t^(n−1). Therefore
the square of the integral of q in this cell
is at least t^(n−1) times the integral of
Q² there.

Square (3) retaining each cell's own square
and discarding the nonnegative cross terms.
For our cell integrate in x over r≤1/2 and
the indicated height interval of length √t.
The horizontal volume is at least 2⁻¹⁰.
Thus the contribution is at least

    2⁻⁵⁶ exp(−2t−4) t^(−1/2) ∫_{cell} Q².

The height interval supplies the square root.
Summing and using t≤X+33 and (4), the fraction
of all light in r≤1/2 is at least

    P₀ = 2⁻⁷⁸ exp(−2X−70) / √(X+33)
       ≥ 2⁻⁷⁹ exp(−70) / F(X).                              (5)

### A guarantee at high accuracy

Count photons in the two centered disks with
radii 1/2 and 1. As in 367 the ratio decides
correctly if both counts are within 10% of
their respective means. For T photons the
count Y in either disk has a binomial law
with mean a≥T P₀. Independence gives

    E exp(t(Y−a)) ≤ exp(a(exp(t)−1−t)) ≤ exp(a t²)

for |t|≤1/20. Use 1+x≤exp(x) on the single
photon factor, then bound the exponential
series from the second term by a geometric
series in |t|. Take t=±1/20. Markov's
inequality bounds either tail beyond 10%
by exp(−a/400). Adding the four tails gives

    T(X,ε) ≤ ⌈400 log(4/ε)/P₀⌉.                            (6)

For ε≤1/4 use log(4/ε)≤2 log(1/ε) in (6)
and absorb the possible extra photon using
800·2^79+1<2^89. This proves the upper side
of (1).

## A pair that hides its turns

The examples of 367 used the same height
profile at every radius. Here the light is
concentrated near a ring in both radius and
height. In our scaled lengths put

    b=12,      L=X−5,      U=√(b²+r²),
    d=√(b²+(U−L)²+z²),      g(d)=exp(−d)/√d.

The letter g in these calculations denotes
this function only. In the wave equation the
coupling stays K+2 as in 367. Set s=r²/b²
and use

    f(s)=exp(−2s/(1−s))  for 0≤s<1,    zero for s≥1,
    c_m(r)=exp(−(m/2) ∫_s^1 f(t) dt/t)   for r>0.

Then c_m=1 outside r=b, with r c_m′/c_m=m f.
The cutoff f is smooth through one, as in
367. Near zero the integral of (f(t)−1)/t
is smooth in s. Thus c_m is r^m times a
smooth positive function of r² up to the
axis, where we set c_m(0)=0.

For m=3 and 4 take amplitudes

    A_m=C_m c_m U^(−1/2) g(d),     0<C_m≤1/8.

Use azimuthal factor exp(imφ) and frequency
3/4. The Cartesian fields are smooth, bounded
in magnitude by 1/8 and positive in magnitude
off the axis. They have finite mass and
gradient integrals by the core behavior and
exponential decay in d. We may decrease one
constant to equalize total light.

### The coefficient bound even in the far tails

In scaled lengths we need

    −1≤G_m≤1,       G_m=(∂rr+∂r/r−m²/r²+∂zz) A_m / A_m,    (7)

where the operator acts on A_m before division.
The quotient extends continuously to r=0 by
the radial power just proved. In original
lengths the coefficient in the wave equation
is −K G_m. As in [367](../367-extent/PLAN.md#check-the-global-bound-all-the-way-to-the-axis)
the prescribed background brightness

    1+[(3/4)²−1−16 A_m²+K G_m]/(K+2)

is then positive, bounded and continuous.
We impose the equation only on the rotating
field.

Write

    w=(U−L)/d,     P=1+1/(2d),     V=1+2/d+5/(4d²),
    a=b/d,     t=bw/U,     Y=b/U²,     Z=m f/b.

In treating g as a function of U,z we have

    g_U/g=−Pw,     g_UU/g=Vw²−P/d,
    (g_UU+g_zz)/g=1+1/(4d²)−Va².

Indeed g′/g=−P and g″/g−g′/(dg)=V with
derivatives in d. In changing the radial
variable to U, U′=r/U and U″=b²/U³. Including
the cross term with U^(−1/2), the radial
part acting on g becomes

    (1−b²/U²) g_UU + (2b²/U³) g_U.

The radial Laplacian of U^(−1/2) divided by
itself is 1/(4U²)−5Y²/4. The logarithmic
derivative of c_m gives the other radial
and angular terms. Collecting gives exactly

    G_m = 1+1/(4d²)−V(a²+t²)+P a Y−2P t(Y+Z)
          +1/(4U²)−5Y²/4−m f/U²
          +2m f_s/b²−m²(1−f²)/r²,                         (8)

where f_s is differentiation in s. In
particular the last term is bounded at zero.

For the **upper** bound the deficit from the
two negative squares can be arbitrarily small.
Use V≥P²≥1 and b≥1 to keep the errors at
the same scales. Completing squares gives

    a²/(4b²)−V a²+P a Y ≤ Y²/2,
    −V t²−2P t(Y+Z) ≤ (Y+Z)².

For the first use P a Y≤(P²a²+Y²)/2. Since
Y²≤1/U² and f_s≤0, the result is

    G_m ≤ 1+(1/2+m f)/U² + Z² − m²(1−f²)/r².

For 0<s<1 we have (1−f²)/s≥4 f² by
exp(4s/(1−s))≥1+4s. Hence

    m²(1−f²)/r² = m²(1−f²)(1+1/s)/U²
                  ≥ m²(1+3 f²)/U² ≥ m²/U²+Z².

The last comparison uses U²≤2b². Outside
the core f=Z=0 and m²/r²≥m²/U². Thus
G_m≤1 everywhere since m²>1/2+m.

For the **lower** bound use a²+t²≤1 since
w²≤1−a². Also 1/(4U²)−5Y²/4≥−1/U².
In the core we have U<L and t<0, so the
mixed term −2P t(Y+Z) is nonnegative.
For y=1/(1−s)≥1,

    |f_s|=2y² exp(−2(y−1))≤2,     1−f²≤4s.

The first bound follows from exp(y−1)≥y,
the second by integration. Thus in the core

    G_m ≥ −2/b−(5/4+1+m+4m+4m²)/b² > −1.

Outside, the mixed term is at least −2P/b.
Using P≤1+1/(2b) and r≥b gives

    G_m ≥ −4/b−(5/4+1+1+m²)/b² > −1.

This proves (7) including arbitrarily large
heights and radii.

### How often can the two clouds differ?

In the physical image the radial measure
r dr=U dU cancels the factor 1/U. After
removing common constants the mass is

    c_m² exp(−2d) dU dz / d,      U≥b.

Put R²=(U−L)²+z². The disk R≤b is entirely
outside the core r≤b since X≥64. There c_m=1.
Integrating in polar coordinates and changing
variables from R to d gives its mass

    π [exp(−2b)−exp(−2√2 b)] > (π/2) exp(−2b).

At r>X we have U>X and R>5. Dropping the
restriction on U and using c_m≤1, the mass
there is at most π exp(−26), since
√(b²+5²)=13. The ratio to the preceding
lower bound is 2 exp(−2)<1/2. Both waves
meet the size restriction.

In the core 12≤U≤12√2<18, so d≥√(A²+z²)
with A=X−23>0. The height integral is at most

    ∫_ℝ exp(−2√(A²+z²)) dz /√(A²+z²)
      = ∫_ℝ exp(−2A cosh t) dt ≤ exp(−2A) √(π/A).

Use z=A sinh t and cosh t≥1+t²/2. The width
in U is below six. Divide by the mass bound
on the disk and use π>3. The core fraction
in either cloud is at most

    p₀ = 12 exp(70−2X) / √(3(X−23))
       ≤ 12 exp(70) / F(X) < 1/2.                           (9)

Everywhere outside the core the two densities
are proportional. As in 367, conditional on
all T photons missing the core, the two laws
agree even for the full three-dimensional
observations. The conditional error probabilities
of any rule sum to one. Since this event has
probability at least (1−p₀)^T under each law,
accuracy 1−ε requires (1−p₀)^T≤2ε. Using
−log(1−p₀)≤2p₀ gives

    T(X,ε) ≥ log(1/(2ε))/(2p₀).                            (10)

For ε≤1/4 the numerator is at least half
log(1/ε). Thus the lower side of (1) follows
from 48<64. For any fixed ε between 1/4
and 1/2 the numerator remains positive
and (6) still applies. This proves the
fixed-accuracy statement as well.

## Checks and challenges before scoring

Use standard Python integers and fractions
only. No pilots or input tables. Check every
field, order and both row counts independently.
Keep missed forecasts. Any disagreement or
unresolved comparison leaves the affected
claim open. The integral bounds, regularity,
cell averaging and statistical proof also
require proof review.

### Algebra and margins

Verify the constants through (10) for n=8,10
and m=3,4 including the tail and kernel bounds,
volume and height factors, powers of two,
two-counter estimate, square completions in
(8), both lower margins, positivity of the
background and ring and core mass comparisons.
Use 3<π<4 and 2<exp(1)<3. For the fixed
increment in (2) require 68>98 log 2.

Check (8) symbolically after using the displayed
g derivatives. For the radial calculation put
R=1/U, l=1/d and T=r²/U²=1−b² R², so

    U′²=T,     U″=b² R³,        U′/r=R.

Use the product rule on c_m, U^(−1/2) and g.
To avoid a denominator common to both sides,
drop the identical angular term −m²(1−f²)/r².
Treat R,l,w,f,f_s as independent variables,
with b and m fixed. The result on each side
is a polynomial of degree at most four per
variable. For example the coefficient of
g_U/g in the product expansion is
U″+U′/r−U′²/U+2m f U′/r. Compare coefficients
in the driver. In the checker use exact values
at five distinct integer points for each
independent variable, in all combinations.
Verify V−P²=l+l² and the expressions for
g″/g and the two-variable Laplacian in d.

### Fraction and range bounds

Take X=2^j for j=6,…,24 in order. Use the
actual first expressions for P₀ and p₀ in
(5) and (9). Put

    a=−log P₀,       b₁=−log p₀,
    u=log((X+33)/X)/2,       v=log(X/(X−23))/2.

Here u,v are the magnitudes of the remaining
corrections in a,b₁ after subtracting 2X,
(log X)/2 and their respective constant terms.
For s≥0 let

    R(s)=2s+log(1+s/X)/2−95 log 2−140.

Find the smallest positive integer s with
R(s)>log 2. This tests the doubling guarantee
from (2), which can be conservative. Require
strict checks at this integer and the preceding
one. Test in increasing order in the driver.
The checker uses bisection and monotonicity.

In `cores.csv` store j,X,a,b₁,u,v,s,R(104)
in order, 19 rows. Require b₁>log 2, a>b₁
and the simplified bounds in (5) and (9).
Predict u and v both decrease strictly and
each first drops below .01 at j=11. Predict
u<v at j=6 and u>v at every later j. Predict
s=104 throughout and R(104) strictly between
log 8 and log 16.

### Accuracy and photon budgets

Within each j use 1/ε=r in order

    4, 100, 128, 2^64, 2^1024.

Compute the logarithms from (6) before its
ceiling and from (10),

    U=a+log(400 log(4r)),      V=b₁+log(log(r/2)/2).

Save the exponents c=⌈U/log 2⌉, f=⌊V/log 2⌋.
Require strict separation at the adjacent
multiples of log 2 so 2^f<T(X,ε)≤2^c.
These are bounds on the necessary and sufficient
budgets. We do not calculate the exact minimum.

In `budgets.csv` store j,r,U,V,c,f,c−f.
Require 95 rows and 0<f<c. Predict c−f lies
between 293 and 297 inclusive throughout.
Predict increasing r from 4 to 2^1024 reduces
this gap by exactly two at every j. For
any fixed r predict that the largest gap
minus the smallest is at most two.

At r=100 and j≥10 also compare with 367.
Its old upper logarithm before the ceiling
was at least

    2X+4+log 20000+21 log X,

by expanding its rational factor and dropping
11 log(1+2/X). Its old lower logarithm was
at most 2X−1276 by Z<X and β>127 there.
Predict that U falls below this conservative
old upper estimate by more than 30 log 2
and V exceeds the conservative old lower
estimate by more than 1,700 log 2 throughout.

### Numerical conventions

Store integer inputs, exponents, their
difference and s as integers. Round all
other fields down in billionths. Test the
forecasts on the unrounded quantities. Use
rational enclosures with at least 160 fractional
bits, rounding bounds outward and tightening
them at uncertain decisions. For nested logs
use the monotonicity of the outer log on the
guarded positive endpoints.

Use the two log series of [367](../367-extent/PLAN.md#challenges-before-scoring)
with their respective tail bounds and power
of two reduction. The driver uses the odd
series and combines rational factors before
taking logs, for instance

    a = 2X+70 + log(2^156 (X+33))/2,
    b₁ = 2X−70 + log(3(X−23)/144)/2.

The checker uses the series in 1−1/x and
takes logs separately, using differences
for ratios. For the largest r the integer
itself has only 309 decimal digits. The
photon budgets are represented exclusively
by logarithms and exponents.
