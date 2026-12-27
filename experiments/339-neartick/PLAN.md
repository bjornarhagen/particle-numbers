# 339 · How much more does a change cost near a tick?

At every late tick the two arrivals of a launch pulse
cancel. Just before or after the tick they use two
nearby values of the same pulse. What is the least
energy needed for the clock to show a different count?

[330](../330-energy/) gave two lower bounds. One charges
for making a tall pulse with a small total allowance.
The other charges for crossing between two heights
over a short distance. We test whether it suffices to
pay the larger bill. The hard case is when the two
costs are comparable.

## Predictions

On the ring of length L=8π use

    u_tt+u_t/2 = u_xx+(1−|u|²)u,
    u(0)=1,    u_t(0,x)=i[2 sin(x/4)+sin(x/2)+P_x(x)].

Keep the launch coefficients through any fixed finite
index d≥2. Take smooth real periodic P with
mean |P|³ ≤ δ³, 0<δ≤2⁻⁴². By orthogonality the
extra initial energy in the units of 330 is

    B = (1/2) ∫ |P_x|² dx.

Fix a sufficiently late tick T₀ in 4πℤ. Take T→T₀
from either side, always T≠T₀. Let δ→0 **at any
rate**. Write U for the solution with P=0. At its
upper real-part zero p=p(T) near 2π put

    b = Im U(T,p),     A = exp(T/4)b,     ℓ = L δ³/A³,
    Δ = dist(2T,Lℤ) = 2|T−T₀|,            z = Δ/ℓ.

The length ℓ is the width that a pulse of constant
magnitude A would need to use the whole allowance.
The two arrivals are z such widths apart.

1. **One cost curve.** For a zero at time T and for
   a defined winding different from −1 at time T,
   take separate infima of B. Predict each divided by

       (A²/ℓ) F(z)

   tends to one, with F below. This includes z→0
   and z→∞. At T=T₀ neither event is possible by
   [293](../293-forecast/).
2. **Size of the shortfall.** In units of A²/ℓ the two
   simple lower bounds to leading order are 32/25 and
   2/z. These agree when z=2/(32/25)=**25/16**. Predict
   F strictly exceeds their maximum at every finite
   positive z. Its ratio to that maximum should peak
   exactly at 25/16. Guess the true cost there exceeds
   the larger estimate by 35% to 45%.
3. **Direction.** For some η>0, at all sufficiently
   small δ and all sufficiently close off-tick T, any
   changed winding with B≤(1+η)(A²/ℓ) F(z) must be
   **0** for T₀ in 8πℤ, **−2** for the other ticks.

The first two statements use the actual A at T.
For the simple bounds we insert the necessary arrival
height for small δ in place of the conservative height
in (2) of 330. We make no uniform claim as T₀ or d
grows. No pilot runs or new trajectory data.

## Necessary displacement and direction

Use the two windows around ±p and the correction count
of [330](../330-energy/PLAN.md#what-the-two-arrivals-must-do).
Call a point a candidate if Re u vanishes and either
Im u≤0 above or Im u≥0 below. Every event needs a
candidate. If all candidates are transverse and the
winding is defined, each adds the sign of Re u_x above
or its negative below to the original −1.

We will use two consequences of [306](../306-pair/).
The estimates there are uniform on a compact time
neighborhood of T₀. Indeed the cone integrals and
counts of full periods on paths can use the largest
time there. The smooth original wave and the integrals
defining L and Q vary continuously. The two original
crossings stay simple by [326](../326-uniform/).

* The real part changes by O(δ), so every candidate
  approaches the corresponding original crossing.
  For the imaginary part the change is

      exp(−T/4)[P(x+T)−P(x−T)]/2 + O(δ).

  Thus at any candidate the two P values differ by
  at least 2A(1−o(1)). The first minus the second is
  negative above and positive below.
* Throughout the upper window, wherever
  |P(x+T)−P(x−T)| ≥ A, the real slope is positive
  near ticks in 8πℤ and negative near the other ticks.
  In the lower window the signs reverse. Indeed the
  two Q values above have the same strict sign at
  the tick with magnitude at least a constant times
  exp(T₀/4), as in 330. Shrink the windows and time
  neighborhood to retain this. The sum of squared
  incoming displacements in (1) of 306 is at least
  b²/8 there under this difference condition. It
  controls the bounded original slope, the linear
  terms with coefficients O(T₀) and the error bounded
  by O(δ) times one plus the sum of squares, since
  each Q grows in magnitude at least exponentially.
  Take T₀ sufficiently late, then δ small depending on
  T₀. This sign test permits unbounded peaks.

## A lower bound using both arcs

Write f(s)=P(y+ℓs)/A on a circle of length L/ℓ,
for any origin y. Then

    ∫ |f|³ ds ≤ 1,     W = Bℓ/A² = (1/2) ∫ |f′|² ds.

At a candidate the short arc between the two arguments
has length z. Write 2h for the absolute difference
of f at its ends. Then h≥1−o(1). By the variation
inequality (1) of 330 and by Cauchy–Schwarz on this
arc we have respectively

    W ≥ (32/25) h⁵,        W ≥ 2h²/z.

Using both arcs for the latter multiplies its right
side by 1/(1−Δ/L), which tends to one.

Now take c>0 and r≥0. On the short arc use

    f′²/2 ≥ |f′| √(c²|f|³+r) − (c²|f|³+r)/2.

On the complement use the same bound with r set to
zero. Each positive integral bounds the absolute change
of a primitive in f with the indicated square root
as derivative. That change is smallest for endpoints
−h,h in either order. The derivative is even and
strictly increasing with distance from zero. Therefore

    W ≥ 4c h^(5/2)/5 + 2 ∫₀ʰ √(c²s³+r) ds − c²/2 − zr/2.     (1)

Define F(z) as the supremum of this right side with
h=1. The next step finds its optimizer.

## A bridge between the two heights

On the line prescribe f(0)=1 and f(z)=−1. For (1)
to hold here assume f tends to zero at both ends.
The two tails take the place of the complement.
Try a decreasing bridge from 1 to −1 with speed

    √(c²|f|³+r),       r=c²t²,       t>0.

On the left keep f positive, on the right negative.
Let its magnitude decay with speed c|f|^(3/2) away
from the bridge. At distance s≥0 from the nearest
end the magnitude is (1+cs/2)⁻². The complete profile
then attains equality in (1) if its cube integral
is one. To obtain this put

    J₀(t) = ∫₀¹ 1/√(s³+t²) ds,    J₃(t) = ∫₀¹ s³/√(s³+t²) ds,
    c = 4/5 + 2J₃,                z = 2J₀/c.

Indeed the cube integrals on the tails and the bridge
are respectively 4/(5c) and 2J₃/c. The bridge length
follows by integrating its reciprocal speed from −1 to 1.

The formula gives every z>0 exactly once. As t grows,
J₀ decreases continuously from infinity to zero and

    1/z = 2/(5J₀) + J₃/J₀

strictly increases. The second term is the mean of s³
under density proportional to 1/√(s³+t²). Moving to
a larger t multiplies this density by an increasing
function. Such a tilt increases the mean, since
two increasing functions have nonnegative covariance
by averaging the product of their differences on two
independent draws. Also J₃→2/5 as t decreases to zero
by domination by s^(3/2). Thus z ranges from infinity
to zero, with continuous inverse.

The resulting integral of f′² is c²+zr. Since the
profile attains its own lower bound and obeys all
competing bounds (1) on the line, we have

    F(z) = (c²+zr)/2.                                        (2)

The maximizing slope in (1) is −r/2. Evaluate (1)
at a nearby z with these same parameters, then reverse
the two points. The difference quotient of F is between
the two slopes, which vary continuously. Hence

    F′(z) = −r/2,         (z F(z))′ = c²/2.

As z→∞ we have c→8/5 and z²r=4t²J₀²<4, so F→32/25.
As z→0 we have c→4/5, tJ₀=1+O(t⁻²) by bounding the
integrand between t/√(t²+1) and 1, and zt→5/2.
This gives F=2/z+8/25+O(z) since J₃=O(1/t).
This last expansion concerns F alone. We claim only
a leading ratio for the wave.

Thus F strictly decreases and zF strictly increases.
In particular F exceeds both simple estimates, and
the ratio to their maximum rises up to z=25/16 and
falls thereafter. Also F−2/z strictly increases since
z²r<4. This gives the extra elementary bounds

    max(32/25, 2/z + 8/25) < F(z) < 32/25 + 2/z.

To apply this to arbitrary off-tick sequences pass
to subsequences with z tending to a limit in [0,∞].
For a finite positive limit use its optimizing c,r
in (1), using h≥1−o(1). At either extreme use the
appropriate simple bound. In all cases the lower
limit of W/F(z) is at least one.

## Near the lowest cost there can be only one candidate

Suppose otherwise along a sequence with W/F(z)≤1+o(1).
Pass to a subsequence as before. We show that between
two candidates the arrivals would remain sufficiently
different to keep the real slope strict. This contradicts
Rolle's theorem.

### If z stays away from zero

Write g(v)=sign(v)|v|^(5/2). Then

    TV(g(f)) → 4

where TV means total variation around the ring. In
fact for a finite positive limiting z use (1) with
the limiting optimizer. If z→∞ use c=8/5, r=0.
In both cases all inequalities must reach equality up
to o(1), since their final lower bound at h=1 tends
to the limiting cost. Thus h→1 and the endpoints
of every candidate arc tend to ±1 in the required
order. The minimizing centered endpoints are unique
and shifting them without bound would make even the
complement estimate diverge.

On each arc the excess of weighted variation over
the absolute endpoint change also tends to zero.
This controls the corresponding excess for g, because
each weight is at least (2c/5)g′. Indeed the excess
counts twice the weighted travel against the net
direction. Thus the total variation tends to four.

Two candidates in opposite windows would give two
short arcs of physical length Δ→0, separated by a
positive distance on either side. Each short arc
costs at least 2−o(1) variation. Each gap contains
a point with f tending to zero by the cube bound,
so it too costs at least 2−o(1). This is impossible.

In the same window the two candidate arcs are translates
with the **same** ordered endpoint signs. Disjoint arcs
would require alternating signs and variation at least
8−o(1). They cannot just touch since the common endpoint
would have opposite signs. With overlap the four signs
are grouped in two pairs. The two intervals joining
opposite signs already use 4−o(1) variation. Thus on
the short intervals joining equal signs the f values
stay uniformly close to their endpoints. Between the
two candidates this gives |P(x+T)−P(x−T)|/A→2 uniformly.
The slope test applies.

### If z tends to zero

On one short arc I, oriented in increasing coordinate,
the integral of f′ has magnitude ≥2−o(1). The entire
ring has ∫ f′²≤(4+o(1))/z by the cost limit. Expanding
a square with σ the sign of that first integral gives

    ∫ |f′−(2σ/z)1_I|² = o(1/z).

Hence on **every** arc of length z the integral of f′
differs from 2σ times its fractional overlap with I
by o(1), uniformly by Cauchy–Schwarz. A second candidate
requires overlap fraction tending to one, so its
position is o(Δ) from the first. Throughout the interval
between them the overlap fraction also tends to one.
The same slope test applies, even though f need never
have bounded peak in this argument.

Together the contradictions give η>0 such that at
most one candidate is possible for all launches under
the stated cost cap, with δ and |T−T₀| sufficiently
small and positive. Otherwise choose counterexamples
with η,δ,|T−T₀| all tending to zero. The correction
count proves prediction 3.

## Realizing the bound on the ring

Work again along sequences with z tending to a limit.
Fix a small γ>0 and aim for values a=1+γ and −a at
the two arrivals. The excess lets us keep strict
signs even after smoothing. In the scaled coordinate
put the positive height at 0 and the negative at z.
Use the following profiles, leaving some slack in the
cube integral.

* For z tending to a finite positive z₀ take the line
  optimizer above with length Z=z₀a³/M, for M<1 close
  to one. Call it f_Z. Use a f_Z(sa³/M) as a function
  of s. The two values are ±a at 0,z₀, its cube integral
  is M and its cost is (a⁵/M) F(Z). Replacing z₀ by z
  when sampling this fixed profile costs o(1) in height.
* For z→∞ use two separate copies of
  a(1+λ|s|)⁻² with λ=4a³/(5M), centered at 0 and z
  with opposite signs. Cut off the tails before
  placement, so the copies are eventually disjoint.
  Before cutoff their separate cube integrals sum to
  M and their costs sum to 32a⁵/(25M) as in 330.
* For z→0 join the two heights by a straight segment,
  with straight tails to zero over length one on each
  side. Its cube integral is a³(1/2+z/4), less than
  one for small γ and small z. Its cost is
  2a²/z+a².

Use smooth compact approximations. In the first two
cases first multiply the tails by a smooth cutoff
at a large distance, decreasing to zero over the
next equal distance. Their inverse-square decay and
inverse-cube derivative decay make the errors in both
integrals tend to zero. Then average translates over
a sufficiently short interval using a smooth nonnegative
kernel of mass one. This does not increase either
integral by convexity. It changes values uniformly
as little as desired by continuity. In the last case
take the smoothing distance o(z), using the bound 2a/z
on the slope. In all cases ensure errors at the two
sample points below γ/4 each for small δ. The cube
integral stays strictly below one with fixed slack.
The limiting upper ratios of these costs to F(z)
can be made arbitrarily close to one by taking γ
small, M close to one and cutoff errors small.

For a trial upper crossing y put the scaled coordinate
zero at y−T and z at y+T, reversing orientation when
needed. Form P from this smooth profile times A and
periodize. Its physical support fits on a shrinking
arc of length Δ+O(ℓ), and its integral of |P| is O(ℓ)
even for z→∞ because the two copies have separate
fixed widths in scaled coordinates. Subtract the Fourier
projection through d, including the mean. The subtracted
part has sup norm O(ℓ)=o(δ). Thus the cube ceiling
holds by the triangle inequality, and the projection
can only reduce the derivative cost. We may multiply
this entire perturbation by any scale between 0 and 1.

For all trial y in a small closed interval around
p(T), at full scale Im u(T,y) is strictly negative.
Indeed the free height change is at most −b(1+3γ/4)
and we can keep |Im U(T,y)−b| below bγ/2. At zero
scale the sign is positive. At the interval ends
Re u(T,y) has opposite signs uniformly in scale for
small δ. These are continuous functions of y and
scale for each smooth family. The rectangle argument
of 293 gives a zero at some pair of settings.

For a changed winding keep full scale and vary y
until Re u(T,y)=0. Then y is a candidate with strictly
negative height. Take the cost ratio sufficiently
close to one to use the one-candidate result. There
can be no zero anywhere and the correction has the
required sign. This proves the upper limits on both
infima for every subsequential regime, giving the
claimed joint limit.

## Checks before scoring

Use standard Python with exact integers and fractions
in `neartick.py` and independently in `check.py`.
No input tables. The computations test the cost curve
and its maximum relative to the larger simple estimate.
They do not follow the damped wave.

### Two independent integrals

Compute J₀,J₃ for rational t≥1/2 by binomial expansion
of (1+v)^(−1/2) with coefficients
(−1)^k binom(2k,k)/4^k. Their magnitudes are at most
one. Use the following centers and absolute tails for
the sums before dividing by the square root of the
center.

* Driver center t²+1/2, v=(2s³−1)/(2t²+1). Through
  degree 160, bound the remaining sum by
  3(2/3)^161. Use m_k=∫₀¹(2s³−1)^k ds. Integrating
  the derivative of s(2s³−1)^k gives m₀=1 and
  m_k=(1−3k m_{k−1})/(1+3k). For J₃ replace m_k
  by (m_k+m_{k+1})/2.
* Checker center t²+1, v=−(1−s³)/(t²+1). Through
  degree 256, bound the remaining sum by 5(4/5)^257.
  Use b_k=∫₀¹(1−s³)^k ds. The corresponding derivative
  gives b₀=1 and b_k=3k b_{k−1}/(1+3k). For J₃
  use b_k−b_{k+1}=b_k/(3k+4).

Allow outward rounding of intervals on a binary grid
with at least 112 fractional bits, including square
roots by integer squaring. Require widths below 10⁻¹⁵
for J₀,J₃ and verify by interval overlap

    √(1+t²) = (5/2)J₃ + t²J₀,

from integrating the derivative of s√(s³+t²).
Compute F from (2) and independently from (1) at the
maximizers, using J₃+t²J₀ for ∫₀¹ √(s³+t²) ds.
Require overlap and widths below 10⁻¹² for both
answers. Resolve each rounding to nearest millionth,
with exact halves rounded up.

### Trace the bridge

In `bridges.csv` use

    t = 1/2, 5/8, 3/4, 7/8, 1, 9/8, 5/4, 3/2, 2, 4, 8, 16, 32, 64.

Save exact t, then in millionths c, z, F, F−2/z,
F/(32/25), F/(2/z) and the smaller of the two ratios.
Check both elementary bounds on F, z²r<4, 4/5<c<8/5
and that the tail and bridge cube integrals sum to
one by interval overlap. With t increasing require z,
c, zF and F−2/z to decrease strictly, r and F to
increase strictly. Require every adjacent secant of
F versus z to have slope strictly between the two
endpoint derivatives. Indeed r increases strictly in
t because tJ₃ increases. At t=64 predict F−2/z lies
between .32 and .33. Predict the largest ratio to
the stronger simple estimate on this grid occurs at
t=1 or 7/8, and is strictly below the true maximum.

### Find the largest shortfall

In `crossover.csv` find two adjacent multiples of
2⁻⁴⁰ in [1/2,2] whose z values straddle 25/16 strictly.
Use bisection in the driver and independently verify
both endpoints in the checker. At t=1/2 Jensen's
inequality gives J₀≥√2 and c<8/5, hence z>25/16.
At t=2 use J₀≤1/2 and c>4/5 to get z<25/16.

Save both integer numerators, then the critical t,
F(25/16) and its ratio to 32/25 in millionths. Bound
F by its two endpoint values using monotonicity.
Require a unique rounding for all three fields.
Predict 7/8<t<1 and the excess range above. Compare
to every grid row before rounding.

Report every miss separately. Unresolved intervals or
disagreement leave the corresponding tests open.
The nonlinear claims, particularly the cost gap to
other windings at arbitrarily small arrival separations,
require the analytic arguments above.
