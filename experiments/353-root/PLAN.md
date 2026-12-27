# 353 · One light for squares if we know a short block

[352](../352-powers/) used the whole range [N,2N).
Even several perfect comparisons in that model cannot
tell every square from its neighbors for all large N.
What if we know the short block of [331](../331-waits/)?

We predict that **one brightness comparison recognizes
every square**, and more generally every r-th power for
any specified integer r≥2. Use N≥256. The camera can
change its settings with the block. It uses just one
ordinary movie of the unknown wave and a reference
arrow. The wait is less than one cycle. We also predict
sharp scales of setting and measurement error.

The [proposal in 352](../352-powers/PLAN.md#why-exclude-the-short-block)
suggested matching four derivatives using four movies.
Allowing the radius to vary lets one movie match three
derivatives. The next term is small enough already.

## Settings

Split the integers from N through 2N−1 into B=⌊N^(1/4)⌋
blocks at the points N+⌊jN/B⌋, j=0,…,B. Let X be the
**inclusive** left endpoint of the given block. Let n
be the hidden count. Write

    β=1/r,       y=n/X,       g=β X^(β−1).

Here g is the slope of the root at X. The camera knows
r and X. It does not use n, its root or a list of powers
when choosing the settings. It does need to calibrate
using X^β. We do not charge for learning the block.

Use positive square roots and set

    a²=(1+β)/(2−β),                U=β(1−β)(1+a²)^(3/2)/a²,
    L=β+U/√(1+a²),                 C=1−L+U√(1+a²).

At position x in laps and after t scaled cycles the
angle in turns at radius R is

    n x − t νₙ(R),      νₙ(R)=2R(√(R²+n²)−R).

Choose

    R=aX,      x=L X^(β−1),      t=U X^(β−2)/(2a),
    reference angle = −X^β (C−Ua).

Angles may be reduced modulo one. Since a²≥1/2,
U/(2a)≤3^(3/2)/8<1. In particular 0<t<1.
Taking the difference from the reference gives

    Φ = X^β F(y),       F(y)=C+L y−U√(y²+a²).

Mix the unit arrow with the unit reference. Read
the squared length of their sum. **Call n a power**
exactly when

    2+2 cos(2πΦ) ≥ 2+2 cos(2π g/4).

Equivalently the distance ‖Φ‖ to the nearest integer
is at most g/4. This is one trigonometric sign as in
[350](../350-signs/). It takes a calibrated starting
direction and a known time unit.

## The square case in one identity

For r=2 we have a=1, L=C=1, U=1/√2. Put s=√y. Then

    Φ = √X [1+y−√((1+y²)/2)],
    Φ−√n = √X (s−1)^4 / [2(1+s²−s+√((1+s⁴)/2))].

Indeed twice the difference between the squares of
1+s²−s and √((1+s⁴)/2) is (s−1)^4. This is why even
a shift from the start by X^(3/4) counts gives an
error at most 1/(64√X) turns. In this case s−1 is
at most X^(−1/4)/2 and the denominator at least four.
The allowed angle error from a whole turn for a yes
answer is 1/(8√X).

## The proof for all exponents

Put E(y)=F(y)−y^β and λ=1/(1+a²)=(2−β)/3.
The choices of C,L give E(1)=E'(1)=0. The curvature is

    E''(y) = β(1−β) [ (y^(2λ))^(−3/2)
                         − (1−λ+λy²)^(−3/2) ].

This explains the radius. We made 1−λ+λy² and y^(2λ)
agree in value and first derivative at y=1. Thus E''
and E''' vanish there. Moreover for y≥1

    0 ≤ 1−λ+λy²−y^(2λ) ≤ λ(y−1)².

The first inequality is weighted arithmetic-geometric
mean. The second follows since 2λ≥1 and the power
y^(2λ) lies above its tangent at one. On [1,∞) the
absolute derivative of u^(−3/2) is at most 3/2, and
λ≤2/3. Therefore

    0 ≤ E''(y) ≤ β(y−1)²,      0 ≤ E(y) ≤ β(y−1)^4/12.

Each block has at most ⌈N/B⌉ integers. Since B≥4,

    n−X < N/B ≤ (5/4) X^(3/4).

It follows that

    0 ≤ Φ−n^β ≤ (625/3072) g < g/4.

At a power the true root is an integer. Otherwise
its distance from an integer is at least
(n+1)^β−n^β. Indeed the adjacent powers are at least
one count away and the root slope decreases. This gap
is at least β(2X)^(β−1)≥g/2 since n+1≤2N≤2X.
Thus every nonpower gives ‖Φ‖>g/4 as required.

## What has to be accurate?

Keep r fixed while increasing N. Let

    γ=(1−β)(2−β)(1+β)/36,     u=(n−X)/X^(3/4).

The normalized phase error has expansion

    (Φ−n^β)/g = γ u^4 + O_r(X^(−1/4)).

Indeed in the curvature formula the inner arguments
differ by 2λ(1−λ)(y−1)²+O((y−1)³). The exponent −3/2
and two integrations give the displayed coefficient.
Here 0≤u≤1+o(1) uniformly since N^(1/4)/B→1.
Hence the limiting upper bound on the normalized
error is γ, which is less than 1/4.

**A true power can reach this bound in the limit.**
Take n=k^r and

    N=X=n−⌊n^(3/4)−2√n⌋.

Then n−X is asymptotic to X^(3/4). Also
X^(3/4)≥n^(3/4)−√n, using
(1−n^(−1/4))^(3/4)≥1−n^(−1/4). Thus n lies inside
the first block of length ⌊N/B⌋ for large n. So u→1.

### Combined tolerances

Allow independent errors of either sign, bounded by
fixed nonnegative constants times the following scales.
Here independent means that every combination in the
box is allowed. We need no probabilistic error law.

| Quantity | Maximum absolute error |
| --- | ---: |
| Position in laps | p g/X |
| Time in scaled cycles | t₀ g/X² |
| Radius | b |
| Relative angle after mixing settings, in turns | w g |
| Final brightness, added before comparing | v g² |

The clock reports the scaled cycles at the actual
radius. The position and reference keep their nominal
settings when radius changes, apart from their own
errors. Count any net error in relative direction
before evaluating the brightness in the angular budget.
Keep the threshold exact.

Put

    S=√(1+a²),      T=2a(S−a),       D=U(S−a)²/(aβS),
    A=p+T t₀+D b+w.

The largest absolute change in Φ is (A+o(1))g,
uniformly in the block, and the positive endpoint can
be reached up to o(g). The position contribution follows
from n/X→1. For time, νₙ(R)/X²→T. For radius use

    dνₙ/dR = 2(√(R²+n²)−R)²/√(R²+n²).

Multiplying by t/g gives D+o(1) everywhere within the
allowed radius error. This follows by substitution,
since the perturbed R divided by X tends to a. Applying
the time error at the perturbed radius works too. Choose
positive position and angular shifts, negative time and
radius shifts to add the effects.

We predict a **sharp boundary to leading order**.
If

    (γ+A)² + v/(4π²) < 1/16,

the rule works for every allowed error at every count
for all sufficiently large N. With strict reverse
inequality some allowed errors cause a miss at arbitrarily
large N. We leave equality open.

Indeed a power has distance at most (γ+A+o(1))g from
an integer. A nonpower has distance at least
(1−γ−A−o(1))g, using n/X→1 in the root gap. Under the
strict displayed bound the latter is at least
(3/4−o(1))g. Brightness decreases with distance on
[0,1/2]. At a distance d=O(g) it is

    4−4π²d²+O(d^4).

These bounds give the required separation even after
the additive error, with the tighter condition on the
power side. For sharpness take the powers near the far
edge above. Push Φ in the positive direction by the
maximum amount and subtract v g² from the brightness.
Their distance from an integer is then (γ+A+o(1))g.
The strict reverse inequality gives a miss.

These are tolerances for this setting and threshold.
For example the radius can have a small fixed absolute
error while the allowable location error shrinks like
X^(β−2). We do not assume a different camera must meet
the same tolerances.

## Exact challenges before scoring

Use standard Python and integer bounds. No pilots
or input tables. The driver evaluates the movie, its
position, elapsed cycles, radius and reference separately.
Use outward dyadic bounds with at least 192 fractional
bits. The checker uses rational error bounds from integer
roots at a different precision, at least 160 bits, and
computes F directly, combining radicals before taking
square roots. For squares use the fourth-power identity
independently. Use different integer root searches
(for example Newton and bisection). For any change of
radius the checker can subtract the two movie rates
algebraically. All fractional table entries below are
integers in **billionths**, rounded to nearest, with
ties upward. Require both bounds to establish the same
rounding and every decision. Unresolved bounds and
disagreements leave the affected tests open.

### Every count in a range

Take r=2,3,4 and N=256,623,624,4094,4095,4096,65536.
Use every n from N through 2N−1 with its actual block
and the nominal settings. Determine membership separately
by generating integer powers in the driver and by
integer root tests in the checker.

In [ranges.csv](ranges.csv) save N,r,B, the number of
powers, how many of them were accepted and how many
nonpowers were accepted. Also save the largest
(Φ−n^β)/g, the least normalized decision margin and
the total counts tested. Use

    1/4−‖Φ‖/g   for powers,      ‖Φ‖/g−1/4   otherwise.

Compute the distance to the nearest integer with the
actual wrapped angle. Use, for instance, the fact that
changing the unwrapped angle by ε changes the distance
by at most |ε|.

At each N,r require perfect decisions and maximum
normalized error at most 625/3072. Also predict the
least normalized margin exceeds 1/6, a stricter test
than the general bound. Predict that the maximum
normalized error occurs in the first block, allowing
ties. At a fixed offset n−X the leading estimate
decreases with X. Later blocks can be longer by one
count, which could work against this prediction.
Use the actual bounds before rounding for all tests.

### Start and far edge of the first block

Take r=2,3,4 and j=8,12,16,20. Put n=2^(rj). Use
two choices of N, always with this same true power.

1. **Start** at N=X=n. Keep the nominal position,
   time and reference, but increase the radius by one.
   Compute the signed phase loss (Φ−Φ_perturbed)/g
   and the decision at the perturbed radius.
2. **Far edge** at N=X=n−n^(3/4)+2√n, an integer
   on this grid. Use all settings as intended. Compute
   (Φ−n^β)/g and the actual decision. Check that the
   count lies in the first block in both tests.

In [edges.csv](edges.csv) save r,j,n, the far-edge X,
the normalized start loss and its prediction D, then
the far-edge normalized error and its prediction γ.
Include the two decisions as 1 for power, 0 otherwise.
Require the far-edge decision correct throughout.

For the start test predict a correct answer for squares
but a missed power for cubes and fourth powers at each
j. Indeed D equals (√2−1)² for squares, below 1/4.
For cubes it is 3√5/20, above 1/4, and for fourth powers
it is also above 1/4 by substitution. Predict loss within
1% of D for every test and normalized error within 5%
of γ for each j≥16. Use the exact bounds before rounding.

Compare all fields and row counts (21 ranges and 12
edge tests). Keep all missed predictions. An error
in the controls would require resolving it before
interpreting the corresponding measurements. The
all-range statement rests on the inequalities above.
