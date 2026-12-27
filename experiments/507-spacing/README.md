# 507 · The spacing also measures the ripple

**Two cameras 60° apart recover the starting
count.** At half the allowed brightness error
44° suffices. With exact heights 27° suffices.
These guarantees apply from ten million turns
upward. They are sufficient separations. They
do not locate the sharp boundary.

Keep the two heights per camera and the golden
marker from [500](../500-placement/). That study
used the spacing between peaks to narrow the
count to two choices. We use it a second time.

To hide an extra turn, a ripple must shift the
**phase** by enough at both sites. It must also
change the **spacing** enough. These two changes
come from the same smooth function. At sufficiently
separated sites the ripple cannot do both.

## A reader using four heights

Use [500's calculation of d and f](../500-placement/PLAN.md#two-estimates-from-two-heights)
at each site, including the same rules for
selecting the heights. Keep 500's candidates
from the spacing at the first site. Use the
aligned mean g of the two f estimates and
compute s̄, the mean of the two values π/(2d).
Use exact arithmetic. The sites have fixed
positions, with known angular separation on
the shorter arc. Above 75° use 500 directly.

For the remaining angles use these groups
from [the interval table](controls.csv).
Its original count floors appear below.
The [sharper estimate](#a-sharper-estimate-after-the-tests)
allows all three groups from n≥10⁷.

| Error in raw brightness | Group in degrees | d₀ |
| --- | ---: | ---: |
| ≤.1/n² | 60 | .107 |
| ≤.05/n² | 44 | .153 |
| Exact | 27 | .199 |

1. Multiply the separation in degrees by π/144
   to get the physical **half**-separation h.
   In the chosen group find a row where h lies
   between left and right divided by 1000.
2. Interpolate lambda_left and lambda_right
   linearly on that interval. Divide the result
   by 10⁹ to obtain λ. At a shared boundary
   either row works.
3. For each candidate n compute r=π(g−nα)
   reduced to [−π/2,π/2), with α=(3−√5)/2.
   Keep it exactly when both tests hold.

       |r| ≤ .751
       |r+λ(s̄−n/R)| < .59998+.2λ,      R=5/2.

For example at 60° use the row with interval
[1.308,1.347] and λ endpoints 1.462400980
and 1.019395313. A phase residual and spacing
residual of opposite signs can compensate each
other. Same-sign shifts toward the wrong answer
are limited by the [joint bound](PLAN.md).

Indeed (3) in the plan gives
B(h)+.35/k < .59998+λd₀. The slope error
is below .2−d₀. Thus the true count passes.
At two adjacent candidates passing the first
test, the expressions inside the second absolute
value differ by πα+.4λ, more than twice the
allowed radius. Only one can pass.

## What the checks establish

The original [proof and predictions](PLAN.md)
use the peak estimates of 495 unchanged.

| Minimum n | Error times n² | Predicted sufficient | Certified sufficient |
| ---: | ---: | ---: | ---: |
| 10⁷ | .1 | 65° | 64° |
| 10¹⁰ | .1 | 60° | 60° |
| 10¹⁰ | .05 | 50° | 44° |
| 10⁷ | 0 | 45° | 37° |
| 10¹⁰ | 0 | 35° | 27° |
| 10⁷ | .1, λ fixed at zero | — | 67° |

Both programs verify **39 intervals**, including
repeated intervals under different error budgets.
All predictions passed. The smallest slack in
(3) was .000435746. The last row is a control
for this search. Other phase-only arguments
may do better.

### How we found the weights

We explored an auxiliary linear program. In
the Taylor formula of the plan use q‴ as free
bounded values at 146 equally spaced midpoint
samples on [0,7.853982]. Eliminate q″(0)
and q(0) using the endpoint derivative and
zero-mean identities there. Bound q and its
first two derivatives at multiples of .25.
Maximize A with a lower limit on D, varying
that limit to find useful combinations of
phase and slope. A numerical simplex search
gave multipliers for the point constraints
and D. We retained 13 sets of weights, rounded
to billionths, in [the driver](spacing.py).
Only the exact checks of those witnesses enter
the proof. They cover unsampled positions and
include the error in replacing the constants.

For example, 3.14159265<π<3.14159266
gives |S−7.853982|<.0000005. Using
|q″|≤17/64 and q′(S)=0, this puts
|q′(7.853982)| below .00000025 as
required in the plan.

The driver bounds the absolute integral of
each cubic by integrating the nonnegative
Bernstein basis against absolute coefficients.
The checker expands the powers independently,
then bounds linear interpolation error using
the second derivative. Both split at every
knot and use subintervals no longer than .05.

In [tests.csv](tests.csv) and [controls.csv](controls.csv)
the columns e_milli and d_milli give e and d₀
in thousandths. Left and right are h in
thousandths. The λ values, upper bound on (3)
and remaining slack are in billionths, rounding
the upper bound up.

## A sharper estimate after the tests

The following deduction strengthens the count
floor using the same checked intervals. It is
separate from the replay. The largest avoidable
error in (1) comes from bounding the disturbance
over three units of time by its final bound
throughout that interval.

Return to [457's approximate field W](../457-nodes/PLAN.md#explicit-error-for-the-whole-ring)
and let v(t)=k³ supₓ |y−W|. For k≥4×10⁶ both
fields have magnitude at most 1.01 by the
coefficient table and [490](../490-ripples/PLAN.md#bound-the-smooth-part-of-the-moving-wave).
The force has Lipschitz bound L=2 up to .75,
then 17/16, by its radial and perpendicular
derivatives. Indeed 3×1.01²−17/16<2 and
3×1.01² exp(−.375)−17/16<17/16.

Keep the time dependence in the same integral
comparison as 457. With x₊=max(x,0) it gives

    v(t) ≤ g(t) + ∫₀ᵗ(t−s)L(s)v(s) ds,
    g(t)=13+64t+12(t−1)₊+32(t−1)₊².

Here the initial field costs 1, the initial
velocity costs 12 max(1,t) and the residual costs
64 times the integral of max(1,s). Positive
iteration bounds v by the solution V with
equality. This V begins at (V,V′)=(13,64).
On each piece solve V″=LV+g″ with an increase
of 12 in V′ at t=1. For step length t and
r=√L, advance U=V+g″/L and U′=V′ by

    U_new = U cosh(rt) + U′ sinh(rt)/r,
    U′_new = rU sinh(rt) + U′ cosh(rt).

At steps .75,.25,2 use respectively
(cosh,sinh) upper bounds (1.619,1.273),
(1.034,.262),(4,3.87), from the series through
degree 18 with tail at most 9×2.062¹⁹/19!
at arguments 1.061,.258,2.062. These give
(V,V′) below (79,128) at .75 and (115,167)
just after 1. At 3 the increasing V is below
1300, using 60<64/(17/16)<61.

Hence the picture in 457 has field remainder
at most 1301/k³. Both magnitudes are ≤1.01.
Squaring and including the omitted products
costs at most (2.02×1301+4+4/k)/k³.
In [495's peak and height estimates](../495-opposite/PLAN.md#the-peak-moves-a-little-from-the-phase-center)
keep the original localization and replace
81000 by 2633, then 81005 by 2638. Each
center time is below 3, so Aⱼ>.223.
The per-height allowance in (1) can now use
2740/k+e/(6.25×.223) in place of
81100/k+.721e. The slope error is therefore
below

    1.276[2740/k + e/(6.25×.223)] + 1.375/k.

At k≥4×10⁶ this is below .093, .047 and .001
for e=.1, .05 and 0 respectively. These give
the same d₀ values .107, .153 and .199 in
(3). The corresponding 60°, 44° and 27°
intervals all apply from ten million turns.
The phase allowance .35/k_min increases by
less than .000000088 when lowering the floor.
Both programs already used the larger allowance
in every row, leaving slack at least .000435746.

## Reproduction

Run with standard Python in this directory.

    python3 -B spacing.py
    python3 -B check.py --details

The first command regenerates both tables. The
second verifies the intervals, both integral
bounds and the original error margins. Omit
`--details` for the short report.
