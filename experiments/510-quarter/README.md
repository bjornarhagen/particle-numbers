# 510 · One camera and two peak heights

**A quarter-lap marker lets a single brightness
camera recover the entire starting count** for
[457's smooth ripples](../457-nodes/). It keeps
only the heights of two consecutive peaks. This
requires continuous observation from launch,
a known marker and high precision.

The [original proof](PLAN.md) covers all n≥10¹⁰
with no ceiling and a continuous measurement
error up to .1/n² in raw brightness. The
extension below lowers the sufficient count.

## What the camera sees

Set the mark at exp(−5π/8), about .1403669.
Skip the launch and use the [.04 and .10
gates](PLAN.md#predictions-and-rule) to identify
the returns. Keep the last peak at or above
the mark and the first below. No timestamp or
peak number enters the final calculation.

At 10,000,000,002 turns the camera watches
about five billion returns. The absolute error
allowance is about 10⁻²¹. The clock may change
speed as long as it preserves the order of
the observed events. These are idealized
measurement conditions.

The golden mark in [500](../500-placement/)
gave two possible counts for one camera on
some rippled waves. The new mark corresponds
to the time the wave takes to cover one
quarter of the ring. Here an extra turn
changes the predicted phase by **π/2**,
the largest possible separation when comparing
angles modulo π.

## Why spacing or phase alone can mislead

From the two heights calculate their corrected
spacing and the fraction of a return between
the last high peak and the mark. The spacing
narrows the count to at most two consecutive
integers. The fraction estimates the phase.

Two [examples](tests.csv) both started at
10,000,000,002. Here are the last three digits
of the estimated counts.

| Ripple and report | Round from spacing | Pick nearer phase | Use both |
| --- | ---: | ---: | ---: |
| Two cycles, zero bias | 001 | 002 | 002 |
| [506 profile](../506-separation/), negative bias | 002 | 003 | 002 |

A ripple can disturb both quantities. But
a ripple that changes the phase a lot has
little room to change the local spacing.
The total phase added around the ring is zero,
so the ripple has to undo any rise. Its speed
and the rate at which that speed changes are
both bounded. Near the steepest allowed slope
it needs extra room to slow down.

The [area estimate](PLAN.md#how-much-does-the-ripple-shift-a-return)
quantifies this constraint. For each candidate
ask how much of a spacing shift the ripple
must supply even with detector error. The
larger this minimum shift, the smaller the
phase discrepancy we accept. The two allowed
phase ranges are disjoint.

## How much error can it take?

At .14/n² even an ideal calculation on the
two reported heights can fail. Every one of
the four [control pairs](controls.csv) admits
identical reports at two adjacent counts.
The upper bounds on the required error,
multiplied by the squared count, all round
up to .137892634 at nine decimals.

The [construction](PLAN.md#a-larger-noise-budget-can-hide-a-turn)
works for **every even n≥10¹⁰ against n+1**.
The expansion uses only that n/2 is an
integer and n reaches the stated lower bound.
For example 20,365,011,074 is Fibonacci and
20,365,011,075 is not. They can share exactly
the same two reports with different permitted
ripples. These are noisy readings. The exact
underlying peaks need not coincide. The
critical error budget remains open.

## Verification

All 120 constructed pairs recovered the count.
Rounding from spacing missed 32. Choosing
the nearer phase among the spacing candidates
missed a different 32. All four predicted
ambiguities passed.

The programs check the wave bounds using
rational calculations. One constructs reports
from the local expansion. The other checks
them against the nonlinear peak bound by
bracketing the two phase centers. The tables
contain possible measurements, without a
numerical simulation of billions of swings.
Heights are stored in units of 10⁻⁴⁴ and
offsets and costs in units of 10⁻⁹. Decisions
use the unrounded quantities.

    python run.py 510
    python -B experiments/510-quarter/check.py --details

## A deduction after the tests for ten million turns

**The same two heights suffice from n≥10⁷.**
This deduction uses a revised decision rule.
The tables above test the original plan. Keep
its marker, gates and precision. For the
[reader in the plan](PLAN.md#predictions-and-rule)
make these changes.

1. List integers N≥10⁷ with |r−N/R|≤.3976.
2. Set u=max(0,|r−N/R|−.1476).
3. Keep N when π dist(f−N/2, integers) is
   strictly less than

       B(u)=T/4−2(.25+u)²−.0137+.000002.

We need two refinements. One reduces the error
in the heights. The other rules out a phase
shift large enough to exploit the remaining
error in the spacing.

### A smaller error through time four

Use [507's time-dependent bound](../507-spacing/README.md#a-sharper-estimate-after-the-tests)
on the field residual. The [extension through
time four](PLAN.md#extend-the-height-estimate-through-time-four)
gives exactly the same inputs. In particular the
scaled fields are bounded by 1.01, so the force
has Lipschitz bound 2 up to time .75 and 17/16
afterwards. The forcing in the comparison for
the error times k³ is again

    g(t)=13+64t+12(t−1)₊+32(t−1)₊².

Use the bound (V,V′)<(115,167) at time one
from 507. On [1,4] the comparison solves
V″=(17/16)V+64. Put a=√(17/16). Then
a>1.03, 3a<3.0924, cosh(3a)<11.04 and
sinh(3a)<11. These last two follow from
the series at 3.0924 through degree 18 with
tail ≤24·3.0924¹⁹/19!. Since 60<64/a²<61,

    V(4) < 176·11.04 + 167·11/1.03 − 60 < 3700.

Dropping the last harmonic correction and
squaring costs at most 2.02·3701+4+4/k<7481
on the k³ scale. Thus replace 252000 by 7481
in (5) of the plan and 252005 by 7486 in (6).
At k≥4·10⁶ the localization lower bound at
the center becomes −.002. The upper bound
at |y|=6 in that argument is below −1, so
the same localization and quadratic apply.

The relevant centers still lie within 5.71/k
of T, with exp(−(T+5.71/k)/2)>.14036.
The gate and peak selection estimates use
only that the report differs from A cos²z
by less than 2/k, even with (5) changed, and
that the center correction has magnitude less
than 2/k². Indeed for the measured height the
error in the scaled correction κ is below

    7486/k + .016/.14036 < .116,

so adding κ costs less than 1.875+.116<2.
The [conversion to v](PLAN.md#recover-phase-and-slope)
costs less than 33/k more on this scale.
Thus replace .11415 in (7) by

    E=7600/k + .016/.14036 < .1159.

Now |d−ρ|<2E/k². Since kρ≥π/[2(1+.25/k)]
we have k min(ρ,d)>1.570795. Consequently

    |r−k−D| < πE/1.570795² + 5.71/(4k) < .1476.

The phase interpolation still costs at most
20/k² and |f−τ|≤(3+1.83·.232)/(1.570795 k)
is below 2.2/k. Thus the angular error is
below 2.2π/k+20/k²<.000002.

### Why the ripple must turn more slowly

Return to [the function y](PLAN.md#a-speed-bound-near-the-bottom)
in (3) of the plan. It starts at δ=.25+|D| and
has area T/4−|Δ(T)| on [0,T]. The key extra
constraint limits how fast its descent can
slow down after nearly reaching maximum speed.

For the physical launch slope d=ψ′ we have
|d″|≤17/64. Taylor's inequality in the direction
of the nearer extreme ±.25, over distance
|d′|/(17/64), gives

    |d′|² ≤ (17/32)(.25−|d|).

The fourth derivative of exp(iψ) gives
|d‴−6d²d′|≤.25. The maximum of
36x⁴(17/32)(.25−x) for 0≤x≤.25 is at .2
and is below .04². Hence |d‴|≤.29 as in
[511](../511-margin/PLAN.md#tighten-the-spatial-bound).
Both bounds |y″|≤17/64 and |y‴|≤.29 follow
by averaging signed translates and reflections.
Apply the same Taylor argument to y′. At a
descending point with speed v=−y′ we get

    |v′| ≤ b(v)=min(17/64, √[.58(.25−v)]).

Continue to the next stationary point using
the periodic extension. For ε>0 put

    H(v) = ∫₀ᵛ t/[b(t)+ε] dt.

Along the descent |dH/ds|≤v, even if the speed
fluctuates. Integrate up to the stationary point,
where H=0. The fall in height is the integral
of speed, so the current height is at least
H(v). Let ε decrease to zero to get

    y ≥ ∫₀ᵛ t/b(t) dt.

This and the original speed limit imply y≥Y(v)
with v₀=.2016 and the following increasing Y.

    v≤v₀     Y(v)=v²/.486
    v>v₀     Y(v)=.2228−.657u+.875u³,     u=√(.25−v).

For the first line the plan applies when y≤1/8,
and the result is automatic at larger y. For
the second put c=17/64, m=.25−c²/.58<v₀.
The integral up to .25 equals

    m²/(2c)+c/(2·.58)−2c³/(3·.58²) > .2228.

Subtract (u/2−2u³/3)/√.58 for the part from
v to .25, then round down as in Y. At v₀ the
left value is 784/9375 and the right limit
is .087577. The jump is upward. The maximum
is .2228<δ.

### The area saved by slowing down

At height z let W(z) be the largest v in [0,.25]
with Y(v)≤z. The jump in Y gives a constant
portion of W. As in the plan, y cannot descend
faster than W. The fastest such descent reaches
zero by time

    2v₀/.486 + (.5−v₀²/.486)/v₀ < 3 < T.

It gives an area lower bound. Integrate
1/W(z)−4=∫_{W(z)}^.25 dv/v² in the opposite
order, with weight z. At fixed v the contributing
heights run from 0 to Y(v), up to endpoints.
The single jump has no effect on the integral.
Thus the excess area over 2δ² is at least

    ∫₀^δ z[1/W(z)−4] dz = (1/2) ∫₀^.25 Y(v)²/v² dv.

For v>v₀ substitute u=√(.25−v) and use
(1−4u²)⁻²≥1+8u². A rational lower bound is

    v₀³/(6·.486²) +
    16 ∫₀^.22 u(1+8u²)(.2228−.657u+.875u³)² du
    = 13011108144782111431 / 949218750000000000000
    > .0137.

This replaces .011 in (3) by .0137. The
true count therefore passes the revised
reader. The candidate interval still has
length 2R·.3976<2. For consecutive candidates
the two u values sum to at least .4−2·.1476.
The two phase allowances sum to at most
2B(.0524)<π/2, so only one can pass.

### Check the revised constants

This extra arithmetic check uses exact fractions.
It runs separately from the original tables.

```python
from fractions import Fraction as Q
from math import factorial

# pi/4 = atan(1/2) + atan(1/3). Bound the alternating tails.
lo = 4*sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for d in (2, 3) for j in range(20))
hi = lo + Q(8, 41*2**41)

def upper(x, start=0, step=1):
    assert 0 <= x <= 4
    return (sum(x**j/factorial(j) for j in range(start, 19, step))
            + Q(5, 4)*x**19/factorial(19))  # successive tail ratios <= 1/5

k, x = 4*10**6, Q("3.0924")
assert Q("1.03")**2 < Q(17, 16) < (x/3)**2
assert upper(x, 0, 2) < Q("11.04") and upper(x, 1, 2) < 11
assert 176*Q("11.04") + 167*11/Q("1.03") - 60 < 3700
assert Q("2.02")*3701 + 4 + Q(4, k) < 7481
assert upper(5*hi/8 + Q("5.71")/(2*k))*Q(".14036") < 1
E, z = Q(7600, k) + Q(".016")/Q(".14036"), Q("1.570795")
assert E < Q(".1159") and lo/(2 + Q(1, 2*k)) - 2*E/k > z
assert hi*E/z**2 + Q("5.71")/(4*k) < Q(".1476")
assert Q("2.2")*hi/k + Q(20, k*k) < Q(".000002")

c, r, v = Q(17, 64), Q(".58"), Q(".2016")
m = Q(1, 4) - c*c/r
assert 0 < m < v and m*m/(2*c) + c/(2*r) - 2*c**3/(3*r*r) > Q(".2228")
assert Q(".657")**2*r > Q(1, 4) and Q(".875")**2*r < Q(4, 9)
p = [Q(".2228"), -Q(".657"), Q(0), Q(".875")]
h = Q(".22")
assert h*h == Q(1, 4)-v
assert v*v/Q(".486") < sum(a*h**i for i, a in enumerate(p)) == Q(".087577")
area = v**3/(6*Q(".486")**2) + sum(
    scale*a*b*h**(i+j+t)/(i+j+t) for scale, t in ((16, 2), (128, 4))
    for i, a in enumerate(p) for j, b in enumerate(p))
assert area == Q(13011108144782111431, 949218750000000000000) > Q(".0137")
B = 5*hi/16 - 2*(Q(".25")+Q(".0524"))**2 - Q(".0137") + Q(".000002")
assert lo/2 - 2*B > Q(".0004799")
print("Revised bounds passed")
```
