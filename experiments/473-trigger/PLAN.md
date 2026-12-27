# 473 · Let the first drop set the clock

[471](../471-early/) needs an upper count to time
its early picture. Can we let the wave tell us
when to look? Predict **three event times recover
the entire starting count with no upper limit**.
There is a cost. We need continuous monitoring from
launch, and finer absolute precision for earlier events.

## What the cameras do

Use the damped ring of [457](../457-nodes/PLAN.md),
R=5/2, angular position θ=x/R, n≥10⁶ and k=n/R.
The initial field p(x)=exp(i(kx+ψ(x))) has velocity
−5p/4. Allow any smooth real periodic ψ with the
first four derivatives of exp(iψ) bounded by 1/4
in physical distance. Write d=ψ′. Then |d|,|d′|≤1/4
by the first two derivative bounds.

At each of θ=0,2π/3,4π/3, register the **first**
time t that the reported raw squared length reaches
1/2. Allow these errors simultaneously.

* Each camera has a fixed position error up to
  .005 in physical distance.
* The reported brightness is continuous, with error
  up to .005t at elapsed time t from launch until
  the event. Use raw brightness B=|u|² throughout.
* Store the timestamp τ with |τ−t|≤.005t².

Use exact arithmetic. At each site compute

    A=π/4,   D=1/A+1/4,   local count = R(A/τ−D).

Average the three answers and round to the nearest
integer. No tuning step uses n. The detector must be
active immediately. Any finite preset list of strictly
positive times misses the entire first drop for some
large count. This does not rule out different sampling
methods, repeated launches or observations of later motion.

## A local picture up to the event

For a camera at actual position x set ω=k+d(x),
q=ωt and take 0≤t≤.8/k≤2·10⁻⁶. Define

    a=cos q−sin q/ω,       B₀(t,ω)=exp(−t/2)a².

We claim

    |B−B₀|<2t²,      |B′+ω sin(2q)|<6                       (1)

for positive t. The first bound holds with equality
at launch. Use the [characteristic formula in
456](../456-ripple/PLAN.md#a-bound-uniform-in-position-and-phase)
for y=exp(t/4)u. This removes the damping and gives
initial velocity −p. There are three contributions.

1. Take the mean of p(x+t) and p(x−t).
2. Subtract half the integral of p from x−t to x+t.
3. Add the integral over earlier s of half the integral
   of (17/16−exp(−s/2)|y|²)y over the interval centered
   at x with radius t−s.

On |y|≤1.001 the force has length below 1.1.
Since 1+t+.55t²<1.001 there is no first exit.
In the first two contributions replace p(x+r) by
p(x) exp(iωr). The error in the initial phase is at
most r²/8 by |d′|≤1/4. Thus

    |y−p(x)a| ≤ t²/8+t³/24+.55t² < .68t².

This proves the first part of (1). For the derivative,
the first contribution costs at most t/4+ωt²/8
in error since p′=i(k+d)p. The second costs t²/8
by differentiation at the endpoints, the third at
most 1.1t. Hence |y_t−p(x)a′|<1.5t. In particular

    |y_t+ω p(x) sin q| < 1.001,
    |y−p(x) cos q| < 1.001t.

Differentiate exp(−t/2)|y|². The total difference
from −ω sin(2q) is bounded by
2(1.001²+1.001q)+1.001²/2+q/2<6.

## First passage and the two corrections

At all these times

    |B−cos² q + sin(2q)/ω + (t/2)cos² q| ≤ 5t²,                (2)

by (1), |sin q|≤q and Taylor's bound t²/8 on the
exponential remainder. The costs in units of t²
are at most 2+1+1+1/8. This holds also for B₀.
The reported brightness stays above 1/2 through
t=.78/k and falls below 1/2 by .79/k. Indeed
|q−kt|≤t/4, and the squared cosine at the endpoints
is separated from 1/2 by over .004. The other terms
together cost less than 3t even with any error ≤.21t.
Use that cos² is decreasing up to the later endpoint.
For an exact signal, or one tilted by a linear term
of slope at most .21 in magnitude, the derivative
is strictly negative on this bracket by (1).
Arbitrary continuous errors need not give uniqueness.

Inside the bracket put r=q−A, so |r|<.006. At a
trigger with the stated .005t allowance, (2) gives

    .999|r| ≤ |sin(2r)|/2 ≤ (.005+5t+1/.779+.5)t < 1.9t.

In particular |r|≤2t. Whenever this last inequality
holds in the bracket, (2) implies

    |B−1/2−A+(ω+D)t| ≤ 10t².                                (3)

To verify it, use cos² q=1/2−sin(2r)/2.
Replacing the sine half by r costs at most 2|r|³/3.
Replacing sin(2q)/ω by t/A costs at most
2r²t/.779+t|r|/(.779A). Replacing (t/2)cos² q by
t/4 costs at most t|r|/2. Together with 5t² these
fit (3). The term 1/A in D comes from the initial
velocity of y. The term 1/4 comes from the damping
factor in raw brightness.

At a trigger, |A/t−D−ω|≤.005+10t. The timestamp
error adds at most .005A/(1−.005t)<.004.
The position error changes d by at most .005/4.
By [471's three-site bound](../471-early/PLAN.md#why-averaging-three-works)
the mean of d at the nominal sites has magnitude
below .185. Thus the total count error is below

    R(.185+.005+.00002+.004+.005/4) < .49.

## How could this fail?

**Two opposite sites, even without errors.** Compare
n≥10⁶ and n+1 with the two profiles +δ sin(2θ)
and −δ sin(2θ), .24≤δ≤.26. They meet the
[derivative bounds in 471](../471-early/PLAN.md#two-sites-at-opposite-ends).
Both sites have identical brightness within each
launch by half-turn symmetry. The difference of the
two local ω values is 1.6δ−.4, ranging from −.016
to .016. By (3) the first times therefore exchange
order. They vary continuously with δ by (1), strict
crossing and continuous dependence of the wave as
in 456. At some intermediate δ both launches give
**exactly the same first time** at both sites. This
also covers one site, leaving other placements open.

**Clock or brightness precision.** Take zero ripples
at n and n+1 and let

    t* = A/(k+D+.2).

This is in both brackets, with |r|≤2t* since
D+.2<2. At either true crossing t, (3) gives
|1/t−1/t*|≤(.2+10t)/A. Since t*/t<1.001, both
timestamps can equal t* with errors below .26t².
Alternatively the linear detector error

    [1/2−B(t*)]t/t*

has magnitude below .21t by (3). It makes the
first time exactly t* even with perfect timestamps.
These examples hold at every site. They show why
the orders t² and t matter to this event rule.

## Checks before scoring

In order take n=10⁶, 1,346,269, 102,334,155,
10¹², 10¹⁸. Use the following cases j=0,…,4
and then s=−1,0,1 and b=−1,0,1 in nested loops.

| j | Added phase |
| ---: | --- |
| 0 | zero |
| 1 | .26 sin(2θ) |
| 2 | −.26 sin(2θ) |
| 3 | .1 sin(3θ) |
| 4 | −.1 sin(3θ) |

At each nominal site use the solution σ in the
first bracket of B₀(σ,ω)+.004sσ=1/2. This model
has the same bracket and strict crossing by the
same estimates without field errors. Give the
reader τ=σ+.004bσ². These are possible reports
from the full wave by (1) since the required linear
detector tilt has magnitude ≤.004+2σ<.005.

Write 225 rows to `tests.csv`

    n,j,s,b,shift,first,call,alone,naive

Give the mean count estimate minus n, then the
same for the first site, rounded down in units
of 10⁻⁹. Round the full estimates to give call
and alone. Give naive as the rounded three-site
answer **omitting D**. Use unrounded estimates
for all decisions. Predict

* call always n and |shift|<.319 turns,
* alone=n+1 in case 1, n−1 in case 2, n otherwise,
* naive=n+3 in case 4 when s=1 and b≥0, n+4
  everywhere else.

In `controls.csv` take the same five n in order
and give

    n,stamp,gap,left,right,bits

Give t* rounded down in units of 10⁻²⁵. Give
1/σₙ₊₁−1/σₙ at zero tilt for pure launches.
Then give [1/2−B₀(t*,ω)]/t* for the pure n
and n+1 respectively. Round these three down
in units of 10⁻⁹. Give the least integer z≥0
with 2⁻ᶻ≤.005[.78/(k+.4)]², a sufficient
time error for both counts. Predict the gap
in (.509,.510), left and right within .001
of −.2 and .2 and bits above 120 at 10¹⁸.

Use two independent standard Python calculations
and certified rounding. The driver will use
Machin's formula for π, direct trigonometric
and exponential series and bisection on kt.
The checker uses π from arctangents of 1/2
and 1/3, a reciprocal exponential and doubled
angles for the squared amplitude. It bisects
in A/t−D−ω. Check the scalar bounds of the
proof by rational inequalities. Keep misses and
leave insufficient precision or disagreement
open. Compare all rows by default and give extra
reporting under `--details`. The tables check
the reader and explicit error constructions,
not a simulation of the full equation.
