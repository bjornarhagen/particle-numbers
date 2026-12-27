# 429 · Which dip starts to fall?

By the time we record the wave, the
second dip rises at one setting and
falls at the other. Both waves still
wind **twice**. They have kept every
arrow longer than .01. The direction
of motion alone does not tell us
how many turns survive.

The dip that now falls started by
rising too. It reversed more than a
million time units before this reading.
At the reversal the change in length
was less than 2⁻⁷⁵⁰⁰⁰⁰. An instrument
with a fixed absolute tolerance larger
than that could miss the whole rise.

## What we changed

Use [410’s two growing motions](../410-boundaries/)
on the 16π ring. The shared motion
pushes both dips outward. The alternating
one pushes outward at zero and inward
at 8π. Write a for the weight of the
alternating motion, so the shared
weight is 1−a. Use both positive
signs and the **complete** motions
that approach the same double dip
in the remote past.

Take time zero here at the fixed
[observation time](PLAN.md#fix-the-settings-and-the-clock)
s=−log(16)/λ of the earlier study.
The target at either site is the
real field, positive on this whole
early interval. Its time derivative
is therefore also the rate of change
of arrow length.

| a | Length at 0 | Velocity at 0 | Length at 8π | Velocity at 8π | Length change at 8π |
| ---: | ---: | ---: | ---: | ---: | ---: |
| .45 | .260424744 | +.027547622 | .205859855 | +.002899810 | +.006233398 |
| .55 | .260424738 | +.027547621 | .193359957 | −.002930731 | −.006266500 |

Each entry after the setting is within
10⁻⁹ of its true value, including
the [error allowance](PLAN.md#save-the-cut)
of 2·10⁻¹². The last column compares
the reading with the old stationary
length, about .19962646. The two
settings differ in velocity by less
than .000000002 at zero and by more
than .0058 at 8π.

## Why the second dip turns around

The shared rate λ and the alternating
rate Λ are both about .46645. Their
difference δ=Λ−λ is only about
.000000172. Go far enough back in
time and the faster component is
always smaller.

At 8π the leading length change,
divided by exp(λt), is

    [(1−a)−a exp(δ(t−log(16)/λ))]/16.

The division is what lets us resolve
the early signs. For a=.45 the
expression stays positive through
time zero. For a=.55 it changes
sign near

    t_R = −log(11/9)/δ + log(16)/λ.

The velocity changes sign a little
earlier, near

    t_V = t_R − log(Λ/λ)/δ.

Both times lie between −1,200,000
and −1,150,000. The [two windows](PLAN.md#two-disjoint-windows)
of radius .001 each contain exactly
one corresponding event for the
true nonlinear motion. First the
second arrow reaches a maximum.
Then 2.14 to 2.15 time units later
it returns through its old positive
length. A zero of the **change**
in length here leaves the arrow
well above zero.

The [center checks](PLAN.md#no-later-reversal-before-the-cut)
rule out another reversal or return
before the reading. The first site
rises in both cases throughout, and
the second rises throughout at .45.
This study stops at time zero. It
uses no extrapolation of the two
early signs to a later time.

## What the two calculations checked

Every [prediction](PLAN.md) passed.
The [generator](weights.py) used the
[stationary and alternating data](../402-branch/modes.csv),
the [shared data](../427-drift/shared.csv)
and [402’s solver](../402-branch/branch.py).
The [checker](check.py) independently
tested the proposed polynomials from
the tables. In particular the finite
residual sums in [equation (7)](PLAN.md#the-proposed-field)
were below 1.2·10⁻²⁵ and 1.4·10⁻²⁵
respectively. These measure how well
the retained coefficients satisfy
the equation. The [full error estimate](PLAN.md#bound-the-actual-residual)
also covers higher powers of the
rate difference variable and uncertainty
in the input modes.

* [shape.csv](shape.csv) gives 51,186
  higher-order coefficients used to
  check the motion through time zero.
* [handoff.csv](handoff.csv) gives 385
  frequencies for each setting at that
  time. Case 0 uses .45 and case 1
  uses .55. Divide both stored columns
  by 5·2⁹⁶ and multiply the second by
  **eight** to recover physical velocity.
  The state error in [395’s norm](../395-oneleft/PLAN.md#an-error-bound-for-any-proposed-motion)
  is below 2⁻⁴⁵. Each characteristic
  error in [equation (13)](PLAN.md#save-the-cut)
  is below 2⁻⁴².

From the project root, run
`python3 -B experiments/429-weights/check.py --details`
to see the bounds. The default check
performs the same tests.
