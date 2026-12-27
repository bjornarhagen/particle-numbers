# 565 · A failed readout can hide a surviving record

**After release the previous detector
rule gave 16 right answers out of 32.
A different comparison on the very same
wave gave 32/32.** Reversing the detector
alone recovered its earlier state to
numerical precision when the interaction
was off. With the interaction still on,
we needed to reverse both waves for the
same return in these tests.

## Three ways to look at the same detector

Use two phase pulses in u with independent
signs σ and ρ. The detector v starts the
same for all four sign combinations.
The question is whether σρ equals +1 or
−1. As in [556](../556-parity/), changing
both signs conjugates u and leaves v
unchanged. If the signs are independently
fair, no detector-only reader can guess
either individual sign better than chance.

We [specified](PLAN.md) 32 new launches.
At t=16 we tried two continuations from
the same fields and velocities. Release
means switching the interaction from g=2
to g=0. The other continuation stays at
g=2. At t=20 measure intensities L,M,R
at three positions centered at x=−8.375.

| Reader | Released | Still coupled |
| --- | ---: | ---: |
| Curvature, spacing .5 | 16/32 | 32/32 |
| Slope, spacing .125 | 32/32 | 8/32 |
| Left profile, held out | 28/28 | 28/28 |

The curvature rule from [564](../564-curvature/)
returns matching signs when
(2M−L−R)/M≤.067. The slope rule uses
(L−R)/M≤.065. We chose the slope rule
after inspecting two released cases in
564. Both thresholds were fixed before
these new runs. Moving the released
readout up to .125 in space and time
reduced the slope result to 214/288,
including the 32 nominal readings.
This is a grid of related readings.
Half of the launches are conjugate copies.

### Reading a wider region

Use all 369 intensities on x≤−2, spaced
1/8 apart. Divide that profile by its
norm. The norm is the square root of
the sum of squared samples times the
spacing. This normalization cancels an
unknown common positive gain. For each
protocol, record one profile of each
sign product using the calibration pair
in the plan. Project each normalized
reading onto the unit vector in the
direction of matching minus opposite.
Return matching when this projection is
nonnegative.

This is equivalent to picking the nearer
of the two reference profiles. Expanding
the squared distances cancels the equal
reference norms. Only the sign of the
projection matters, so an unnormalized
reading also suffices after calibration.
This costs 369 calibrated coefficients
and a timed spatial measurement. The
smallest signed projection on the 28
held-out cases was .03837 after release
and .02743 with continued coupling.
Those give margins for perturbations of
the normalized profile in the same norm,
with the coefficients held fixed.

## How different were the two detector states?

For each fixed launch setting, flip ρ
alone. Write W=v/b and J=|W|², where b
is the initial probe amplitude. Compare
the full pair (W,W_t) over the line
and separately just J on the left.
The [minimum distances](tests.csv)
across settings were

| Detector read | Time 16 | Time 18 | Time 20 |
| --- | ---: | ---: | ---: |
| Full, released | .5894335 | .5880722 | .6141767 |
| Full, coupled | .5894335 | .4092754 | .3208795 |
| Left intensity, released | .2550708 | .1174919 | .1022728 |
| Left intensity, coupled | .2550708 | .1144047 | .0858905 |

At 20 the smaller of the two full-state
minima actually occurred with continued
coupling, where curvature worked best.
The distances test distinguishability
for known pairs. They do not tell us
that a fixed three-point reader works.
The units of W and W_t and their relative
weight in this norm are conventions.
In raw intensity units the corresponding
differences scale by b².

## Why can the order reverse?

Use only the calibration pair. Change
the release time τ in quarter steps from
12 to 20. Always observe the same center
at t=20. The [controls](controls.csv)
show three changes of sign in ΔJ, the
center value for matching signs minus
the center value for opposite signs.
These differences use the saved readings.

| Release interval | ΔJ at start | ΔJ at end |
| --- | ---: | ---: |
| 13 to 13.25 | +.0003702 | −.0108840 |
| 15.25 to 15.5 | −.0015047 | +.0075857 |
| 18.5 to 18.75 | +.0093650 | −.0046725 |

At 16 the difference was +.0259890.
At 20 it was −.0743155. The signs
bracket crossings if the numerical
endpoint signs hold in the continuous
model. A discrete scan could miss more.

Here is the mechanism. Write D(τ) for
the detector state (v,v_t) in the coupled
run. Let F_s advance a released detector
by duration s. The final detector after
release at τ is F_{20−τ}(D(τ)). Delaying
release means taking one more instant
of coupled evolution and one less instant
of free evolution. The chain rule gives

    d/dτ F_{20−τ}(D(τ))
      = DF_{20−τ}(D(τ)) [0, 2(1−|u|²)v].

DF propagates a small change of initial
data. In differentiating the duration,
the free velocity and acceleration
cancel the free part of D′. Only the
additional acceleration from u remains.
The identity holds for a differentiable
flow, including the spatially discretized
equations. It is a mathematical explanation
of the dependence on release time.
We did not estimate DF numerically.

At a particular site a change δv contributes
2 Re(conj(v) δv) to first order in the
intensity. This can have either sign.
There is no reason for longer coupling
to brighten that site monotonically or
preserve its ordering across two inputs.

## Reversing the detector

At t=20 reverse v_t, leave v, u and u_t
as they are, and evolve four units. Compare
with the detector at t=16 with its velocity
reversed. The released detector returned
within 1.4·10⁻¹² in the fine Fourier run.
With g=2 the errors ranged from .392
to .486. Continuing with no velocity
change gave errors above 5 in both cases.

With g=0 the equation for v is autonomous
and contains no first time derivative.
If v(t) is a solution, so is v(20−s)
as a function of s. At s=0 the new
velocity must be −v_t(20). Uniqueness
therefore gives the return exactly on
the interval of existence. In particular
two distinct complete detector states
at release cannot become identical through
that free evolution. The information can
move between positions and velocities.
It need not stay readable at a fixed site.

With g=2 the acceleration depends on u.
Reversing only the detector generally
gives it a different forcing history.
When we reversed **both** velocities the
whole coupled system returned to t=16
within 3.7·10⁻¹², then to launch within
6.7·10⁻¹² in the fine Fourier run. These
errors include u and u_t.

The reversal assumes access to the
full velocity fields. Changing v_t and
leaving it alone produce the same v
at the instant of the operation and
different subsequent states. In general,
one snapshot of v cannot specify the
history. A three-point decoder of a
known binary label has a much easier task.

## Checks

The [driver](release.py) uses Fourier
propagation with 768 and 1536 sites.
Its reversible composition of steps
favors an accurate return. The independent
[replay](check.py) uses 1536 and 2304
sites, evolves W instead of v and uses
Runge–Kutta steps without exact time
symmetry. At the finer resolution the
released detector still returned within
1.2·10⁻¹⁰. With both velocities reversed
the full state returned within 1.22·10⁻¹⁰
at 16 and 5.89·10⁻¹⁰ at launch.

Every decision agreed. Maximum changes
under refinement were below 7.81·10⁻⁸.
The discrepancy with the stored readings
was below 5.14·10⁻⁸. On the finer grids
the relative energy drift, accounting
for switch work, was below 8.68·10⁻¹⁰.
Boundary and conjugation errors were
below 1.7·10⁻¹². The tables use a
resolution of 10⁻⁷, so the small return
errors appear as zeros there.

    python run.py 565
    python -B experiments/565-release/check.py --details
