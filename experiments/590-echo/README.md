# 590 · A wave encounters its own earlier signal

**Changing a distant interaction changed
u again after a journey through B and
C.** The direct wave also reached the
reader. A finite-speed argument isolates
the extra response during one interval.
Outside that interval ordinary local
echoes can give a similar effect.

## A loop with no clock or switches

Use three real receiver fields of
[587](../587-cascade/). Only u starts
disturbed. A pulse in [−4,4] can
drive B near zero, B can excite C
near −16, and C can act on u near
−32. Each [interaction](PLAN.md#model)
also works in reverse. Every coefficient
stays fixed throughout a launch.

Read Z=(u−1)/a at x=−32. Compare the
same launch with the middle link in
place (m=1), with reversed coupling
(m=−1) and blocked (m=0). ΔZ is the
change from m=0. The comparison uses
separate experiments. No intermediate
measurement enters the dynamics.

### Which paths can arrive?

The equations are local semilinear
waves of speed one. The three masks
have supports

    g   u with B   [−4,4]
    h   B with C   [−20,−12]
    r   C with u   [−36,−28].

The initial disturbance cannot affect
the middle link before t=8. An effect
there via B can reach the reader via
C and the last link no earlier than
8+20=28. This is also the earliest
possible direct arrival of u.

Suppose instead that a change caused
by h reaches u through g. It then needs
at least 8 units to return to g from h
and 28 more to reach the reader. Earliest
arrival is 8+8+28=44. A C wave sent
backward from r must wait for u to
reach r, then travel to h and back.
It needs at least 24+8+12=44.
Additional traversals take more time.
The periodic seam is out of reach
because the initial support radius
plus the entire duration is 84.

Thus a change **caused by h** at the
reader during 28<t<44 requires the
channel u → B → C → u. Direct u can
interact with the return locally.
This reasoning identifies a necessary
path in the nonlinear comparison. It
does not decompose the full solution
into an independent sum of waves.

## How large was the effect?

At a=.12, the largest |ΔZ| on the
first return occurred at 43.5 for
both middle-link signs. The [readings](tests.csv)
were

| Middle link m | Z | ΔZ |
| ---: | ---: | ---: |
| −1 | .011723 | −.023567 |
| 0 | .035291 | 0 |
| +1 | .058524 | .023233 |

The m=+1 change in u was .002788.
Over all ten nonzero-m comparisons
with intact outer links, the maximum
|ΔZ| in this interval ranged from
.022113 to .023567. This includes
the linearized model at amp=0.

In the [blocked tests](controls.csv)
removing either outer link eliminated
the early difference. After 44 the
maximum differences were .000212
with g blocked and .000163 with r
blocked. Even with both g and h absent,
restoring just r could change Z by
.038685 in the first interval. That
local effect could easily be mistaken
for a return through the entire loop.

### Why reversing the middle sign works

In the linearized model B reaches h
from g before any C from r can affect
the observed return. The part reaching
r from h crosses from B to C there
an odd number of times. Reversing h
flips the sign of every such term.
Equivalently, with only B incident on
the middle region the substitution
C → −C, h → −h preserves its linear
equations. The linear response at r
to this incoming C also reverses.
The independent direct solution cancels
in ΔZ. This argument is specific to
the first interval.

In the finer Fourier calculation the
largest |ΔZ(+1)+ΔZ(−1)| was below
10⁻¹⁴ during the first return. It
reached .000656 later. At finite a,
averaging normalized readings for ±a
cancels the leading correction linear
in a. Halving |a| gave about fourfold
improvement, as expected for the
remaining quadratic correction.

| m | Maximum error at .12 | At .06 |
| ---: | ---: | ---: |
| +1 | .000422 | .000106 |
| −1 | .000366 | .000092 |

## Interpretation

This is a passive delayed response.
The state of B and C carries a trace
of what u did earlier. Finite travel
time supplies a delay. The model has
no explicit list of past values. It
also gives no evidence here of a
restoring clock or a persistent bit.
The linearized interactions have a
symmetric real coupling matrix. The
observed order of arrivals alone
cannot establish nonreciprocity.
[Coupled resonators with external
phase modulation](https://www.nature.com/articles/nphys3134)
illustrate the extra physical issue
of directional isolation.

## Two failed numerical checks

The first [Fourier run](echo.py)
missed the 10⁻⁵ momentum tolerance.
At the planned impulse spacing 1/8
the residuals were 1.0833·10⁻⁵ and
1.0786·10⁻⁵ on 1536 and 3072 sites.
The finer grid alone hardly helped.
Both solvers now also integrate the
same mask force at 1/16. The maximum
Fourier momentum residual fell below
6.97·10⁻⁷. The saved impulse column
uses this refined integral. The
observation mesh stayed at 1/8.

The first [independent check](check.py)
used 8 and 16 cells per unit, with
96 and 128 RK4 steps per unit. The
largest change on refinement was
.0001301 in Z_t at t=32.625,
amp=−12 and m=−1. The finer grid
agreed with the saved results to
2.87·10⁻⁶ but this missed the
refinement criterion.

With 16 and 24 cells and 192 and
256 steps per unit the same test
gave a change below 4.28·10⁻⁷.
The finer check agreed with the
saved readings within 1.59·10⁻⁷.
The Fourier refinement difference
was below 3.33·10⁻⁶ and its relative
energy drift below 2.34·10⁻⁸.
We kept the original tolerances.
Peak times of negligible differences
have no interpretation. The [plan](PLAN.md)
excludes them from timing comparisons.

    python run.py 590
    python -B experiments/590-echo/check.py --details
