# 410 · What lies between one and two surviving turns?

**Every arc from shared growth to alternating
growth crosses a setting where the final
shape changes.** At such a setting the
wave settles to a nonuniform profile.
Near the first change from either end,
it can spend as long as we wish near
the boundary profile, then settle to
the uniform outcome at that end.

The first change from the uniform
two-turn outcome leaves **six possible
profiles**. Two have a single dip and
still make two positive turns. Four
have two zeros, so the final profile
has no defined winding. We have yet to
identify which occurs or where to set
the launch to reach it.

## How to vary the launch

Start with two copies of the [8π dip](../355-dip/)
on a ring of length 16π, with damping
1/2. Add two small motions from [392](../392-crossover/)
with the velocities that go with them.
One changes both dips together. The
other deepens one and fills the other.
Use a fixed large time T and a setting
a between zero and one. Choose the
initial magnitudes

    shared         (1−a) exp(−λT),
    alternating       a  exp(−ΛT).

Here λ and Λ are the [growth rates](../392-crossover/rates.csv),
both near .46645. The linear theory
would make the magnitudes 1−a and a
at time T. We follow the nonlinear wave.

Choose either sign independently for
each motion. This gives four arcs as
a goes from zero to one. The endpoint
outcomes persist in neighborhoods of
both ends.

| Shared push | Near a=0 | Near a=1 |
| --- | --- | --- |
| Outward | Two positive turns | One positive turn |
| Inward | No turns | One positive turn |

The alternating sign chooses which
center moves inward under that motion.
The results hold for each sufficiently
large T and for the [limiting family](PLAN.md#two-versions-of-the-prediction)
obtained by resetting the clock to T
and letting T tend to infinity. The
change locations may depend on T.

## Six energy levels

All these motions keep the reflection
symmetry of the initial wave. Reflect
the position through zero and conjugate
the complex field. This gives the same
field. The symmetry fixes the locations
and phases of the possible final profiles
to a finite list. Energy decreases below
that of the repeated dip. Every motion
then converges to one of the following
[thirty profiles](states.csv).

| Final profile | Energy, rounded out | Number |
| --- | --- | ---: |
| Constant | 0 | 2 |
| Uniform, one turn | .3896 to .3897 | 4 |
| One dip, one turn | 1.0465 to 1.0467 | 8 |
| Uniform, two turns | 1.5217 to 1.5218 | 4 |
| One dip, two turns | 1.8614 to 1.8616 | 8 |
| Standing wave with two zeros | 1.8855 to 1.8857 | 4 |

Counts include both winding signs when
applicable. The list gives possibilities
under symmetry and energy alone. It
does not say each is reached from these
launches.

For example, a uniform two-turn outcome
with a positive arrow at zero requires
the wave to enter a region with two
positive turns, that sign at zero and
all lengths above the [critical minimum](dips.csv)
between .281562 and .281565. Crossing
the boundary of that region requires
at least the two-turn dip energy.
If the boundary motion settled to
a dip with the wrong winding or sign,
nearby motions following it closely
would lose too much energy on their
way out to reach that region. This [sign test](PLAN.md#the-sign-follows-from-late-exits)
leaves either a matching dip at one
of two positions or the higher energy
standing wave. For a specified uniform
one-turn outcome the corresponding
test leaves fourteen possibilities.

## How many changes?

Only countably many settings can be
changes on any one arc. Here a change
means a discontinuity in the final
**profile**. Even a switch between a
twist and a dip of the same winding
counts.

At every change the final energy is
strictly higher than at all sufficiently
close other settings. The reason is
that [one local test](PLAN.md#one-local-decision-about-convergence)
for staying near the limiting shape
depends analytically on the setting.
Either it keeps passing nearby or the
pass is isolated and nearby motions
lose more energy when they leave.

Consequently if distinct changes pile
up somewhere, that setting must be a
change on a strictly higher level. Only
the three nonuniform levels are available.
The highest one reached by changes has
only finitely many of them. This leaves
open both the number of changes and
whether the final winding is monotone.

At any sufficiently late time, at least
one setting has a zero at an original
dip center. The setting can depend on
the time. For more general small launches
that lack reflection symmetry we [transfer
the permanent count](PLAN.md#transfer-without-exact-reflection)
when the corresponding limiting motion
converges to a uniform profile.

## Reproduce

1. Run `python run.py 410` to generate
   the [dip bounds](dips.csv) and the
   [stationary list](states.csv).
2. Run `python -B experiments/410-boundaries/check.py --details`
   to verify every row and print the six
   energy levels.

The [driver](boundaries.py) and [checker](check.py)
passed all forecasts. The tables check
the stationary energies and the boundary
restrictions. The [proof](PLAN.md)
handles convergence and changes. No
time simulation or search over a was
used.
