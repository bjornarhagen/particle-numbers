# 417 · Follow the inward motion at a two-turn switch

**One calculation covers every inward
departure from a two-turn dip in [414](../414-delays/).**
We followed the limiting wave from
the remote past until the leading
decrease at its dip reached 1/16.
The wave still has both turns at
that time. Its shortest arrow started
near .282 and the arrow at that site
now measures about .216.

The [saved field and velocity](handoff.csv)
give a verified starting point for
a later calculation of how many turns
survive. This study stops before the
first zero.

## What is the same at every switch?

On the ring of length 16π with damping
1/2 the switch profile has one dip.
Translate by half a lap if needed to
put its minimum at zero. Conjugate
to obtain positive winding and change
the overall sign if needed to make
the shortest arrow positive.

The normalized stationary profile
has just one growing direction. Its
rate Λ is about .4326117973. On any
side where the dip deepens, the leading
change far back in time is proportional
to −exp(Λt). A fixed shift in time
makes that change exactly −exp(Λt)/16
to leading order. The [uniqueness
argument](PLAN.md#why-one-solution-suffices)
then gives the same entire limiting
motion. This does not locate the
launch setting of any switch.

Define time zero by this normalization.
Reflection with conjugation keeps the
arrows at 0 and 8π real. We obtained
the following bounds, rounded outward.

| Site | Stationary value | Value at time zero |
| --- | ---: | ---: |
| 0 | .28156333 to .28156334 | .21647510 to .21647511 |
| 8π | .979980123 to .979980124 | .979980126 to .979980127 |

At time zero the velocity at the dip
is between −.02927153 and −.02927152.
At every point and all times through
the cut, the arrow length stays above
.12.

## How to verify the motion

The [stationary wave and growing
field](modes.csv) each use all 449
frequencies from −224 to 224. The
[earlier alternating calculation](../402-branch/)
could treat the odd and even
frequencies separately because two
identical cells covered the ring.
Here one dip fills the whole ring.
We checked the [inverse matrix](inverse.csv)
on 193 low frequencies, including
its interactions with higher ones,
and bounded all remaining terms.

A [polynomial of degree 22](curve.csv)
in exp(Λt) follows the inward motion.
Use the exact stationary wave and
growing field for its first two
coefficients. The remaining error
in the equation stays below
10⁻¹⁶ exp(2Λt). In [the comparison
norm](PLAN.md#the-comparison-mass-matters)
we used weight 9/8 on the field error.
This bounds the possible growth of
the error at rate 113/144. Since
2Λ exceeds this by more than 1/16,
we can integrate the error all the
way from the remote past.

## Continue from the saved coefficients

The [cut table](handoff.csv) keeps
385 frequencies. Each row multiplies
exp(imx/8). Divide the field column by
5·2⁹⁶. For the physical velocity also
divide the last column by that scale
and multiply by eight.

Including every discarded frequency,
the error in the norm of [395](../395-oneleft/)
is below 2.024 · 10⁻¹⁴. Both [characteristic
errors](PLAN.md#what-to-hand-to-the-next-calculation)
are below 1.026 · 10⁻¹³. This allows
the same starting error limits 2⁻⁴⁵
and 2⁻⁴² as in [405](../405-slip/).

## Reproduce

1. Run `python run.py 417` to generate
   the four tables with [inbound.py](inbound.py).
2. Run `python -B experiments/417-inbound/check.py --details`
   for the independent [verification](check.py)
   and the numerical bounds.

The two programs use the [respective
sources from 402](PLAN.md#files-to-supply).
The checker tests the proposed numbers
directly, including the full cubic
residual through degree 66. All checks
run by default. Both calculations
passed every forecast.
