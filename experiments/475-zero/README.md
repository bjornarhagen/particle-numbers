# 475 · Zero and one fool three cameras

**Zero turns and one turn can give
exactly the same three readings.**
This works for three equally spaced
cameras at [472's early time](../472-ceiling/)
with any ceiling N ≥ 1,000,000.
No measurement error is needed.

Together with 472 this fixes the
minimum for a uniform grid at this
time under the same smoothness and
accuracy assumptions.

| Allowed counts | Cameras needed |
| --- | ---: |
| 1 through N | 3 |
| 0 through N | 4 |

These statements leave other camera
placements open.

## What changes at zero?

Early brightness measures how
fast the angle changes near a
camera. It is almost insensitive
to the direction of that change.
We built two smooth starting waves
with these local slopes before a
small final adjustment.

| Turns | 0° | 120° | 240° |
| ---: | ---: | ---: | ---: |
| 0 | −.249 | .249 | .249 |
| 1 | .249 | .249 | .249 |

On the one-turn ring the added
angle has a three-cycle sine and
a much smaller nine-cycle sine.
The latter helps meet the launch
smoothness requirement. A third
spatial derivative of the slope
multiplies frequency by itself
three times. Thus a small ninth
harmonic can cancel an excessive
derivative of the third harmonic
at its peak. Omitting the ninth
and keeping the same sampled
slopes violates the fourth
derivative limit of the launch
field.

## Why the agreement is exact

The final two readings are equal
by reflection throughout the
evolution. We adjust the slope at
the first site and at the other
pair independently by up to .0002
on the zero-turn ring.

The [edge checks](controls.csv)
show that each difference between
true readings goes from one sign
to the other as its adjustment
crosses this range, regardless
of the other adjustment. Even at
N=1,000,000, the closest edge
margin exceeds **.0002238/N²**.
The [continuity argument](PLAN.md#the-match-is-exact)
forces an interior choice where
both differences vanish at once.
It proves existence without
computing the exact settings.

Look also at 180°. The very same
waves must differ there by more
than 1.16/N². The agreement is
specific to the three-camera grid.

## Verification

Both calculations confirmed the
eight [derivative checks](tests.csv)
and all three sets of edge bounds.
All forecasts passed. One method
bounds polynomials between samples
by subdivision. The other computes
the harmonics and bounds what a
fine mesh could miss. Both cover
the full ring and the allowed
adjustments.

    python run.py 475
    python -B experiments/475-zero/check.py --details
