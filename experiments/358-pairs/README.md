# 358 · Two local movies can hide a permanent turn

**One ring settles with no turn. The other settles
with one clockwise turn. Two short movies have the
same distribution on both rings.** You can put
the cameras any distance apart, even choosing the
second position after seeing the first movie.

With a third camera you can do better than chance
using just the initial velocities. This distinction
holds for the continuous damped wave of [156](../156-persist/).
Both rings start with every arrow at 1 and have
the same launch energy, velocity distribution
and power in every frequency.

## What the cameras can see

Split the ring of length 8π into 3N equal blocks,
with N a multiple of eight. Each block is either
marked or empty. All marks have the same pattern
of M pulses in the central half of the block,
for any positive integer M. Nothing distinguishes
the outer quarters from an empty block at launch.

Choose a hidden starting position uniformly.
All cameras use offsets from this same position.
They know both possible patterns and their
orientations. For a block width h, each movie
can show the field and velocity wherever the
incoming signals all came from **one interval
of width h/2** at launch. For example watch
an interval of width h/4 through time h/8.
The initial interval extends by h/8 on either
side because signals travel at speed one.

That interval can reveal at most one mark.
Given the position within a block, the movie
depends on just one bit. The two patterns agree
on all four ordered bit counts at every block
spacing. Even when the second spacing depends
on the first bit, the observer sees the same
distribution. With equally likely inputs, the
best score stays at **50%**. This also holds
for repeated pairs with a fresh independent
origin each time.

## How three readings help

Choose three offsets independently and uniformly
from 0 through 3N/8−1 blocks, allowing repeats.
At each offset inspect a launch interval of
width h/2 centered there. Report +1 if any
vertical velocity exceeds −6 and −1 otherwise.
Multiply the three reports. Guess pattern D
for +1 and C for −1.

The [score calculation](PLAN.md#how-one-more-observation-exposes-the-difference)
gives **over 50.28%** from N=2²¹ onward for
identifying the pattern. Even checking just
the center of each interval gives over 50.14%.
Half the time the three points land outside
all possible pulses together. With repeated
independent triples, the average product can
distinguish the patterns as reliably as desired.

## Why we know the final turns

Start with one set of marked blocks. Add two
shifted copies so that no marks overlap.
Reverse both shifts to get the second pattern.
This keeps every pair count. The [choice of
shifts and rounding](PLAN.md#choose-the-shifts-before-rounding-to-bits)
makes the two integrated velocities close to
those of two smooth launches studied earlier.

| Pattern | Smooth velocity before multiplying by i, up to a shift | Permanent turns |
| --- | --- | ---: |
| C | 2 sin(x/4) + cos(x/2) | 0 |
| D | 2 sin(x/4) + sin(x/2) | −1 |

The smooth outcomes use [167](../167-power/)
and [156](../156-persist/). For the binary
patterns, **N≥2¹²⁰ suffices** for the counts
in the table to hold forever from time 24.
This is a large sufficient size. The guaranteed
movie widths and durations shrink as N grows.

The pulses add considerable energy. Their
contributions to displacement nearly cancel
over long intervals. The [continuum proof](PLAN.md#transfer-the-permanent-counts)
bounds the field error and the remaining extra
energy separately. By time 24 the energy is
below .939 throughout a continuous change from
each smooth input to its pulsed version. No
arrow can then reach zero, so the winding agrees
with the smooth result.

## Finite checks

Run `python run.py 358` from the project root.
Run `python -B experiments/358-pairs/check.py --details`
to check the saved tables. Both use standard
Python. The checker integrates each cell using
trigonometric series and verifies each rounding
decision independently.

* All [seven mask pairs](masks.csv), from N=16
  through 1,024 in powers of two, agreed at all
  [6,096 spacings](windows.csv) in the ordinary
  and adaptive tests. Moving one mark broke
  the agreement at spacing one in every case.
* The [three-reading scores](bounds.csv) beat
  chance in every row. The predicted difference
  R_D−R_C was positive throughout the tests
  from N=64 and above 5/2 throughout those
  from N=256. All forecasts passed.
* For N≤64 both methods also counted every
  ordered triple with every starting position.
  Discarding any one report reduced the best
  score for each fixed triple to 50%.

These finite checks concern the observations.
The final turns of the seven small pairs remain
open.
