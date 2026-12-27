# 303 · Why a sixth of a lap matters

**Move the square detector forward a sixth of a lap and its last
two answers go wrong. Move it backward a sixth and every answer
is right.** This holds with enough modes at the critical radius
of [297](../297-square/). The sign convention is a reference
mode k with spatial phase +2πkx, where x is position in turns.

At 128 modes the detector covers the integers from 1 through
16,384. It calls an input square if its scaled reading exceeds
2/π, about .636620.

| Fixed camera position | 16,384 | 16,383 | Wrong answers in the full range |
| --- | ---: | ---: | ---: |
| Origin | .641112 | .632124 | 0 |
| −1/6 turn | .636713 | .636528 | 0 |
| +1/6 turn | .636607 | .636634 | 2 |
| +1/4 turn | .636197 | .637045 | 2 |

## Why these two counts?

Use M modes, prepared with the same starting direction at
the origin, and radius M²/√2. The fastest mode turns at almost
M²−1/2 cycles per scan. Compare that motion to the input.
At either M² or M²−1 turns the relative arrow travels almost
half a circle. Both give an average length close to 2/π.
Every lower square is better separated from its neighbor.

The other modes can supply the deciding difference.
Moving the camera by x turns adds a relative phase of
−2πlx to the mode l places below the top. At input M²
and fixed small l, its contribution along the top arrow
is about

    cos(2πlx) / (2πM l).

At the origin these terms reinforce one another. Away from
the origin the cosines can have either sign. The [proof](PLAN.md)
sums their effect and checks the lower counts too.

## Where the camera can go

Give a correct reading a positive margin equal to its distance
from the threshold. Give an incorrect reading a negative margin.
Multiply each margin by 2πM to get G. For the last two inputs
at any fixed nonzero location, G approaches

    −log(2 |sin(πx)|).

This changes sign one sixth of a lap to either side of zero.
At exactly those two positions the leading term vanishes.
A smaller effect, due partly to the phase lag of the lower
modes, decides the answers. It shifts the usable interval
by **−1/M** turns. To first order the center is −1/M and
the half-width is 1/6 plus about .677/M. This describes a
single camera held still throughout the exposure.

These margins shrink in the original reading. Even at the
origin the scaled length clears the threshold by only about
log(M)/(2πM) for the last pair at large M. This analysis
assumes exact amplitudes, times and starting phases.

## Tests near the edges

All [35 full sweeps](offsets.csv) gave the predicted decisions
where specified. The controls at small M show why a size
condition matters. At +1/6 the last two decisions were both
right at eight modes. Only 255 was wrong at sixteen. Both
were wrong at 32, 64 and 128. At M=128 the two G readings
came within 1.24 of log M at zero and within .027 of the
formula at +1/8.

For the **24 extra tests** take just the last pair. In each
direction go 1/6+v/M turns from the shifted center −1/M.

| M | v=0 | v=.65 | v=.69 | v=.72 |
| --- | --- | --- | --- | --- |
| 256 | Both right | Both right | Both right | Wrong on M²−1 |
| 1,024 | Both right | Both right | Wrong on M²−1 | Both wrong |
| 4,096 | Both right | Both right | Wrong on M²−1 | Both wrong |

Both directions gave the same table. The predictions for these
decisions started at 1,024. The largest error in the approximation
to M times G at M=4,096 was below .00741, within the planned .05.

Run `python run.py 303` and
`python -B experiments/303-edge/check.py --details`.
The independent check iterates the frequency equation and
uses the top mode for the phase origin. The table gives x as
a fraction of a turn. The column `other_margin` excludes the
last two inputs and is empty when only those two were tested.
