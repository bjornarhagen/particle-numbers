# 235 · When can a ripple count turns?

**A moving ripple can reveal the initial winding without
knowing the strength of a local interaction.** The ring must
be uniform, the ripple symmetric about a known direction,
and the measured harmonic visible. A single image can still
give the same axis for two turns forward and two backward.

## How a standing wave moves

Start with a uniform wave making m turns. Add the same even
phase pattern for every m. In the one-dimensional model the
density at time τ equals the density from the zero-turn launch,
rotated by 2mτ. In physical units the angular rate is
mℏ/(mass × radius²). The [translation identity](PLAN.md#a-translated-density-even-for-strong-interactions)
works for any strength of the phase imprint and of an
angle-independent local density interaction, for as long as
the solutions exist smoothly.

Reflection keeps each angular harmonic of the zero-turn
density aligned with its initial axis. As the contrast of the
first harmonic reverses, the high end and low end exchange
places. If we cannot identify the high end in the reference
wave, we measure an axis modulo 180°. A reference at zero
flow with the same imprint can restore the direction. A
different control, repeating the test with a mirror image
of the imprint, recovers the axis even for asymmetric patterns.

An unknown angular offset in the imprint can imitate another
turn in a single full image. An angular force can even cancel
the initial rotation. And the contrast itself can vanish.
The [controls](PLAN.md#three-controls) give exact examples.

## One image or two?

[Kumar and colleagues](https://arxiv.org/pdf/1509.04759#page=8)
give a predicted angular rate of 1.25(7) degrees per millisecond
per turn. They report a
[histogram at 35.1 ms](https://arxiv.org/pdf/1509.04759#page=9)
from 614 preparations with −1, 0 or +1 turn. We used their
reported scale to ask a different question. If the rate could
be anywhere from 1.18 to 1.32 in those units and the first
harmonic were visible, how many turns could its axis distinguish?

| Possible turns | Minimum separation at 35.1 ms | Minimum separation with 17 and 35.1 ms |
| --- | ---: | ---: |
| −1 to +1 | 41.418° | 41.418° |
| −2 to +2 | 0° | 36.504° |
| −3 to +3 | 0° | 31.590° |
| −4 to +4 | 0° | 3.800° |
| −10 to +10 | 0° | 0° |

At 35.1 ms the nominal shift per turn is 43.875°. The axes
for ±2 turns are only 4.5° apart. A rate of 45° per turn
over that delay makes them coincide. An earlier reading
separates them. For any pair we take the larger of the two
angular differences, then minimize over pairs and the allowed
rates. With both images and at most two turns in either
direction, errors **below 18.252°** per axis still permit at
most one integer. Nine and ten turns can have the very same
angular speed under different allowed calibrations.

These are scenario calculations, with a constant rate for
each explanation. They give no probability of a correct
experimental assignment. Figure 4's caption and accompanying
text list opposite orders of the two flow signs in both the
preprint and the [published paper](https://doi.org/10.1088/1367-2630/18/2/025001).
We made no signed fit to those panels. The lines on the
figure show predictions.

## Would the earlier camera tests fit this experiment?

The public tables use a rounded model mass of 3.818 × 10⁻²⁶ kg. The nominal rate and the [mass of sodium](PLAN.md#compare-with-reported-scales)
imply an inner radius of about 11.25 μm. At that scale a
π/8 delay in [231](../231-kick/) corresponds to 36 ms.
The [measured decay time](https://arxiv.org/pdf/1509.04759#page=7)
of 25.6 ms leaves about a quarter of the initial envelope
after that delay. The reported 79.3 Hz oscillation exchanges
antinodes about every 6.3 ms. Fitting just the time offset
to the paper's six approximate peak times leaves a largest
residual of .81 ms. Using the full period between successive
alternating peaks would miss by over 16 ms.

The sharper limit is spatial. The [imprint optics](https://arxiv.org/pdf/1509.04759#page=6)
projected a mirror pitch of about .5 μm and had about 6 μm
full width at 1/e². For wave A the three-image bin design
of [234](../234-reference/) calls for a phase transition
just .000089 μm wide at this radius. Its five-image variant
widens this to 1.96 μm, still below that optical width.
These figures describe the projected potential. They do
not measure the density camera's resolution.

The experiment applied a potential for 2 ms, during which
a one-turn wave would rotate about 2.5° at the nominal rate.
It measured a radially integrated density in a nonuniform
ring. The free-clock calculation and instantaneous imprint
assumption are therefore scale comparisons only.

## Checks

[sound.py](sound.py) checks interval endpoints and every
possible bend and crossing in the angular discrepancy.
[check.py](check.py) instead intersects intervals of allowed
speeds and independently calculates the physical scales.

* [218 controls](controls.csv) cover angle gaps in degrees,
  clock periods in turns, mirror identities and the angular
  force. In the last rows the two results are the real
  slope and imaginary acceleration of the first harmonic.
* [18 comparisons](scales.csv) give the ring dimensions in
  μm, clock delays in ms and remaining decay fractions,
  then the fitted time offset and maximum error in ms for
  one or two half-periods per step.

Run `python run.py 235` to regenerate and
`python -B experiments/235-sound/check.py --details` to verify.
