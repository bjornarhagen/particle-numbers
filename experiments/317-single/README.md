# 317 · One release can test a sum

**With a specially prepared ring, a single light can answer whether a+b=c.** The three inputs are waves that turn uniformly a, b and c times. Their starting directions are unknown. The counts may be positive, negative, zero or equal. The light measures power after combining the arrows around the ring.

1. Fit eight copies of each input around the ring. Add one extra turn to the first pattern, three to the second and four to the third.
2. Give each pattern amplitude 1/3. Add them and launch once under the nonlinear equation of [156](../156-persist/), with velocity −1/4 times the starting field.
3. Collect the average arrow at time 1/16. Say yes if its length exceeds 11 millionths. A detector can measure its squared length directly, with threshold 121×10⁻¹².

For three plus four equals seven, the prepared waves have 25, 35 and 60 turns. The equation mixes the waves. One product turns 25+35−60 times, so all its arrows point the same way and survive averaging. In general that product turns 8(a+b−c) times. All the other linear and cubic terms rotate a nonzero number of times and disappear from the average of the first response. The [proof](PLAN.md#spatial-phase-shifts) bounds the remaining corrections. The same threshold works at any time from 1/20 through 1/16, even over an exposure inside that window.

## What the eight copies buy

[314](../314-add/) controlled the unwanted products by changing the phase settings across eight launches. Here we use eight sections of the circle. A single launch suffices and the final power reading needs no external phase reference.

Fewer repetitions fail for every choice of fixed extra turns in this family of threshold tests at time 1/16. With seven copies and the same extra turns, the false statement −1 + −1 = −1 gives a stronger signal than the true 40 + 56 = 96. The prepared counts are −6, −4 and −3 on the false input. Doubling the last gives the first, letting an unwanted product through.

| [Control](controls.csv) | Correct answer | Average arrow length in millionths |
| --- | --- | ---: |
| Seven copies, −1 + −1 = −1 | No | 70.41 |
| Seven copies, 40 + 56 = 96 | Yes | 37.22 |
| Eight copies, 0 + 0 = −1, eight full pixels | No | 0.023 |
| Same launch, eight points | No | 140.70 |

Each full pixel averages the arrows over one eighth of the ring. Combine these eight complex averages **before** measuring power. Using only the left endpoints misses the rotation between them. Here a pattern with eight turns looks constant. Measuring local intensity first also loses phase information.

## Cost and checks

Copying preserves a small ripple in the input exactly eight times. That repetition helps the unwanted products cancel. A small uniform error added after preparation can go directly into the measured average. One [sufficient error budget](PLAN.md#distortions-and-pixels-at-q8) allows RMS angular errors up to 1/512 radian per input before copying, but only 0.8 millionths of arbitrary amplitude error after copying. It also allows a repeating gap covering 0.1% of each pixel after gain correction and 40×10⁻¹² of additional power error.

The preparation now needs eight times the original spatial frequencies plus the extra turns. Gradient energy and the resolution needed to prepare the inputs grow with the counts. For given integers add and compare directly. For supplied complex fields that can be multiplied pointwise, one can form the desired product and average it without waiting for nonlinear motion.

Run `python run.py 317` or `python -B experiments/317-single/check.py --details`. The [driver](single.py) and [checker](check.py) use different time integrators. All [64 readings](tags.csv) and six controls passed the [planned tests](PLAN.md#tests-before-scoring). The simulation checks finite examples. The guarantee for all counts follows from the proof.
