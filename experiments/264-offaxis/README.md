# 264 · Three independent axes can miss a turn on a fourth

**For any three fixed measurement axes spanning space and any other target normal, the phase can wind twice or not at all with exactly the same readings.** The observer knows all five angular momentum probabilities on each measured axis. The states are pure d orbitals. Their phases are defined everywhere on the target great circle.

## A pair you can check directly

Measure along x, y and z. Look for the turn on x+2y+z=0. Use

    f₊ = 2xy + (z²−x²)/2 + i(x²−y²),
    f₋ = 2xy − (z²−x²)/2 + i(x²−y²).

Reflection in x followed by complex conjugation and an overall minus takes f₊ to f₋. This preserves every reading along y and z. Reflection and conjugation each reverse the sign of the angular frequency, reversing it twice. Using y in place of x gives the equality along x. Normalize both fields by the same constant.

On the target plane there are only two lines where the imaginary part vanishes. Before normalization the real values on representatives are

| Point | f₊ | f₋ |
| --- | ---: | ---: |
| (1,1,−3) | 6 | −2 |
| (1,−1,1) | −2 | −2 |

Moving these points onto the sphere keeps the signs. The complex trace is an ellipse drawn twice. Opposite signs put zero inside, so f₊ turns twice. Both crossings for f₋ are to the left of zero, so f₋ makes no net turn.

## Exceptional cases

The [general argument](PLAN.md) chooses two of the measured axes to define a reflection plane. This settles an entire plane of readings. The third measurement needs extra care. For most targets the same pair as above works with a change of coefficient and axes.

At a target proportional to (3,4,5) that recipe can put a zero on the circle. The [tilted family](PLAN.md#the-other-targets) from 261 supplies the missing cases. Its hardest test here needed seven halvings of one coefficient. One exceptional direction is the reflection of the third measured axis itself. Then the example of [261](../261-outcomes/) works with the answers exchanged.

The [60 constructions](cases.csv) passed all 240 comparisons in both implementations. Each included one extra axis in the reflection plane. All 62 [controls](controls.csv) passed, including both deliberate failures of the first recipe. The cases file gives one row of common unnormalized weights per axis. Divide each split by √(gN), where g is the last entry of the metric and N the squared length of that axis as given in [the plan](PLAN.md#exact-challenges). The split is the positive-frequency weight minus the negative one. Divide all weights by the sum of the zero and the two pair sums to recover probabilities. The left and right columns give the discriminants in the specified plane basis. Their signs determine winding magnitudes.

Run `python run.py 264` and `python -B experiments/264-offaxis/check.py --details`. The [driver](offaxis.py) uses rotated frames. The [checker](check.py) computes projections and angular momentum directly from the two real matrices. Coplanar measurement axes are a [separate case](../265-coplanar/). These results concern fixed axes and exact probabilities.
