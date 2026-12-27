# 424 · The speed limit for a single light

With 400 equally spaced samples, the
limit is **1.153818738705621… turns
per lap of speed error**. We can get
as close to it as we like with a single
lamp that checks the total brightness
after successive sweeps. At the limit
itself, only the instrument that keeps
the frequencies separate still works
among these two designs. It needs exact
settings there.

As before, speed means the rate of
turning as we walk around a frozen
ring. Each wave turns strictly forward,
the starting angle is unknown and the
speed can vary smoothly within the
allowance. The lamp must give the
right prime label for every count
from 1 through 100 and every such
wave.

## Why is there a limit?

Imagine trying to recognize a wave
with seven turns by checking how
strongly it matches seven steady
turns. Speed it up for half a lap and
slow it down for the other half. This
weakens the match.

Now start with four turns. Give the
wave exactly the speed of a five-turn
wave over part of the lap. Use the
slowest allowed speed for the rest.
Five is prime. This false match can
get surprisingly strong.

The two changes have sharp corners.
Smooth changes can approach their
readings as closely as desired. At
a speed allowance of 1.15, we get
these [limits](turns.csv) on the
400 samples.

| Comparison | Amplitude |
| --- | ---: |
| Weakest true match, approached at seven | .538272 |
| Strongest false match, approached at four | .534884 |
| Threshold halfway between them | .536578 |

The [proof](PLAN.md#exactly-how-small-can-the-center-get)
bounds **every** input. It gives the
exact speed where the two limits
meet, closing the interval left by
[411](../411-filter/). The best false
match uses a [carefully placed change
of speed](PLAN.md#a-centered-ramp).
At the critical speed, 186 of the
400 sites fall on its ramp of relative
angle.

As the number J of samples grows,
the [critical speed allowance](levels.csv)
approaches 1.153835302179891…, the
value for a continuous scan. The
shortfall is about 2.645/J² for
large J.

## How does the single lamp work?

Keep the [filter of 418](../418-polynomial/).
It preserves the prime frequencies
and at least halves the amplitudes of
the nonprime ones through 100.

1. Divide the filtered wave by the
   exact halfway threshold.
2. If its mean brightness exceeds
   nine, report prime.
3. Otherwise combine the wave with
   itself as in [421](../421-power/).
   This step, called convolution,
   squares every frequency amplitude.
   Check the brightness again.
4. After the prescribed number of
   steps, report nonprime if the lamp
   never fired.

At a prime the true amplitude starts
above one and grows. At a nonprime
all amplitudes start below one. This
leaves room for errors, even an error
of one in each brightness report.

Why does this method fail at the
endpoint? There the strongest match
at four can nearly equal the weakest
one at seven. And the other frequencies
at four contribute **more** brightness
than those at seven after any fixed
number of steps. For any finite list
of tests we can get close enough
to defeat every threshold on it.
Separate channels still work because
a smooth input at seven can never
attain its exact lower bound.

## Work and precision

Use the brighter reference of 418.
The first 21 convolutions filter the
wave. Here are the [extra steps and
total direct product counts](turns.csv).
The last two rows use the critical
speed rounded down to 15 decimals
minus the indicated amount.

| Speed allowance | Extra steps sufficient | Total complex products |
| --- | ---: | ---: |
| 1.13 | 11 | 5,120,800 |
| 1.15 | 13 | 5,440,800 |
| Limit minus 1/400² | 23 | 7,040,800 |
| Limit minus 1/400⁴ | 40 | 9,760,800 |

At 1.15 the seven-turn example first
clears nine after nine extra steps in
the limit without errors. The 13 steps
cover all allowed inputs and errors.
The calculation permits position errors
of 2⁻²² laps, a [joint filter error
allowance](PLAN.md#precision-and-cost-for-7)
of 2⁻²² and an added root mean square
error of 2⁻¹² in each extra convolution.
The last row needs 49, 49 and 38 bits
respectively under the same budgets.
The scalar gains are exact.

In that last row **at least 27 extra
steps** are necessary with reading
error one and root mean square amplitude
at most 11 at every test. This covers
any gains and thresholds chosen in
advance with the same stopping rule.
As the gap to the critical speed shrinks,
the [lower and upper bounds](PLAN.md#the-cost-of-a-fixed-readout-tolerance)
both grow by about one step per halving,
up to a bounded total difference.
The specific step counts in the table
are sufficient, with no claim that
each is minimal.

If the count can be read directly,
the 100 separate channels on the raw
wave already identify it. This costs
40,000 complex products and allows
ordinary arithmetic on that count.

## Checks

The [driver](threshold.py) uses
formulas for the two limiting waves.
The [checker](check.py) sums their
sampled phases directly. All 228 tests
passed on four speed levels and sixteen
schedules. The [proof](PLAN.md) gives
the guarantees between test points.
These are mathematical predictions
for the stated instruments.

From the project root use standard Python.

```sh
python run.py 424
python -B experiments/424-threshold/check.py --details
```
