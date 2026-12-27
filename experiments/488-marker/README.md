# 488 · Two fading peaks give the Fibonacci label

**One camera can recognize a Fibonacci count without
reading a clock or counting the swings.** Keep two
successive peak heights as the wave fades past a
chosen brightness. Their difference tells us how
precisely to compare the higher peak with that level.

We use the [evenly wound launch of 452](../452-native/),
the same ring and inward push, and at least 100,000
starting turns. The camera watches raw brightness
continuously. The recording can speed up and slow
down while preserving the order of events.

## How to read the peaks

Use R=2½ and set an exact marker F by

    α = (3−√5)/2
    T = πRα
    F = exp(−T/2).

F is about .223. Use the exact expression in the
test. The golden angle enters through this setting.
In [452](../452-native/) we looked at time T.
Here the camera only needs F.

1. Wait for brightness to fall to .05. Then wait
   for .15 and back to .05. Record the maximum
   between .15 and the following .05.
2. Repeat from .15 onward. Stop at the first
   maximum below F. Call it l and the previous
   one h. Discard older peaks.
3. Report Fibonacci if the following score lies
   strictly between **.25 and .80**.

       F × (h−F) / (h−l)²

## Why both edges matter

Here are [bounds](tests.csv) with zero added bias.

| Turns | Score lies between | Answer |
| ---: | --- | --- |
| 121,393 | .640 and .641 | Yes |
| 242,786 | .982 and .983 | No |
| 196,418 | .412 and .413 | Yes |
| 392,836 | .071 and .072 | No |

The first and third counts are consecutive Fibonacci
terms. Doubling the first puts the score **too high**.
Doubling the second puts it **too low**.

A Fibonacci count makes the wave return very near
time T. The return can be slightly early or late.
That difference changes sign at each successive
Fibonacci term. The raw height still clears F in
both cases. For other counts, [an integer gap](../452-native/PLAN.md#why-fibonacci)
keeps every return farther away.

The [height calculation](PLAN.md#the-height-of-a-return)
accounts for the shift of a peak as brightness fades.
For a Fibonacci input the excess h−F shrinks like
the inverse square of the count. The spacing h−l
shrinks like its inverse. Squaring that spacing
lets us compare across scales without knowing n.
If the nearest return already lies below F, the
detector uses the previous swing for h. The
[proof](PLAN.md#why-fibonacci) covers both choices.

## What it costs

For n turns we allow absolute brightness errors
of .1/n². The guarantee needs finer measurements
as n increases and an exactly set marker. At
121,393 turns the allowed error is about
6.8 × 10⁻¹². The detector still watches through
46,369 returns even though it never keeps a tally.

Both programs agreed on 108 cases and 16 controls.
All 36 Fibonacci cases passed. All doubles and
triples were rejected. In 18 cases the high peak
came from the previous swing. Raising the constant
bias to ten times the allowed magnitude caused
eight errors in the [16 controls](controls.csv).
All forecasts passed. The checks use bounds on
the true peaks and skip earlier swings excluded
by the proof.

    python run.py 488
    python -B experiments/488-marker/check.py --details
