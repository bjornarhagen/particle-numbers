# 213 · A reflected pair splits as soon as the cosine enters

**A single instant can hide two one-turn changes.** With θ=x/4 use [156's damped wave](../156-persist/) starting at one and set the initial velocity to

    i [2 sin θ + (5/4) sin(2θ) + c cos θ].

At c=0, two reflected positions on either side of x=0 hit zero at the same time, between 3.94000 and 3.94020. Both lower the winding. The next crossing is at x=0, between 4.22028 and 4.22036, and raises it. Thus the available windings in order are **0 → −2 → −1**.

When 0<|c|≤2⁻⁴⁴, the first two crossings occur at distinct times. The sequence becomes **0 → −1 → −2 → −1**. The first interval of winding −1 lasts between .818|c| and .837|c| time units. That interval may be too short for a given sampling rate. The final winding persists forever for every |c|≤2⁻⁴⁴.

## Why the order changes

Reflecting x and conjugating the field changes the sign of c. At c=0 the solution therefore has the same symmetry. Reflection and conjugation each reverse orientation, giving the same orientation for the two related events. They share one time.

Breaking symmetry permits a split. A [separate response test](PLAN.md#a-finite-time-and-position-test) proves that it actually happens. The [intervals below](events.csv) bound the time and position changes divided by c relative to c=0 for the whole nonzero range, rounded outward. They also enclose the derivatives at zero.

| Event | Time response | Position response |
|---|---:|---:|
| Right | (−.419,−.409) | (−.751,−.737) |
| Left | (.409,.419) | (−.751,−.737) |
| Center | (−.00044,.00044) | (−2.062,−2.051) |

Thus for positive c the right event occurs first, and for negative c the left event occurs first. Reflection forces the central time derivative at zero to vanish exactly. The bounds on the duration above use the more precise [gap calculation](controls.csv).

The cosine adds purely imaginary initial velocity. During the evolution it also changes the real part of the field. Discarding that real response in the right-event test gives a time response between −.089 and −.084 for the 1/10000 square. All four such artificial comparisons missed the planned full-response range (−.60,−.25).

## What the checks cover

The [chart tests](boxes.csv) left no unresolved rectangles. They exclude any further zeros and certify a shared sign for all possible zeros within each of the two time windows. The [winding counts](controls.csv) give exactly two negative events in the first window and one positive event in the second. At time 13 the energy bound is below .922, sufficient for [permanent protection](../156-persist/). The location test passes for all five central squares and four right squares. The smallest proposed right square fails its self-mapping test. The displacement from the chosen center costs more than the bound allows. Its narrower estimates cannot be used.

[Study 203](../203-packet/) verified the same sequence of four windings separately at c=1/4, where the intervening times become easier to observe. These two results leave the amplitudes between the tested ranges open.

The first driver inherited 203's nonzero cosine coefficient at modes ±1 and immediately failed the real-coefficient assertion before scoring. The corrected driver explicitly initializes all four planned real coefficients and uses no inherited cosine. The independent checker already started from those coefficients.

Run `python run.py 213` to regenerate. Use `python -B experiments/213-symmetry/check.py --replay --details` to regenerate the fields and verify the [step](steps.csv) and [tangent](tangent.csv) residuals, all rectangles, counts and local tests independently. Without `--replay` the audit relies on stored intermediate data.
