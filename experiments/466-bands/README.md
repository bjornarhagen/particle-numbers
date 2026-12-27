# 466 · A limit on ripple frequency helps

**If the starting angle contains only a known range
of ripple frequencies, a fixed number of cameras
can recognize Fibonacci counts.** For all sufficiently
large counts, 100 cameras per unit of maximum frequency
suffice. There is a steep cost in precision, and the
explicit count threshold is huge.

For example, allow any mixture of ripples with one,
two or three cycles around the ring. The result gives
300 equally spaced brightness readings at the
[same time as before](../457-nodes/). We can let
the amplitudes and directions change with the count.
The smoothness and size bounds of 457 still apply.
The frequency limit concerns the angle added at launch.
The evolving wave can contain higher frequencies.

## How could this work?

Near the Fibonacci flash we can think of each point
in the picture as showing a small timing error. Early
and late look alike. On its own, that symmetry gives
us a way to [hide differences between counts](../465-twins/).
Changing the sign of the error on just part of the
ring can change the average while keeping the same
squared error everywhere.

There is a catch. Curves built from a fixed number
of low frequencies cannot do that exactly. In the
[proof](PLAN.md#the-basic-reason), suppose two counts
give the same reports. After correcting a small
shift in the motion and taking a limit, the two
squared errors can differ only by a constant. Call
the two error curves u and v. Then

    (u−v)(u+v) = constant.

Each factor is a finite sum of sines and cosines,
possibly with a constant term. When two such curves
are multiplied, their highest frequencies add.
So for a nonzero constant product both curves have
to be constant. A zero product means one factor
vanishes everywhere. Both possibilities contradict
the known bounds on the average timing errors for
Fibonacci counts and other counts.

What makes this useful with imperfect readings is
that for a **fixed** highest frequency d, we can
also bound how close the product can come to a
constant. Increasing d changes those bounds.

## Try to fool the cameras

Start from the 220th Fibonacci term. Add two
ripples, one with two cycles and one with four.
Choose their strengths so the waves arriving at
the first camera have equal contributions to the
timing shift from the two ripples. Compare this
launch with twice the count and no ripple.

| Camera position | Scaled difference in brightness |
| ---: | ---: |
| 0°, 180° | Within the error budget of zero |
| 45° | About 2.175 |
| 90° | About 1.879 |

Write n for the Fibonacci count. Subtract the other
brightness from the Fibonacci brightness, both after
removing damping. Multiply by (n/2.5)². These offsets
follow from the wave equation without simulating
each turn.

The two opposite sites can give identical reports.
At 45° the four-cycle ripple reverses its effect
and the two-cycle one contributes zero shift.
At 90° they cancel. Both extra sites easily reveal
the difference for this pair.

## How costly is the guarantee?

Let N be the upper count. Each reading can have an
absolute error up to η/N² in units of the original
brightness cutoff. The [table](controls.csv) gives
conservative bounds. The last column uses N equal
to twice the listed Fibonacci term. A value b means
an error bound of 2⁻ᵇ fits.

| Highest frequency d | Sites | First Fibonacci index covered | b |
| ---: | ---: | ---: | ---: |
| 1 | 100 | 85 | 157 |
| 2 | 200 | 128 | 239 |
| 3 | 300 | 173 | 325 |
| 4 | 400 | 220 | 414 |
| 8 | 800 | 413 | 785 |

These numbers show how loose the general proof
can be. The [special one-cycle rule](../461-sixsites/)
uses only six sites and works from a million turns.
Our general [finite reader](PLAN.md#a-finite-reader)
searches a huge list of possible ripple coefficients.
It also assumes exact time, positions and arithmetic.

Both calculations agreed on [24 pairs](tests.csv)
and eight cost bounds. All forecasts passed.
The tests check inequalities and specific pairs,
including the timing shifts and bright sites above.
The reader's full search was not run.

    python run.py 466
    python -B experiments/466-bands/check.py --details
