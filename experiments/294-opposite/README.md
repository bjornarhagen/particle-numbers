# 294 · Can opposite arrows still tell odd from even?

**Yes, if we know how unevenly the arrows can turn.** On a pure
wave, arrows halfway round from each other agree for an even count
and point opposite ways for an odd count. With some distortion one
pair can give the wrong answer while two pairs still settle it.

## Try two pairs

Read the angle you need to turn the first arrow to match the one
opposite. Keep the sign. A positive angle turns counterclockwise.

| Where the pair starts | Report | Angle when we follow the shorter steps |
| --- | ---: | ---: |
| Start | 60° | 60° |
| Quarter lap | −160° | 200° |
| Half lap | −60° | 300° |

The last row comes for free. It reverses the first pair.
To go from 60° to −160° the shorter way, turn forward 140°.
We have now reached 200°. Take another 100° forward to 300°.
Add the **first and last** angles in the right column. The sum
is 360°, one turn, so the winding is **odd**. The first pair
alone looks closer to agreement.

Why add? At a half lap the change in direction for an undistorted
wave would be n half turns. Distortion adds an error at the start
and subtracts that same error when the pair is reversed. Adding
cancels it. Starting a full turn higher would add two turns to
the sum, preserving the parity. This calculation works when each
step is known to be shorter than a half turn, including errors.

## What makes the guarantee possible?

Let B bound the root mean square variation of turning speed around
its average n. For example, turning one unit faster than average
on one half and one unit slower on the other gives B=1. This is a
bound we have to supply about the wave.

| Measurement | Exact readings guarantee parity for B below |
| --- | ---: |
| One opposite pair | 0.5 |
| Two equally spaced pairs | √2/2 ≈ 0.7071 |
| Mean of the cosines over all pairs | Between 0.84381997 and 0.84381998 |
| Three equally spaced pairs | √3/2 ≈ 0.8660 |

The two-pair example is possible with B below 0.68. Let the
deviation from 180° vary linearly from −120° through 20° to
120°, then repeat with opposite signs. Taking the arrow distortion
to be minus half this deviation gives the stated budget. The
example illustrates the rule after scoring.

For m equally spaced pairs the boundary is √m/2. Allow up to
η degrees of error in each **comparison**. Multiply that boundary
by 1−η/90 for 0≤η<90. All the boundaries are strict. At equality,
two counts of opposite parity can give identical reports. A
change hidden in the largest gap between pairs gives the
[counterexample](PLAN.md#prediction-for-any-fixed-set-of-pairs).
Equal spacing gives the best guarantee among fixed placements.

## What if we keep only one average?

Overlay the ring and a copy turned halfway round. Where the arrows
agree, their sum has brightness four. Where they oppose, it has
brightness zero. Subtract two from the mean brightness and divide
by two. The result lies between −1 and 1. Below the relevant
boundary a positive answer means even and a negative one odd.
This takes one number from a measurement covering the entire ring.

| Maximum additive error on that number | Boundary for B, rounded |
| ---: | ---: |
| 0 | 0.843820 |
| 1/8 | 0.765202 |
| 1/4 | 0.689400 |
| 1/2 | 0.537397 |

At B=0.85 an ordinary sine distortion still gives the correct
sign. An evenly rising and falling distortion does too. A different
smooth distortion already allows a tie. The hardest example
slows down near the ends of its swing like a pendulum. The
[proof](PLAN.md#prediction-for-one-spatial-average) optimizes
over all permitted distortions. It uses the same weighted distance
idea as [comparing two counts](../295-match/).

All [four intervals](thresholds.csv) and the planned sine signs
passed the independent check. On [39 combinations](controls.csv)
of spacing, number of pairs and error, all 624 tests at 99.9% of
the corresponding boundary gave the correct parity. The examples
test the calculation. The guarantees depend on the continuous
wave model, exact positions and the stated bound. They concern
one yes-or-no question and do not identify the full count.

Run `python run.py 294` and
`python -B experiments/294-opposite/check.py --details`.
The [driver](opposite.py) uses rational error bounds and the
[checker](check.py) independently sums exact series.
