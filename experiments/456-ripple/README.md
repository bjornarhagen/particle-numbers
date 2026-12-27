# 456 · A small ripple can erase the Fibonacci flash

**Every starting arrow still has length one. The number of
turns stays the same. Yet a Fibonacci count can look dark.**
This happens even with perfect timing and a perfect camera.

The [one-frame test](../452-native/) turns all the arrows
at a steady rate around the ring. Here we shift the starting
directions by a smooth sine wave that makes just one cycle
around the ring. We keep the radius, inward push, observation
time and brightness threshold from 452.

## Try a ripple of 1/8 radian

This means the initial direction changes by at most about
7.16°. Use a camera at the origin, with the ripple rising
through zero there. Also consider the average brightness
over the whole ring. Divide each reading by the original
brightness cutoff. A reading above one means Fibonacci.

All these counts are Fibonacci. Without the ripple they
read above one by [452](../452-native/).

| Initial count | Upper bound at camera | Upper bound on mean |
| ---: | ---: | ---: |
| 196,418 | 1.000796 | 1.007543 |
| 317,811 | **.995317** | 1.002067 |
| 514,229 | **.991942** | **.998689** |
| 832,040 | **.989856** | **.996605** |

At 317,811 the wrong answer is certain at the camera. At
514,229 even the mean gives the wrong answer. These are the
first **certified** misses in the tested sequence. An upper
bound above one leaves the answer open, so the first actual
miss could be earlier.

## Why it happens

At high counts two waves arrive from opposite sides. On the
perfect ring, at the chosen time, their arrows nearly agree
for a Fibonacci count. On the rippled ring they have picked
up different starting angles.

Our camera sits where that angle difference is largest. The
two starting points are the same distance to either side of
the camera. The ripple moves their arrows in opposite
directions. At a different camera a quarter lap away the two
changes agree. Our estimate gives no verdict there.

We used [an analytic error bound](PLAN.md#a-bound-uniform-in-position-and-phase)
on the full nonlinear motion. After removing damping, the
average of the two arriving arrows differs from the true
wave by at most 1,400 divided by the count for counts at
least 16,000. Thus a fixed angle mismatch eventually
outweighs the possible correction. The large counts need no
large simulation.

For **any** fixed ripple height δ between zero and 1/4
radian, excluding zero, the mean is below cutoff for every
count from 32,000/δ² onward. For any fixed set of m cameras
we can rotate the ripple once so all m read below cutoff
on every Fibonacci count from 32,000 m²/δ² onward.
These sufficient bounds can be conservative. They concern
the original threshold. A dark reading at all those sites
still leaves the rest of the spatial pattern available.

## An exact match with twice the count

This is a **deduction after the planned checks**. For a
single brightness, even changing the decision rule has a
limit. Consider **832,040** with a variable ripple and
**1,664,080** with none.

* The first starts above one at zero ripple. At 1/8 radian
  it reads below .997 at our camera and also in the mean.
* The second is between successive Fibonacci terms, so it
  reads below one by 452. It also reads **above .998**. To
  see this, write n for the first count and use the two-wave
  estimate for 2n. The phase error at n is at most 2/n,
  so doubling gives at most 4/n after removing multiples of
  π. Put g=1400/(2n). The normalized brightness of the
  second wave is at least

      1−(4/n)²−2g−g² > .998.

* The brightness varies continuously with ripple height.
  Therefore some intermediate height at the first count
  gives **exactly the same reading** as the second count.
  This holds separately for the camera and the mean. The
  two matching heights may differ.

For continuity, changing the ripple height by h changes the
initial arrow by at most |h| at every point. Subtract the
two integral equations in the [plan](PLAN.md#the-two-returning-waves).
The initial terms differ by at most (1+t)|h|. The same
Lipschitz estimate and iteration bound the field difference
through time three by 400|h|. This gives continuity of both
the camera reading and the mean.

The argument works for arbitrarily small positive δ≤1/4.
Take Fibonacci n≥32,000/δ². The count 2n is strictly
between the next two terms. In the bound above,
2g+g²<δ²/8 and (4/n)²<δ²/8. So the pure second reading
is above 1−δ²/4, while the first at height δ is below that
value, both in the mean and at the chosen camera. A rotation
of the ripple lets us target any **one** specified point.
This argument does not give a simultaneous exact match at
several cameras.

## Checks

We tested [87 bounds](tests.csv) at three ripple heights and
[12 controls](controls.csv) covering one through 16 cameras.
Both routes agreed. Every [forecast](PLAN.md#finite-certificates)
passed. The signed columns give lower bounds on one minus
the normalized brightness, rounded down in units of 10⁻¹⁸.
Positive values certify darkness. The node column stayed
inconclusive throughout.

The smallness assumption concerns the initial angle and its
variation. At very high counts the derivative of the complex
field difference can still be large. The launch winding is
unchanged. We impose no condition against zeros later in time.

Run from the project root.

    python run.py 456
    python -B experiments/456-ripple/check.py --details
