# 458 · A brightness picture can tell us where to look

**Look at opposite sites together.** We can locate the two
places where a sine ripple gives the arriving waves the same
phase shift. Near a bright return they have the largest
opposite-pair **average**. At other times in the same family
they can have the smallest average. A third case needs the
**difference** between the two readings.

Keep the [rippled launch and observation time of 456](../456-ripple/).
We assume one sine ripple with unknown orientation, initial
height δ between zero and 1/4 radian, excluding zero, and at
least a million turns. These results use the full nonlinear
wave. We measure brightness in units of the original cutoff.

## One count changed by two, then by four

Use a ripple height of 1/8 radian. In this [example](tests.csv)
we rotate the ripple by 60°. The search does not know this.
The equal-phase sites are at 30° and 210°.

| Initial turns | What singles out the pair | Brightness readings |
| ---: | --- | ---: |
| 1,346,269 | Largest pair average | 90 |
| 1,346,271 | Equal brightness within the pair | 46 |
| 1,346,273 | Smallest pair average | 90 |

All three searches find the first site within .000008°.
They use an upper limit of 2,097,152 turns, and the other site
is exactly opposite. These are [certified search paths](PLAN.md#checks-before-scoring)
from the equation and its symmetries. We did not simulate a
million oscillations.

## Why the pair matters

[457](../457-nodes/) explains why the most luminous **single**
site can be misleading. A sine ripple can compensate for a
timing mismatch and create a bright spot. At the opposite
position the ripple contributes the opposite shift.

To see how the pair helps, start at a peak of the initial
ripple. Walking around the ring towards its trough changes
the difference between the two arriving phases. At the peak
and trough that difference is zero. Halfway between them its
magnitude is largest.

The exact wave has a reflection symmetry in brightness.
The [derivative estimates](PLAN.md#controlling-the-derivatives)
also rule out extra peaks of the pair average between these
axes when we use the average. When we use the difference
they rule out any other zero between the wanted sites.

## How to search

1. Take one opposite pair. If its average is at least .4
   away from .5, use averages. Above .5 seek the maximum.
   Below .5 seek the minimum. Otherwise use differences.
2. For averages, compare pairs a further 45° to the left
   and right of a trial position. For differences, compare
   the two members of the trial pair itself.
3. Use the sign to cut the remaining angle interval in half.
   If the comparison gets too close to call, the search is
   already near an axis. With averages we make one more
   comparison a quarter turn away to select the correct axis.

For an upper count N, at most **10+4⌈log₂ N⌉** brightness
readings suffice to get within 1/N radian of both sites.
This needs exact camera positions, access to the same frozen
picture and errors at most δ²/(64N) per reading. For the
examples we allowed δ²/(1024N) to certify each particular
search path. A known positive lower bound on δ can stand in
for its value when setting precision. The readings locate the
pair. Deciding on Fibonacci membership at that pair is a
separate measurement with its own precision requirement.

## Checks

Both calculations agreed on the six [carrier phases](controls.csv)
and 72 [searches](tests.csv). All predictions passed. The
searches took 2 through 138 readings. For N=2^q and ripple
orientation πu/v, angle is in units of π/(4N) reduced modulo
π and error in units of π/(4Nv). Use the project root.

    python run.py 458
    python -B experiments/458-compass/check.py --details
