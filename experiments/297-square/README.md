# 297 · A fixed wave that recognizes squares

**One reference can recognize every square from 1 to 64.**
The unknown number must arrive as a wave that turns at a steady
rate. We need one complete lap and four brightness averages.
The same idea works through M² with M reference modes in the
quadratic wave model of [27](../27-revivals/).

## Try 49 and 48

Start eight waves, with one through eight turns around the
reference ring. Watch their sum at one position. In this model
their arrows rotate in time at these rates in turns per cycle.

    1    4    9    16    25    36    49    64

Scan the incoming ring once in the same sense. Watch the
reference arrows **relative to the incoming arrow**.

* **49** keeps pace with mode seven. That arrow sits still in
  the comparison. Each other arrow makes a whole number of
  rotations, so its average is zero. One arrow remains.
* **48** drifts a full turn relative to mode seven. Now every
  arrow averages to zero.

We supply eight consecutive modes. The wave equation sets their
rates. If we change the rate law to one through eight, the same
instrument lights up for one through eight.

## How to read it without knowing the starting angle

Keep the reference power fixed by dividing the sum by √8.
Add the incoming arrow to the reference. Repeat with that arrow
rotated by a quarter turn, half a turn and three quarters. For
each setting average the squared length over a full cycle.

Subtract opposite readings in pairs and divide each difference
by four. They are the two coordinates of the surviving average.
An unknown starting angle rotates the result. Read its length
and multiply by √8. In the ideal example that gives **1 for
49 and 0 for 48**. We use a threshold of 2/π, about .637, to
allow for the finite radius comparison.

## Why a half turn matters

In the [finite radius model](../27-revivals/) the higher modes
rotate too slowly to give exact squares. Suppose the radius is
R=c M². As M grows, the top mode falls behind by 1/(4c²)
turns in a cycle. A half-turn sweep has average length 2/π.
At that lag the top mode alone responds equally strongly to the
last square and its neighbor below.

* For **c>1/√2** the threshold works for every set of starting
  phases once M is sufficiently large. For c=1 and M≥32 we
  proved at least .09 clearance in the scaled reading.
* For **c<1/√2** a nonsquare eventually scores above the last
  square. No common threshold calling larger values square
  can work then.
* **At equality** the smaller modes can decide the result.
  Starting just the top arrow backward eventually makes both
  endpoint decisions wrong. The [proof](PLAN.md) controls the
  interference from all the other modes.

| M=64, radius ratio c | Top arrow | At 4,096 | At 4,095 | False lights | Missed squares |
| --- | --- | ---: | ---: | ---: | ---: |
| Quadratic limit | Aligned | 1 | 0 | 0 | 0 |
| 1 | Aligned | .9053 | .2951 | 0 | 0 |
| 1/√2 | Aligned | .6440 | .6293 | 0 | 0 |
| 1/√2 | Reversed | .6296 | .6437 | 1 | 1 |
| 1/2 | Aligned | .0045 | .9990 | 11 | 11 |

The [full comparison](radius.csv) tried every input for M=8,16,
32 and 64. At equality the two errors appeared even at eight
with the last arrow reversed. Aligned phases worked at all four
sizes. At half the M² radius there were 2, 3, 6 and 11 misses
and as many false lights for either phase choice. All planned
predictions passed. Success at the four aligned critical sizes
leaves larger sizes open.

## Costs and checks

* The reference needs M modes. Its peak brightness can reach
  M. Before the final scaling the ideal length gap is 1/√M.
  The midpoint threshold tolerates errors strictly below half
  that gap. This is best for a single overlap with a reference
  of unit integrated power and a rule calling larger lengths
  square. The 2/π threshold gives up some of that ideal margin.
* Exact equally spaced digital sampling of the quadratic case
  needs **M²−1 times** per cycle for aligned modes and **M²**
  for arbitrary reference phases. With one fewer than M², one
  turn and M² turns agree at every sample. Both are squares.
  A reversed top mode can erase both signals. The
  [sample checks](samples.csv) cover M from two through 32.
* In the original time units the finite-radius comparison lasts
  4πR². The receiver needs a constant-speed scan and a stable
  phase between channels. Given an ordinary integer, simply
  square its integer square root and compare. No computational
  advantage or physical implementation follows from the model.

Run `python run.py 297` and
`python -B experiments/297-square/check.py --details`.
The driver integrates relative arrows. The checker uses the
four brightnesses with a different input phase. Its initial
margin check assumed that the nearer part of the nonsquare
bound was larger than the farther one. The proof and driver
used the maximum of both. Correcting that comparison in the
checker confirmed the .09 bound and all 118 saved rows without
changing the tables.
