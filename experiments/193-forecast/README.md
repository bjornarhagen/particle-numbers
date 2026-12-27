# 193 · Thirteen short measurements predict a turn

**For the grouped launches of [148](../148-mixed/) the winding
at every tick through 2,100 can be predicted from thirteen numbers.**
Each can have a separate error strictly below 1/(300n), where n is
the number of slots. With windows up to ten slots wide this is
sharp at every n≥69. At equality even the last winding can be
ambiguous. Windows up to nine slots wide fail with perfect precision.

The same sharp bound survives *all* the extra paired measurements
through width floor(2n/3) at 137 slots and every n≥671. Those extra
measurements help with one example at 69 slots. We do not know the
sharp bound with wider windows at that length.

## What the thirteen numbers measure

A group contains three marks at offsets 0,2,6 for a forward group
or 0,4,6 for a backward one. Neighboring group starts must be 11
through 18 slots apart around the ring. Each mark excites a wave
as in 148. Keep the grid, launch amplitude and dynamics fixed.
The only uncertainty here is in reading the input mask.

Count the marks hᵢ(s) in the last s slots up to and including i.
For each pair of widths take the average of

    [hᵢ(s)/s]² [hᵢ(t)/t]

over all n endpoints. The two windows **end together**. Use these
pairs, with the longer width first.

| Short width | Long widths | Purpose |
| --- | --- | --- |
| 1 | 1 | Number of marks |
| 1 | 6 through 10 | Count pairs and triples reaching both ends |
| s−2 | 8,9,10 | Separate pairs from triples |
| 3 | 7 through 10 | Locate a mark near the right endpoint |

The [proof and decoding rule](PLAN.md#undoing-the-averages) expand
each product and subtract counts already known from smaller widths.
The remaining counts are integers. Some are known modulo six or
modulo two before reading the next number. This makes accurate
rounding possible. The tight step is (10,3). After undoing the
average, the error is then below one and the possible answers
are two apart.

Let c_d count triples of marks at offsets (0,2,d) minus those at
(0,d−2,d). Recovery gives c₆,c₇,c₈,c₉. These weight four winding
histories already proved in 148. At tick 2,100 the answer reduces
to c₆+c₈+c₉. No new wave simulation is used here. The transfer
to a wave depends on the proof and replay of 148.

## Why more precision can be wasted

At 137 slots the two mirrors in [the test](bounds.csv) reach
**−1 and +1**. All their measurements agree up to width nine.
The maximum difference, 1/20,550, occurs at (10,3). Thus a
measurement at the midpoint can come from either ring under
an error bound of 1/41,100. The spacing 12 opposite the central
13 in this example admits shorter triples, but the two rings are
identical there. Those extra triples do not distinguish them.

Compare recovering *every* triple count on an unrestricted ring
using [172](../172-precision/). At 137 slots that needs a bound
strictly below 1/51,052,365. The forecast tolerates more than a
thousand times that error. At 1,000,003 slots the ratio is over
10¹⁴. The improvement uses both a narrower question and a known
family of inputs. Primality is unnecessary.

## Trying to break the limit with more measurements

In the [distance table](bounds.csv), distances are multiplied by n.
Columns X and Y give windings at tick 2,100. The first maximum in
order of (s,t) is listed for widths through ten, for the full range
and for widths above ten.

* At 69 slots, the pair in 148 reaches 0 versus 2. The distance
  times n increases from 1/150 at (10,3) to 11/576 at (24,1).
  We tried all 66 pairs of sign choices on the same gaps that tie
  through width nine and disagree at the last tick. None had a
  smaller full distance. The best row records the first such
  minimum in the enumeration.
* At 137,671,672 and 698 slots, every additional reading gives a
  smaller difference. The largest extra difference times n is
  1/242 at (11,4). For all n≥671 the [argument](PLAN.md#long-windows)
  uses the same local pattern through width 220. At greater widths
  centering the two count arrays cancels every term of degree below
  three by reflection. Only four marks move, bounding the remaining
  raw difference by 972, too small after division by s²t.
* In [272 tests](cases.csv) every one- and two-group pattern passed
  direct counting, with exact readings and three error patterns at
  99% of the limit. The [controls](controls.csv) test all 28 spacing
  adjustments in the long construction. The two entries after each
  length in those rows give the maximum sum of absolute count changes
  and 28 times the largest centered count magnitude. In both directions
  the decoder switched answers between 99% and 101% of the way to
  the midpoint. The final three rows compare the two denominators.

Run `python run.py 193` to regenerate. For the independent check
use `python -B experiments/193-forecast/check.py --details`.
