# 325 · Why the stronger push arrives later

**At 719 turns the stronger push reached a reference length
0.00575 time units later. At twice the count the delay was
0.00287.** We predicted this gap from the launch, including
which side would be ahead. A small rightward bias explains
less than half of it in this example.

Use the [critical push](../315-tipping/) that sends the final
average arrow up as the count grows. Adjust the push in
opposite directions. The two averages grow roughly as mirror
images, heading up and right for the weaker push and up and
left for the stronger one. Their lengths agree to the first
two orders in [322](../322-drift/). A smaller difference
survives.

## Three contributions to the gap

1. At the central push, fast waves give the average a small
   extra component to the right. This helps the arrow headed
   right and holds back the one headed left.
2. The horizontal and vertical responses themselves change
   with the push. Allowing for this accounts for much of the
   remaining difference.
3. Part of the original rightward arrow is still present.
   It keeps shrinking as the two growing arrows take over.
   Its contribution to the time gap is larger at shorter
   reference lengths.

As in 322, use the width of the widest leading ripple as
one unit of length. It shrinks with time. The table shows
the delay to reach one unit, multiplied by the starting
turn count. The adjustment k means that the square of the
launch fraction changes by ±4k/n.

| Source of the predicted or measured delay | k=1/8 | k=1/2 |
| --- | ---: | ---: |
| Rightward bias alone | 1.447 | 1.953 |
| Bias and change of response | 1.820 | 3.705 |
| All three contributions | 1.928 | 4.140 |
| Simulation at 719 turns | 1.925 | 4.132 |
| Simulation at 1,438 turns | 1.926 | 4.133 |
| Simulation at 2,876 turns | 1.926 | 4.135 |

To test the third contribution separately we compared
the delays at 0.6 and 1.4 units. To leading order this
subtraction cancels the first two effects. At 2,876 turns
with k=1/2 the scaled difference was 1.004. The prediction
was 0.986. All six [paired tests](profiles.csv) met the
15% allowance.

## Back to the earlier miss

In [319](../319-switches/) we sometimes had to leave the
turn count undecided. At 509 turns, sample 5712, the
stronger push gave a larger margin for reporting 509 turns.
At that instant the two main ripples were nearly equally
wide. The shorter average arrow had more room inside its
ripple. Using the new calculation at that old sample predicts
a difference of 0.00315 in the normalized gap g. We had
measured about 0.00308. This is a retrospective comparison,
separate from the new tests. We still need the other ripples
and the safety margin to make an actual decision.

## What was checked?

The [calculation](PLAN.md) tracks the second correction
to the mean on fixed time intervals. To compare the two
pushes later, we rotate the growing directions into alignment
and subtract. Their largest common errors cancel. This
gives a limiting formula for the delay times n, the length
difference times n and the gap difference times n at wide
ripples.

The [slow coefficients](coefficients.csv) are numerical
estimates. We varied the input across three settings and
stopped the slow calculation at two times. These tests
cannot bound the entire critical interval or certify the
digits of a limit. The formulas use no fit to the waves.

Run `python run.py 325` and
`python -B experiments/325-asymmetry/check.py --details`.
The [driver](asymmetry.py) multiplies Fourier series.
The [checker](check.py) evaluates the products on a grid
of two angles. Separate wave solvers used 16 and 24 sites
per repeat. Their measured scaled delays differed by less
than 0.0005. All 189 [planned comparisons](PLAN.md#fresh-tests-before-scoring)
passed, with no unresolved cases. They share twelve wave
launches. The grid checks supply no rigorous error bound
for the continuous wave. The analysis gives no explicit
count at which its leading terms must dominate.
