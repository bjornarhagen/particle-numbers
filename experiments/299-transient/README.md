# 299 · Every turn count between two reliable readings

**A ring can show any prescribed integer at a chosen time
between two readings of −1.** This holds in the continuous
model of [293](../293-forecast/) for the times below. Even
knowing the first million frequencies of the starting velocity
exactly would leave that integer open.

Start at 1. Give the ring the vertical speed of [156](../156-persist/),

    2 sin(x/4) + sin(x/2),

plus a smooth change. Keep any fixed number of its lowest
frequencies, at least two, unchanged. The spatial integral of
the change can be as small as desired in the sense of 293.
The peak speed and energy can be very large.

Choose a sufficiently large integer k. Here is **one example**
of what the field can do.

| Time | Winding |
| --- | ---: |
| 8πk−4π | −1 |
| 8πk−2π+1 | +3 |
| 8πk | −1 |
| Every later positive multiple of 4π | −1 |

To get +3 add four counterclockwise loops to the original
clockwise one. To get −5 add four clockwise loops instead.
The same construction works for **any finite number** of
loops in either direction. Each choice can require a new
launch. The middle reading is well defined and persists on
some open interval around that time. The duration can be tiny.
The extreme counts imply at least one zero on either side
of the middle reading. The proof gives no starting k.

Each individual launch eventually keeps −1 continuously.
We make the pulses narrow **after** choosing the time,
the turn count and the number of frequencies to preserve.
No single launch can keep producing late surprises forever.

## How a vertical push makes extra loops

Pick a place where the original arrow points straight up.
Two narrow pulses arrive from opposite directions. Either one
can temporarily push the tip below zero on the vertical scale.
To make a loop we also need motion to the left and right as
we walk around the ring.

The wave pushes back with a force that depends on the square
of the arrow's length. That makes the horizontal slope depend
on the **square** of each arriving pulse. Its effect can differ
on the two incoming paths. When those two coefficients have
opposite signs we can make the tip move right below the origin
and left above it, or do the reverse. The loops can be extremely
narrow horizontally. The [proof](PLAN.md) checks that smoothing
the turns and removing the low frequencies from the change
preserve the count.

## Where the prediction failed

The [ray calculations](rays.csv) compare two weighted integrals
of the original wave. Matching signs give opposite coefficients
because the two pulses arrive from opposite sides. At index
32 the integrals lie in [.625727,.763048] and [1.666004,1.803325].
This proves the example in the table.

We also predicted that the integrals would stay positive at
all angles. **That prediction failed.** Among the 402 pairs
with positive grid index, 232 had both positive, 137 had
strictly opposite signs and 33 had at least one unresolved
sign. At index 256 the first lies in [−.766434,−.629113].
The second lies in [1.756220,1.893541]. The two-way construction
leaves this case open.

Run `python run.py 299` and
`python -B experiments/299-transient/check.py --details`.
Divide all columns after the index by one million. The
cell bounds extend to angles within 1/256 radian of the tested
angle l/128 and its opposite. D0 bounds integration error
and D1 bounds the slope of the midpoint approximation.
The independent check confirmed 403 pairs and 18 tests of
the loop geometry. The computation checks the original wave,
using the trajectory bounds of 156 and 168. Run their full
replays for those bounds. The new launches are an existence
proof with no numerical simulation of the fine pulses.
