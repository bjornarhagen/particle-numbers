# 464 · When whole pictures have to differ

**The order of the counts matters.**
Put a Fibonacci count on one ring
and a larger count outside the
sequence on another. If they differ
by at least 200,000 turns and both
start at a million or more, the
Fibonacci ring must be brighter
somewhere in the picture. The two
launches can have different smooth
errors in their starting angles.

Keep the [clock, ring, push and
smoothness bounds of 457](../457-nodes/).
The picture is brightness J after
undoing the damping. We compare
every position at that one time.

## Try 2,178,309 turns

This is the 32nd Fibonacci number.
Try the three larger counts below.
None of them is Fibonacci. Write
n for the original count and d
for the increase. Here is what
[the height estimate](tests.csv)
guarantees somewhere on the ring.

| Added turns d | New count | Brightness difference |
| ---: | ---: | ---: |
| 121,393 | 2,299,702 | Bound inconclusive |
| 196,418 | 2,374,727 | Above 2.24 d/n³ |
| 832,040 | 3,010,349 | Above 7.59 d/n³ |

The general guarantee uses a
conservative cutoff. Here the
bound first turns positive at
163,802 added turns. This marks
the reach of the estimate. Smaller
offsets could still be distinguishable.

## Why order matters

Two returning parts of the wave
can arrive slightly early or late.
Account for the push and call the
remaining timing error the corrected
angle. Its sign matters little for
the length. Its **average** around
the ring is fixed by the count.

The smaller count has a higher
brightness ceiling. If its corrected
angle reaches zero it gets close
enough to that ceiling to stand out.
If it never reaches zero, the angle
must keep one sign. When the smaller
count is Fibonacci that makes even
its average **absolute** error small.
Matching the whole picture would
force the other ring to have too
small a timing error for its count.
The [proof](PLAN.md#when-there-is-no-zero)
uses a separate height comparison
when the larger count exceeds twice
the smaller one.

Reverse the order. The larger,
Fibonacci ring could have a small
average through cancellation of
positive and negative errors.
We show that a sufficiently close
match would **require** both signs
on that ring. This part of the
proof leaves such matches open.

## What if each ripple stays fixed?

Keep one added angle profile for
the Fibonacci counts and one for
the other counts as both grow.
In either order the pictures must
eventually differ. Multiply the
largest absolute difference by
(n/2.5)², where n is the smaller
count. The [lowest possible limiting
value](PLAN.md#two-fixed-profiles)
is about **.914370**.

Two perfectly smooth launches with
no added ripple attain this limit.
Use the Fibonacci term at an odd
index j and twice the term at index
2j. Even indices give about .939270.
Changing profiles with the counts
can evade the fixed-profile proof.

## Verification

Both calculations agreed on 120
offset cases and 20 [pure pairs](controls.csv).
All forecasts passed. Five bounds
overlap the midpoint between the
two limiting values, as predicted.
These are bounds from the wave
equation. They do not require
simulating individual turns.

The first driver run stopped before
writing tables. Its list ended at
index 102, while the check that the
last doubled count lies between
consecutive terms needs index 104.
We extended the list and reran
the unchanged tests. The independent
checker computes each term on demand.

    python run.py 464
    python -B experiments/464-heights/check.py --details
