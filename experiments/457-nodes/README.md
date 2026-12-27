# 457 · The Fibonacci flash survives at the right spot

**Look where the two incoming parts
of the wave have picked up the same
extra phase.** On the damped ring
of [452](../452-native/) one brightness
reading there still detects Fibonacci
counts from one million onward.
Simply looking for the brightest spot
can give a wrong answer.

This resolves the two sites that
[456](../456-ripple/) left open on
a ring with one sine ripple. We
also allow other smooth phase
changes, including cases where the
incoming slopes differ.

## Which spot?

Hold the camera at x. Trace back
in both directions a distance equal
to the observation time T, just
under three. At launch, compare
the **added** angles at x+T and x−T.
If they agree modulo a full turn,
we call x a node of the phase
difference. The wave can be bright
at this kind of node.

For instance, add a quarter radian
times sin(x/R) to the initial
angles. The nodes are a quarter
and three quarters of the way
around the ring. With an unknown
orientation we would still have
to locate them.

Use the radius R=2½ and the inward
push of 452. For n turns let k=n/R.
Keep every initial length one.
For a general ripple ψ, assume
it is smooth and periodic. The
first four spatial derivatives of
exp(iψ) must each have magnitude
at most ¼ in physical distance.

Measure brightness at T and divide
by the old threshold exp(−T/2).
Call this J. Even if the added
angles differ by up to **.5/n
radians**, the [proof](PLAN.md#the-same-gap-at-an-exact-node)
gives

| Starting count n≥1,000,000 | Scaled excess k²(J−1) |
| --- | ---: |
| Fibonacci | Above .5 |
| Other | Below −2.8 |

Only the sign is needed to decide.
The scaling shows how small the
actual brightness gap becomes.
We make no claim here about
smaller counts with a ripple.

## How a brighter spot fools us

Try the 35th Fibonacci term and
its double. Move a little away
from the node to compensate for
the count's timing error. Here
are [bounds on the scaled excess](tests.csv)
with the quarter-radian ripple.

| Count | Node | Shifted camera | Opposite the shifted camera | Two shifted readings averaged |
| ---: | ---: | ---: | ---: | ---: |
| 9,227,465 | .914 | 1.243 | −.071 | .586 |
| 18,454,930 | −3.860 | 1.243 | −19.170 | −8.964 |

These are rounded centers, with
error including rounding below
.023 on the first row and .012
on the second. Each row uses
its own [chosen shift](PLAN.md#when-a-brighter-point-fools-us).
Both shifted readings are above
threshold, so the brightest point
on each ring must be too. The
second count lies strictly between
consecutive Fibonacci terms.

For either count, the shift adds
an angle that brings the wave
closer to a length maximum. On
the opposite side the same shift
adds the opposite angle. The mean
loses this advantage.

## Why the node works

The two incoming parts dominate
at high counts. Just adding them
misses the small difference that
decides the answer. We kept two
more orders in the wave equation.
The cubic force generates a term
oscillating three times as fast.
It contributes to the brightness
at exactly the order of the flash.

At a node near a return, the
leading correction from unequal
slopes points sideways relative
to the wave. It changes the angle
without changing the length to
the order that decides the call.
Away from a return we can see
a brightness difference. The
[two-frequency ripple](controls.csv)
is provably dimmer than the pure
wave at 1,836,311,904 turns even
at its node. Both readings still
give the same label.

## What was checked

The [two calculations](PLAN.md#two-routes)
verified all 66 sine cases and
nine cases with unequal slopes.
The checker verified the algebra
of the field expansion too.
These calculations bound the
continuous wave without simulating
millions of oscillations.

All forecasts passed, including
**13 inconclusive bounds**. Nine
involve the opposite camera after
moving off a node. Four concern
the small change between the pure
and two-frequency waves. Every
node label in these tests was
resolved.

    python run.py 457
    python -B experiments/457-nodes/check.py --details
