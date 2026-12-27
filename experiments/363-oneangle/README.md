# 363 · Can one fixed look recognize Fibonacci numbers?

**One look can pick out every second Fibonacci term.
Two are needed to recognize the whole list.** This
holds for a camera with one fixed radius, position
and time that checks a finite set of angle or
brightness comparisons. We allow exact ties.
[348](../348-golden/) shows how two looks suffice.

The limit is sharp even if we allow some false
positives. Suppose the camera says yes on a fraction
of all positive counts that tends to zero. Then
it can accept at most half the Fibonacci list in
the limit. This restriction matters. Saying yes
to everything would accept the whole list.

## Try the half-list detector

Use the [rotating wave](../345-unitclock/) with
the origin arrow pointing right at launch. Set
the radius to 2/√5. Watch the origin after 5/4
scaled cycles. Say yes exactly when the arrow
points right again. Mixing it with a right-pointing
unit reference gives full brightness at this tie.

| Fibonacci index | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Count | 1 | 1 | 2 | 3 | 5 | 8 | 13 | 21 | 34 | 55 |
| Accepted | Yes | Yes | No | Yes | No | Yes | No | Yes | No | Yes |

The two ones are the same count. The arrow has
turned through 2−√(5n²+4) turns for a hidden
count n. The square root is an integer precisely
on the even-index list. At eight it is 18. At
thirteen the number under the root is 849, eight
more than 29². That near miss is typical of the
odd-index terms.

The same rule works for any positive integer h
in the recurrence starting with 0,1 and taking
h times the last term plus the preceding term.
Use D=h²+4 in place of five, including in the
radius and time. The [integer proof](PLAN.md#the-exceptional-radius)
uses the signed identity from 348.

## Why a different angle cannot fill the gaps

The decision can accept arcs of the circle and
individual points. If the long-run number of
turns per added count is rational, decisions
eventually repeat. A sparse yes answer then
dies out. If that number is irrational, the
directions fill the circle uniformly. Accepting
any arc of positive length would violate sparsity.
This leaves only finitely many exact directions.

Three visits to one direction impose an integer
constraint. The [elementary argument](PLAN.md#three-hits-cannot-stay-close-together)
shows that the curvature of the square root makes
three nearby hits impossible far enough along the
odd-index list. At most order log J of the first J
indices can be odd hits. The same holds for even
hits away from the special radius 2/√D.

A [further theorem on integer solutions](PLAN.md#a-stronger-conclusion-using-siegels-theorem)
even gives **only finitely many** hits on those
branches. We have no bound on the last one. At the
special radius a detector hitting infinitely many
even terms accepts a repeating pattern of even
indices, with at most finitely many extras.

An unrestricted decoder reading a single exact
direction could do more. At an irrational launch
position every count gives a different angle.
The finite comparisons above must work unchanged
as the range grows.

## How easily can a false count sneak in?

At the half-list setting a fixed angular tolerance
of 1/256 turn in either direction eventually accepts
one count in 128 on average. In the Fibonacci test
through 65,536 it accepted 12 true matches and
**507 extra counts**. The exact tie gave no extras.

Let E(M) be the closest approach to the target
by an unintended count through M. Accepting
distances strictly below E(M)/2 works even with
angular errors strictly below that same amount.
This allowance is sharp. The two possible arrows
can be moved to coincide at the midpoint if the
error budget is larger. The unmodified exact
tie itself tolerates no error.

For h=1,2,3,4,8 the allowance shrinks on the
scale 1/M. To see the variation with M let k
be the integer nearest to √(Dn²+4). The distance
in turns is

    |k²−Dn²−4| / (k+√(Dn²+4)).

The smallest positive numerator g is one for
h=1,3,4 and three for h=2,8. The [limiting lower
value](PLAN.md#angular-tolerance-on-the-exact-tie)
of M E(M) is g/(2√D). We guessed a count with
that numerator would win each finite range.
**It lost in 17 of 30 ranges**, including all
six at h=8.

Here is what happened through 64 at h=8.

| Count n | Nearest k | Numerator | Denominator, roughly | Distance in turns, roughly |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 33 | 3 | 66 | 0.04542 |
| 61 | 503 | 23 | 1,006 | 0.02286 |

The numerator grew less than eightfold while the
denominator grew more than fifteenfold. The later
count came about twice as close. The same effect
appears for Fibonacci through 256. The count 216
with numerator five beats 38 with numerator one.

## Checks

Run from the project root. The first command
rebuilds the tables separately. The second
checks the saved originals.

```sh
python run.py 363
python -B experiments/363-oneangle/check.py --details
```

Both methods agreed on every field of the 30
[ranges](ranges.csv) and 450 [triples](triples.csv).
They checked two exact positions, including one
that also selects multiples of seven. All the
[forecasts](PLAN.md#checks-before-scoring) apart
from the 17 numerator misses passed. The triple
test compares direct sums of roots with slopes
between pairs of points. Both tables store scaled
quantities rounded down in trillionths.
