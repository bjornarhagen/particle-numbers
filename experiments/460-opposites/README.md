# 460 · When both ends have to light up

**Checking the dimmer end can save
the Fibonacci test.** In one family
of launch errors a bright end can
pull the average above threshold
at the wrong counts. Requiring both
ends to cross it works for every
count from one million onward in
the example below.

## A false signal

Take 18,454,930 turns, twice the
35th Fibonacci number. This count
lies between two Fibonacci terms.
Keep the [same ring, inward push
and observation time](../452-native/).
Add a ripple to the launch angle,
in radians at position ξ around
the ring,

    ψ(ξ) = sin ξ / 16 + 5 cos(2ξ) / 64.

Look across a [particular diameter](controls.csv)
near the vertical. As in [457](../457-nodes/),
J is brightness divided by the
threshold and k is the starting
count divided by 2½.

| Reading | Scaled excess k²(J−1) |
| --- | ---: |
| First end | −.957 |
| Opposite end | 1.059 |
| Average | .051 |

Each error including rounding
is below .012. The average gives
a false positive. Our [bound on
every diameter](PLAN.md#a-finite-guarantee-in-between)
shows that at least one end
always stays below threshold
here. We can use the sign of
J−1 directly, without knowing k.

## Why the second ripple matters

Compare two rules on one picture.
The first says yes if **any**
opposite pair has an average
above one. The second says yes
if **any** opposite pair has
both readings above one.

* If the added angle reverses
  sign across the ring, both
  rules work from one million
  onward. A timing error cancelled
  on one side grows on the other.
  This covers mixtures of odd
  harmonics under [457's smoothness
  and size bounds](../457-nodes/PLAN.md).
* Add a second sine at twice the
  frequency. Even an arbitrarily
  small fixed positive amount can
  hide **every sufficiently large
  Fibonacci term** when the first
  sine is present. Its effect is
  the same at both ends. There is
  no longer a diameter where both
  phase shifts vanish together.
* Turn that second sine into a
  cosine. Now the two shifts
  vanish together at the vertical
  diameter. All Fibonacci terms
  from one million onward pass.
  The risk is accepting outsiders.

For the last case write the ripple
as δ sin ξ + η cos(2ξ), with
0 < δ ≤ ⅛ and 0 ≤ η ≤ ⅛.
The [two limits](PLAN.md#why-two-different-limits)
give different critical amplitude
ratios η/δ.

| Rule | Critical ratio, approximately |
| --- | ---: |
| Average | 1.200124 |
| Both ends | 1.384287 |

Below a rule's critical ratio it
rejects every sufficiently large
outsider. Above it there are
arbitrarily large false positives.
The exact boundaries remain open.
At the example's ratio of **5/4**
the second rule works for every
n ≥ 1,000,000. With n ≤ N known
in advance, 8N equally spaced
sites suffice even with errors
of .1/N² in each J. This assumes
exact time and positions.

## What was checked

Both calculations agreed on [17
amplitude choices](tests.csv) and
[12 doubled counts](controls.csv).
All forecasts passed. At 204,668,310
turns the scores at the two chosen
diameters were within .000990 of
their respective limits throughout.
These bounds use the field expansion
of 457. The finite checks evaluate
chosen positions. The proof covers
the search over all diameters.

One predicted bound was inconclusive.
At 2,692,538 turns the average near
.051 has an error allowance over
.075. The other eleven averages
in that series are provably above
threshold.

    python run.py 460
    python -B experiments/460-opposites/check.py --details

## After scoring · a necessary condition

This deduction came after the
planned tests. It applies to
every smooth ripple allowed above.

At a diameter suppose the two
phase shifts Δ from the [plan](PLAN.md#keep-the-ring-and-clock-fixed)
agree. **They must then both be
zero** if either rule is to work
for all sufficiently large counts.
Otherwise that one diameter alone
gives infinitely many false positives.

To see why, write the common shift
as V ≠ 0. Its magnitude is below π/4.
Set y = −V/π modulo one. We want
nα close enough to y that both ends
light up, with α = (3−√5)/2.

Take q = Fⱼ and p = Fⱼ₋₂. These
are coprime by the Fibonacci
recurrence. Put β = (√5−1)/2.
By the [Fibonacci identity](../455-onlytime/),

    e = qα−p = (−1)ʲ βʲ,     q|e| → 1/√5.

The points np/q for 0 ≤ n < q
form an even grid modulo one.
Pick the grid point nearest to
y−e/2 around the circle. Replacing
np/q by nα moves it by ne/q,
within |e|/2 of the correction e/2.
The distance from nα to y modulo
one is therefore at most

    1/(2q) + |e|/2 < .73/q

for sufficiently large j. If the
chosen counts stay bounded on
some subsequence, then y equals
n₀α modulo one for a fixed n₀.
Use n = n₀+q instead. Its distance
is |e|, again below .73/n eventually.
Either way we get arbitrarily large
counts with distance below .73/n.
They are eventually outside the
Fibonacci list since y differs
from zero, while Fⱼα approaches
zero modulo one.

At both ends we now have
k|sin(πnα+V)| < .73π/2.5 < .92.
Using [457's brightness bound](../457-nodes/PLAN.md#what-the-camera-sees)
gives a scaled excess above
1.24−.936²−.222 > .14 for large n.
This proves the claim. Whether all
the common shifts vanish is only a
first check. The cosine example
already shows that they can all
vanish and a rule can still fail.
