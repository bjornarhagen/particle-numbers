# 335 · Reading the whole count at one spot

**Keep the camera at the starting point. Double the
range and a fixed number of extra looks suffices for
the same accuracy.** This works for the hidden radius
made by [tossing coins](../333-coins/). Draw it once
and use it for the whole movie.

For example, promise any count from 2 through 1,024.
Let each look have a fresh independent error uniform
between −1/8 and 1/8 turn. Require at least **99%
accuracy at every count**, averaging over the radius
and the readings.

| How we look | Number of looks |
| --- | ---: |
| Necessary even with a free choice of times and places | ≥5 |
| Sufficient at random places at launch | 9 |
| Sufficient at the start with times doubling | 271 |
| Sufficient at the start with random times | 420 |

The first row bounds any fixed cap. The other rows
give working budgets. There is a big gap between them.
The [proof](PLAN.md#lower-bounds-for-any-program) also
bounds the expected cost of a rule that stops early.
The minimum cap and minimum expected cost both grow
like the logarithm of the range for any fixed positive
noise width below half a turn and any fixed positive
target accuracy below one.

Change just the radius law. Choose it uniformly over
the same interval from 1 to 4/3. At the starting point
even the **exact frequency** gives at best about **2.6292%**
accuracy averaged over the 1,023 equally likely counts.
Many radii now give plausible answers. This best average
falls like 4 log M/M for upper count M, using natural
logs. The nine looks at random places still work at
M=1,024. At launch the radius has no effect.

## Why do the coin tosses help?

For heads add 1/4 to the initial radius of one, then
1/16 for heads on the next toss, 1/64 on the next
and so on forever. For tails add nothing. Each toss
leaves two small intervals of possible radii with a
wide gap between them.

For a smaller count to give the same frequency it
needs a larger radius. Changing the original radius
a little requires a larger change in this second
radius. This stretches the possible matches. We knew
from [333](../333-coins/) that some eventually drop
out. Now we can count them much more tightly.

* Whenever both heads and tails can still lead to
  matches, both possible matching sequences **have to
  agree** with that next toss. The gaps leave no room
  for any other pairing. Many disagreements force
  many specific tosses, making the chance small.
* With few disagreements there are few ways to form
  the difference between the radii. Each difference
  fits only a short range of starting radii because
  of the stretch.

Combining these [two counts](PLAN.md#count-the-forced-digits)
cuts the sufficient depth for the example from 4,662
tosses to 126. These tosses describe the radius.
The observer never sees them directly.

## How to read the frequency

Watch how far the arrow turns in a very short time.
Double the time and expect twice the turn. The new
reading can be off from that prediction by at most
3/8 turn. So we can tell how many whole turns to add
back, even if the arrow has spun around many times.
Each doubling halves the uncertainty in the frequency.
This guarantee needs error less than 1/6 turn. At
larger widths the [random time rule](PLAN.md#random-times-even-for-a-nearly-full-turn-of-noise)
still works up to any fixed width below half a turn.

The price can be **time**. In the example we start
at 1/8,192 tick. After 270 doublings we are at
**2²⁵⁷ ticks**. Times must be exact in this calculation.
At the end we know a frequency interval of width at
most 4⁻¹²⁶/100. Take the smallest count that fits.

An observation after scoring makes this last step
much cheaper than listing all 2¹²⁶ starts to the coin
sequence. Try one count at a time. Compare the frequency
interval with the two possibilities for the first
toss. Follow the one that fits, or discard this count
if neither fits. Repeat to depth 126. At most one
choice can fit at any step. Even the narrowest gap
has width at least (4/5)(2/3)4⁻¹²⁶ in frequency since
the [derivative](../333-coins/PLAN.md#matching-a-larger-count-to-a-smaller-one-stretches-the-radius)
is at least 4/5. This needs at most 126 pairs of
interval tests per count with exact comparisons.
Searching the random time rule's frequency grid can
still be expensive.

## Where did the last possible match go?

We expected some overlap at depth 15 for every
neighboring pair in our test with smaller count at
least 1,023. **1,024 and 1,023 broke the prediction.**
Their possible frequency ranges were already separated
after 14 tosses.

Here is the extra check after scoring. Run this Python
in the study folder to list the matching starts, numbered
from zero with tails before heads.

```python
from precision import intervals, matches

for b in range(11, 16):
    print(b, list(matches(1024, 1023, intervals(b))))
```

The counts go **12, 10, 1, 0, 0**. At depth 13 the
only pair left is 2056 and 2391. The next toss leaves
too large a gap for that pair to survive.

For details let D=4¹³. The two starting radii are
r=71,303,232/D and s=71,373,077/D. Measure the frequency
difference in units of 2/D. At the two left endpoints
we get

    120 < (D/2)(ν₁₀₂₄(r)−ν₁₀₂₃(s)) < 150.

One way to verify the bounds is to substitute

    νₙ(x) = 2nx−2x²+x³/n−e,     0≤e≤x⁵/(4n³),

from the square root formula in the [plan](PLAN.md).
Indeed the last two terms together are
2x³/(√(x²+n²)+n), giving this error by subtraction.

In units of 1/D the next toss keeps radius offsets in
[0,1/12] or [1/4,1/3]. Each frequency rises at rate
between 1,020 and 1,024 in these units, by differentiating.
If the second offset is in the first interval, the
second frequency can gain at most 1,024/12. If both use
the second interval, it can gain at most
1,024/3−1,020/4 relative to the first. Neither closes
the gap. In the one remaining case it gains at least
1,020/4−1,024/12, overshooting. The allowed difference
at depth 14 is just 1/800.

Run `python run.py 335` or
`python -B experiments/335-precision/check.py --details`.
The [driver](precision.py) and [checker](check.py)
agreed on all 68 [branch comparisons](branches.csv)
and 24 [budget calculations](shots.csv). The other
[predictions](PLAN.md#challenges-before-scoring) passed.
The tables check bounds and possible confusions. They
do not simulate a camera waiting for those times.
