# 348 · Can two ordinary looks recognize Fibonacci numbers?

**Yes. Look at the golden angle at launch and at the
starting point half a cycle later.** Measure how far
each arrow points away from right, taking the shorter
way round. If the first angle is less than twice the
second, the hidden count is a Fibonacci number. This
works for every positive count in the ideal model.
We need neither the count nor a list of answers.

Try it with the same movie as [345](../345-unitclock/).
Use radius one and start with the arrow at the origin
pointing right. The arrows turn evenly around the ring.
Mark a spot about **137.51°** counterclockwise from
the origin. Use the exact angle below for the rule.

| Hidden count | At the mark at launch | At the origin after half a cycle | Fibonacci? |
| ---: | --- | --- | --- |
| 8 | 20.06° above right | 22.41° below right | Yes |
| 9 | 157.57° counterclockwise from right | 19.94° below right | No |
| 10 | 64.92° below right | 17.96° below right | No |

At eight turns the arrows point almost like the
two blades of a partly open pair of scissors. At
nine the second arrow barely changes, but the first
points almost left. At ten both are below the
horizontal. Their distances from right still decide.

## The clock can put the mark on the ring

Play a known **two-turn** wave at the same radius.
At the origin its arrow goes clockwise at
2(√5−1) turns per scaled cycle. After a quarter
cycle it has gone (√5−1)/2 of a turn. Its direction
is now exactly the golden angle counterclockwise
from right, (3−√5)/2 of a turn.

Transfer that direction to a position on the ring,
with right corresponding to the origin. This needs
an aligned scale and a known orientation. We can
prepare the mark once or calculate its position.
Choosing the reference wave, radius and time supplies
the angle. Nothing in a general cloud requires it to
make that choice.

Now launch the unknown wave. For a count n, the
two distances in turns are

    u = distance from n(√5−1)/2 to the nearest integer,
    v = √(n²+1)−n = 1/(√(n²+1)+n).

The origin arrow has gone clockwise through
√(n²+1)−1 turns at the second look. Take away n−1
whole turns and just v remains. It is always less
than half a turn. This second look supplies a scale
that shrinks as n grows, about half a turn divided
by n.

Comparing u with v directly almost works. At two
turns both are exactly √5−2. Waiting a full cycle
instead doubles the distance for every count from
two up, but the arrow wraps too far around at one.
Doubling the measured half-cycle distance works for
both. So does multiplying by √5, which improves the
lower limit of the scaled reading margin as the
range grows.

## Why Fibonacci?

Take the integer m nearest to n(√5−1)/2.
For eight turns m is five. For nine turns it is six.
Compute this integer for the proof only.

    K = |m²+mn−n²|.

At eight we get |25+40−64|=1. At nine we get
|36+54−81|=9. Two facts explain the test.

* **K=1 selects consecutive Fibonacci numbers.**
  Replace (n,m) by (m,n−m). The sign inside the
  absolute value flips. For K=1 the new second
  entry is (m²±1)/n, between zero and m when n>m
  and m>0. Equal entries force (1,1). Keep going
  to (1,0). Reversing these steps makes the Fibonacci
  list. Conversely consecutive Fibonacci numbers
  give K=1. For n≥2 the preceding number is the
  nearest integer needed here. Its error is
  1/[m+n(1+√5)/2] < 1/2. For n=1 take m=1.
* **Everyone else has K at least four.** The angle
  is irrational, ruling out zero. Four times the
  expression inside the bars is (2m+n)²−5n².
  Squares leave only 0, 1 or 4 on division by five.
  This rules out both signs of two and three.

Expanding around the nearest integer gives
|K−√5 n u|=u²≤1/4. Also √2−1≤n v<1/2.
So u/v is at most 1.25/[√5(√2−1)] on the list,
and at least 3.75/(√5/2) off it. Both 2 and √5
fit comfortably between those bounds.

## Change the reference and change the list

Try a **one-turn** wave after half a cycle to set
the mark. Its clockwise angle is √2−1 turns. Compare
u with (3/√8)v. The same two looks now recognize the
Pell numbers 1, 2, 5, 12, 29, … . Each new number
is twice the last plus the preceding one.

In fact start at 0, 1 and take **h** times the last
plus the preceding one for any positive integer h.
Set

    D=h²+4,       α=(√D−h)/2,
    B=4 for h=1,  B=min(h,4) otherwise.

Use a one-turn reference at radius h/2 for 1/h
scaled cycles. This gives α turns clockwise. Keep
the unknown wave at radius one. Now u is the distance
from nα to the nearest integer m. Say yes if u<cv
for c=(1+B)/√D. The [integer gap](PLAN.md#the-integer-gap-between-the-two-groups)
now puts K=|m²+h mn−n²| at one on the list and
at least B off it. Both extremes occur infinitely
often. The two-turn reference for Fibonacci has
the convenience of keeping both radii at one.

## Can one light give the answer?

Use unit arrows A and V from the two looks. Mix
the first with a right arrow and the second with
a left arrow. Add the two brightnesses with fixed
gains. For Fibonacci light the lamp when

    45 |1+A|² + 100 |1−V|² > 180.

More generally replace 45 by 9D and 180 by 36D.
This [brightness test](PLAN.md#one-total-brightness-from-two-channels)
also works at every count. It takes two separate
measurements, keeping the first until the second
is available. Mixing the channels before measuring
their brightness can add an unwanted cross term.

## How precise must the readings be?

For counts 1 through M, the safe angular error
shrinks like 1/M. Position and time are more demanding.
A position error gets multiplied by n at the first
arrow. A clock error gets multiplied by nearly 2n
at the second. Their safe allowances shrink like
**1/M²**.

Here are safe allowances through 4,096 for Fibonacci
with the √5 multiplier, or the light in its own units.
Use one row at a time and hold the other quantities
exact. Allow independent errors in either direction.

| What can go wrong | Safe absolute error | Tightest count |
| --- | --- | ---: |
| Reading each direction | 0.000064 turn each, about 0.023° | 3,194 |
| Setting the mark and the later time | 1.2 × 10⁻⁸ lap and 1.2 × 10⁻⁸ scaled cycle | 3,194 |
| Reading the final brightness | 0.000094 | 2,584 |

Errors in transferring the mark or in the reference
clock or radius also eat into the position allowance.
An error in the unknown radius affects the second
look even with an exact scaled clock. Each of these
needs control of order 1/M². Several simultaneous
errors must share the available margin.

Write E, P and J for the three exact thresholds
in table order, with strict error below the threshold.
The [sharp calculation](PLAN.md#independent-setting-and-reading-errors)
gives the following lower limits as M grows.

| Scaled threshold | Lowest limiting value for Fibonacci |
| --- | ---: |
| M E | 3/[2(√5+5)] ≈ 0.2073 |
| M² P | 3/[2(√5+10)] ≈ 0.1226 |
| M² J | 64π² ≈ 631.65 |

The scaled thresholds can be higher between widely
spaced hard cases. For each h, the chosen multiplier
c maximizes both the first and second lower limits
among all constant multipliers that always work.
Moving the cutoff away from one group moves it
closer to the other.

For a particular range, doubling can still win.
Using the [first six examples](examples.csv) for
M=6, the smallest |u−2v|/3 is about 0.03596 turn
at five. Both arrows can move far enough to tie
there, so this is the reading threshold. With √5
the tightest count is six, at about 0.03298 turn.

Given M, the first direction alone could distinguish
every count with the same order of angular precision,
1/M. That would require decoding the direction against
the range. Reading the count from the second direction
alone requires order 1/M² angular precision because
neighboring counts get so close. The two-look comparison
uses no range in its decision. It still needs finer
settings and readings as the range grows. The striped
camera in [302](../302-scales/) can keep a fixed
output tolerance by adding more layers.

## What the checks found

Both the angle and light rules worked on **all 20,480**
cases through 4,096 at h=1, 2, 3, 4 and 8. For Fibonacci
they picked out all 17 distinct positive terms in
range. The [plan](PLAN.md#tests-before-scoring) scored
**327 hits, eight misses and no unresolved comparisons**.
All eight misses concerned the error thresholds.
Here is our explanation after scoring.

* At the eighth recurrence step for Fibonacci the
  [examples](examples.csv) gave scaled setting margins
  0.12550 at 34 and 0.12414 at 68. Both were more
  than 1% above 0.12259. The gap between the angles,
  multiplied by n, reaches its limit with an error
  of order 1/n² at fixed K. But the clock speed
  divided by n is 2−2/n+O(1/n²). That slower correction
  leaves a little more room for clock error.
* At h=8 the target counts jump from 8 to 65 and
  from 528 to 4,289. The [ranges](limits.csv) ending
  at 64 and 4,096 stop in those gaps. The tightest
  angular readings occur at 16 and 1,056. Both give
  K=4. The scaled thresholds 0.4534 and 0.4392
  exceed twice the lower limit of about 0.1132.
  That accounts for two more misses.
* For the same two ranges we expected K=1 or 4
  to set each of the other two thresholds. Instead
  both setting and light were tightest at **57 and
  3,761**, respectively for the two ranges. Both give
  K=8. These belong to the same chain of pairs
  (7,1), (57,7), (463,57), (3761,463). Each step
  preserves K. The later rivals are about 3.56 times
  the counts 16 and 1,056. At fixed K the leading
  angular margin is proportional to |K−2.5|/n here.
  Going from K=4 to 8 increases the numerator by
  a factor 11/3, just over 3.56. The setting margin
  is proportional to |K−2.5|/n² to leading order.
  The light margin also falls like
  1/n², with numerator proportional to |25−9K²|.
  Even its increase by a factor 551/119 is far
  smaller than 3.56². The later counts can therefore
  set both tighter limits. These are the last four
  misses.

Run `python run.py 348` and then
`python -B experiments/348-golden/check.py --details`.
The [driver](golden.py) and [checker](check.py)
agreed on 25 ranges and 120 examples using separate
formulas for the angles, light and worst allowed errors.
The tables store measured quantities in billionths
rounded down. In the examples even a positive angle
can round to zero. In the ranges the last three
columns give the counts setting the thresholds.

## A formal check of the integer gap

[Gap.lean](Gap.lean) checks the integer argument for
every h≥1 and every pair n≥m≥0 with n positive.
It proves that K=1 exactly for consecutive terms of
the recurrence. Every other pair has K≥B. Both 1
and B occur at arbitrarily large n. The proof uses
the same descent for all h, including Fibonacci.

The [plan](PLAN.md) supplies the separate arguments
about the nearest integer, angles, light and error
margins. To check the integer proof with Lean 4.28.0
and Std, run `lean --stdin -j 2 < Gap.lean` in this
folder.
