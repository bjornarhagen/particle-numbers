# 329 · Can one clock work at an unknown radius?

**At tick 22,633 the same reading worked at both radii.**
For 101 and 149 turns the arrow pointed roughly right.
For 121 and 169 it pointed roughly left. At tick 19,891
the first radius gave the same answers and the second
reversed all four.

We used the [movie of 327](../327-retune/) at its chosen
radius and at that radius multiplied by √2. At the
starting point, one look tells which half of the circle
contains the arrow. For these two ticks the ideal
directions are within 45° of the targets, allowing
22.5° of reading error with room left over.

Can we find such a tick for a whole interval of possible
radii? For the growing ranges in the [balanced test of
318](../318-screen/), accuracy falls to **50%** when the
radius is uniform on any fixed interval inside [1,2].
Even knowing the exact frequency and waiting as long as
we want cannot prevent that limit. The radius stays the
same for all readings. We can change position and time
after each answer. We keep a fixed positive width of
independent uniform angular error and a common bound on
the average number of readings in each group.

## How much does the exact frequency tell us?

Give away the exact number of turns the arrow makes per
tick. This depends on both the count and the unknown
radius. A larger count with a smaller radius can produce
the very same frequency. Once we know the frequency,
changing the time adds a known angle. The only new
information comes from changing position.

Choose prime or composite with equal chances. From that
group draw a count uniformly between 32,768 and 65,535.
We left out composites divisible by 2, 3, 5, 7 or 11.
This left 3,030 primes and 3,779 composites.

Here are bounds on the best accuracy for each experiment.
We allowed one extra look at 1/q of a lap for any whole
q from 2 to 31, with error up to 1/64 turn.

| Radius drawn uniformly | Frequency alone | Extra look at a preset position | Choose position after seeing frequency |
| --- | ---: | ---: | ---: |
| 1 to 2 | 50.59–50.63% | 57.03–57.07% | 57.08–57.11% |
| 1 to 1⅛ | 50.83–51.03% | 57.68–57.89% | 58.10–58.30% |

Feedback helped in both rows. We calculated the scores
for a simpler frequency, twice the count times the radius.
Then we [bounded the change](PLAN.md#a-camera-with-the-exact-frequency)
on restoring the true frequency. The bounds include that
change and rounding error. The [proof for growing ranges](PLAN.md#give-away-the-exact-frequency)
uses the comparison of linear phases from 327. It also
works for any fixed probability density for the radius.

## How many radii can share the same answers?

Take the two radii in the opening example. We searched
the first 131,072 integer ticks, starting at zero. Of the
16 ways to label the four counts, 11 appeared at both
radii at a shared tick. The prime pattern did so five
times. Its reverse never did. We also tried giving the
two radii exactly opposite labels. That worked for 14
of the 16 patterns. The missing patterns all appear
eventually by the [proof](PLAN.md#one-fixed-set-that-can-hold-any-list-of-answers).

We can even prepare a **single uncountable set** of radii
with a shared time for every finite list of labels.
Start with one interval. Choose two points inside it
and a time that works at both points for the first list.
Keep two small disjoint intervals around them where it
still works. Choose two points inside each surviving
interval and one time for all four points for the next
list. Continue through every finite list. The intervals
can shrink fast enough that the final set has zero length.

A coin toss at each split can choose a random radius
with no chance of hitting any single prescribed point.
Every radius in the set works. If we use this rule half
the time and a fixed density the other half, the best
accuracy tends to **75%**. One look achieves that limit.
Adding even a tiny independent jitter with a fixed density
once to the radius gives a density again, restoring the
50% limit. We keep the final radius inside [1,2].

## What if the clock starts late?

With the same clock offset every time, compare two
readings 22,633 ticks apart. Subtraction cancels that
offset. With angular errors up to 1/32 turn per look
we still read all four labels correctly at either
chosen radius. If each reading instead has a fresh
uniform offset between zero and one tick, **any** two
angular looks score at most 50.5% on this balanced
four-count test. Here we use only the angles. Each arrow
makes over 100 turns in the uncertain time, leaving its
direction almost uniformly random.

Run `python run.py 329` or
`python -B experiments/329-radius/check.py --details`.
The [driver](radius.py) and [checker](check.py) agreed
on all 12 [frequency comparisons](frequency.csv) and
256 [pattern pairs](joint.csv). They used separate
calculations of the probability gaps and the directions.
All [planned guesses](PLAN.md#tests-before-scoring) passed.
