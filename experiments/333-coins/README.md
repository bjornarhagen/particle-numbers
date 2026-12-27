# 333 · One radius law, two very different readings

**The exact frequency gives away the whole count with
probability one. A bounded number of noisy looks at the
arrows loses its advantage in the growing prime test,
even with unlimited waiting.**

Start with radius one. Toss a coin. For heads add a
quarter. For heads on the next toss add a sixteenth,
then a sixty-fourth and so on forever. Tails add
nothing. Keep this one unknown radius for every look.

We used these same [coin tosses](../321-noise/) earlier
as errors on an angle. Here they set the radius of the
movie in [327](../327-retune/). The possible radii have
gaps at every scale, just as in the special construction
of [329](../329-radius/). There a long enough wait can
encode any prepared list of labels. That conclusion
does not extend to this simple coin rule.

## Why does the exact frequency work?

For a larger count to match the frequency of a smaller
count, the smaller one needs a larger radius. A slight
change of the first radius requires a **bigger** change
of the second. Within one small interval of possible
radii, this stretches the matches so much that at least
one smaller interval has to drop out after sufficiently
many more tosses.

Keep choosing the smallest count that could give the
observed frequency. A mistake needs a smaller count to
fit. As we use finer and finer intervals, a fixed fraction
of the remaining possibilities keeps dropping out for
each smaller count. The [proof](PLAN.md#what-the-frequency-itself-tells-us)
gives an upper bound on mistakes for finite precision too.

Take two possible counts, 1,024 and 1,025. We checked
every possible start to the coin sequence at the larger
count. We kept the full range of frequencies between
all tails and all heads for the remaining tosses. How
often could such a range come close enough to one for
1,024 to cause trouble?

| Tosses kept | Frequency bin width | Starts still in doubt |
| ---: | ---: | ---: |
| 2 | 1/1,600 | 4 of 4 |
| 4 | 1/25,600 | 15 of 16 |
| 8 | 1/6,553,600 | 27 of 256 |
| 12 | 1/1,677,721,600 | 1 of 4,096 |
| 14 | 1/26,843,545,600 | 0 of 16,384 |

Frequency here means turns per tick. These are possible
confusions within one bin width. Even an entry in doubt
can give the right answer.

### The one miss, explained after scoring

We predicted all 16 starts would still be in doubt
after four tosses. **Four heads** already force the
frequency above anything possible for 1,024.

The least radius after those heads is r=341/256. The
greatest radius for 1,024 is s=4/3. Use the formula
from 327 for the frequency at count n and radius R

    2nR − 2R² + remainder,     0 < remainder ≤ R³/n.

In the difference between 1,025 at r and 1,024 at s,
the first terms give −1/384. The next terms give
2(s²−r²)>(5/2)/384 since s−r=1/768 and s+r>5/2.
The remainders can cost at most s³/1,024=1/432.
That leaves more than 1/256−1/432, well above 1/25,600.

## Why does waiting fail?

Consider the average arrow at the starting point over
all the possible radii. For a simple frequency equal to
twice the count times the radius, we can make many coin
tosses contribute whole turns by a suitable wait. At
256 turns and a wait of 4²⁴/2 ticks, the length of this
average would still exceed **0.68**.

The actual frequency bends slightly as we change the
radius. At the same count and time we [bounded the
average length](resonance.csv) above by **0.0006**.
Over long waits the part of the radius left undecided
after the first tosses can spread the directions all
around the circle. We proved this average length tends
to zero uniformly for every count from four up.

Several readings can still cancel one another's time
dependence. The [history argument](PLAN.md#what-if-a-later-reading-cancels-the-first)
handles these cancellations using the earlier result
for short waits. For the balanced test of [318](../318-screen/)
the best accuracy tends to **50%**. We assume independent
uniform angular errors of fixed positive width and a
common bound on the average number of looks in each
group. The observer can change times and positions in
response to the range and every earlier answer.

Run `python run.py 333` or
`python -B experiments/333-coins/check.py --details`.
The [driver](coins.py) and [checker](check.py) agreed
on all 30 bounds for average arrows and 40 [overlap
comparisons](overlap.csv). Of the five adjacent pairs,
only 64 and 65 still had possible confusions after
16 tosses, with three starts in doubt out of 65,536.
All [planned guesses](PLAN.md#tests-before-scoring)
apart from the four-toss one passed.
