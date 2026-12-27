# 334 · How much better than chance?

**One noisy angle already achieves the best rate.** With a
fixed number of readings and fixed noise, the best advantage
over 50% accuracy shrinks like one divided by the first
unchecked prime. Later readings can still affect the
constant. For one reading we can give that constant exactly
in the limit.

Pick a list by tossing a fair coin, then draw a count n
uniformly from that list in [N,2N). One list contains
primes. The other contains composites left after crossing
out every multiple of a prime through z=⌊√(10 log₂ N)⌋.

Let p be the first prime above z. Look at position **1/p
of a lap at time zero**. The ideal angle is n/p turns,
wrapped around the circle. Add uniform noise up to ε turn
either way, for any fixed 0<ε<1/2. A multiple of p starts
at angle zero. None of the primes on the list can do that.
The screened composites still can.

## A concrete reading

Take N=8,192. The screen stops at 11, so look at 1/13
of a lap. With error up to 1/64 turn, the 13 possible
angles have disjoint noise arcs. Of 830 screened composites,
130 land within 1/64 turn of zero. None of the 872 primes
do. Say composite inside this arc and prime everywhere
else. The accuracy is

    (1 + 130/830)/2 = 48/83, about 57.83%.

This simple test gives the best accuracy at this setting
using the angle alone. It explains why 13 worked well in
[327](../327-retune/). That study had already found the
best denominator from 2 through 31 for the first two ranges
below. The last two were held out. All four comparisons
use the angle alone, without the free block index.

| N | First unchecked p | Best denominator in the menu | Best accuracy at 1/p |
| ---: | ---: | ---: | ---: |
| 1,024 | 11 | 29 | 63.99% |
| 8,192 | 13 | 13 and 26 | 57.83% |
| 65,536 | 13 | 13 and 26 | 56.62% |
| 524,288 | 17 | 17 | 54.78% |

The table uses ε=1/64. At both new ranges, even with
the wider error of 1/16 turn, the first unchecked prime
attained the best score in the menu. At both widths
the zero-arc rule captured its full advantage. At N=1,024,
other residue imbalances matter. With ε=1/64 at 1/29
of a lap, just 8 of 97 screened composites land in the
zero arc, yet using the whole angle gives about 67.6%
accuracy.

## What happens at much larger ranges?

At fixed ε the noise arcs eventually overlap. The best
advantage over 50% for one reading is then asymptotic to

    (1−2ε)/(2z).

To see the factor 1−2ε, compare two ideal distributions
at 1/p. In one, all p angles are equally likely. In
the other, the angle at zero is missing. The first
mixes the second with weight 1/p on the missing angle.
With noise, the missing angle gives a box of width 2ε.
The other angles together approach a uniform circle,
so the difference in probabilities of that box approaches
1−2ε before multiplying by 1/p. Also p/z tends to one.

The [proof](PLAN.md#one-missing-residue) controls how
well the ideal distributions represent the actual lists.
An important correction at finite N is that the screen
alone leaves **both** primes and composites. Removing
the primes amplifies their probability gap by the total
number left divided by the number of composites. At
N=8,192 this factor is 1,702/830, just over two. Including
it improved the [ideal prediction](angles.csv) at all
four held-out range and noise combinations.

## How do we rule out a better camera?

Allow the [movie in 331](../331-waits/), any positive
radius and waits up to any fixed power of N. Give the
camera both lists and even the block of about N^(3/4)
counts containing the answer. Allow the next setting to
depend on earlier readings. The proof also covers any
polynomial angles of bounded degree with real coefficients.

The main step is to locate the parts of the angle
distribution where the two screens can disagree. A
large average of a rotating arrow forces an approximate
period. Only a bounded number of primes beyond the screen
can affect that period without canceling the average.
The [argument for feedback](PLAN.md#keep-the-whole-likelihood-bounded)
combines these periods while keeping the likelihood of a
whole history bounded. With one reading, two or more
such primes already suppress each other's effects. The
[single-prime bound](PLAN.md#the-exact-leading-constant-with-one-reading)
then gives the sharp constant.

This limit gives no guarantee for a specified finite N.
The rate here assumes a fixed cap on the number of readings.
[331](../331-waits/) also handles a fixed expected cost
for its convergence claim.

Run `python run.py 334` or
`python -B experiments/334-rate/check.py --details`.
The [driver](rate.py) and [checker](check.py) agreed
on all 240 angle comparisons and 576 [prime-power
controls](powers.csv). All 844 checks passed.
