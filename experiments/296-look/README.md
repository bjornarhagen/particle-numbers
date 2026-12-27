# 296 · What if we choose where to look at random?

**Random checks can help us tell when to stop counting.** To
promise high accuracy for every number, we have to allow more
looks as the number grows. We also need to know the positions
accurately.

Imagine the same circle as in [291](../291-eyes/). The arrows
turn at a steady rate. We know the starting direction. The count
is hidden. Can we say prime or composite?

## One random arrow

Choose between two lists with a fair coin. One holds the first
few odd primes and the other the same number of odd composites.
Pick a number uniformly from that list. Use a random position
on a circle of 127 equally spaced marks. Read a direction with
an independent random error. Let the observer see the position,
the direction report and both lists.

| Numbers per list | Best accuracy with up to 7 marks of error | With up to 15 marks |
| ---: | ---: | ---: |
| 1 | 94.1% | 87.8% |
| 2 | 90.7% | 81.6% |
| 4 | 83.2% | 73.4% |
| 8 | 74.6% | 66.7% |
| 16 | 67.9% | 61.7% |
| 24 | 64.7% | 59.6% |

Every allowed integer error is equally likely. Count how many
numbers on each list fit the report. Pick the longer surviving
list, breaking ties either way. This gives the best possible
average score. We [counted all possibilities](mixtures.csv).
Replacing each composite by 128 times the corresponding prime
makes the two lists look identical on that grid. Accuracy drops
to 50% in every case.

## Would more random arrows solve it?

Even with positions anywhere on the continuous circle, there
is **no fixed number of looks** giving, say, at least 51%
accuracy for every input. This holds for independent errors
uniformly spread over any fixed positive width up to one turn.
It allows private random choices and decisions based on earlier
reports. An observer can still do well over a limited range.

The [proof](PLAN.md#balanced-test-with-random-points) starts
with uniform random points. For two different counts, the
difference in arrow direction at such a point is itself uniform.
This limits how different the two lists of possible reports
can remain as the lists grow. For points chosen after earlier
reports we use [Vinogradov's theorem on primes](https://arxiv.org/abs/1702.07365).
At any irrational fraction of a lap, the exact directions
for successive prime counts spread uniformly around the circle
in the limit. The [argument](PLAN.md#choosing-new-points-after-seeing-earlier-arrows)
combines that fact with a separate comparison at rational positions.

## A rule that can ask for more

Suppose each reading is accurate to 1/16 turn. Try 19.

1. At a quarter lap, the direction gives the remainder three.
   Test three at four new random positions. If all reports
   agree with three within the allowance, stop. This can
   happen by chance.
2. Otherwise look at 1/16 lap. The remainder on division by
   16 is also three. Test it at five fresh positions.
3. If we are still going, look at 1/64 lap. Combine the
   three base-four digits. The candidate is now 19. All six
   new checks will agree.

In general use the smallest **positive** count consistent with
the digits. At stage j make j+3 new checks at independent
uniform positions. Even with errors chosen against us, a wrong
candidate can fit only if the two true directions are within
1/8 turn. This happens on a quarter of the circle. Four checks
give a chance at most 1/256 of accepting a wrong first candidate.
Over all stages the total risk of returning a wrong count is
at most **1/192**. With independent uniform errors it is at
most **1/3584**. These are bounds for ideal continuous positions.
Calculating a prime label still takes a separate step.

The [cost table](costs.csv) gives 26 readings at most through 256.
To reduce the cost on larger inputs, keep reading the digits but
test only after 1, 2, 4, 8 and so on. This needs at most a constant
times the number of digits, with the same error bounds.

## Why the positions matter

For [a finite check](sequential.csv), place the random tests on
a grid of 257 marks with uniform errors from −16 to 16 marks.
Keep the separate digit positions exact. From 2 through 256,
each wrong candidate passed one random check with probability
33/257. The worst group, counts 65 through 256, gave a wrong
count with probability 0.0311%. All planned comparisons passed.

Now try **1,030**. The first candidate is two. The difference
is 1,028, exactly four times 257. Every random check on the grid
agrees. The rule always returns two and gets the prime label
wrong. Rounding the detector positions to a fixed grid removes
the guarantee.

Run `python run.py 296` and
`python -B experiments/296-look/check.py --details`. The
[driver](look.py) and [independent check](check.py) use exact
fractions throughout the finite tests.
