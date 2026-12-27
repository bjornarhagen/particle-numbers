# 186 · Doubling a prime still gives only two closest pairs

**Every ring length 2p for prime p≥5 has the same two kinds of
closest pairs as the prime case.** One pair has three marks and
the other three empty slots. Within each pair the rings are mirrors
up to rotation. Doubling an odd prime by itself introduces no new
pair, in contrast with the six-mark example at length fifteen.

This uses [172's normalized equal-weight readings](../172-precision/)
and compares distinct directed triple tables by their largest reading
difference. The [original construction](../178-nearest/) gives one
member of the first pair on n=2p slots as

    {0, floor(n/3)−1, floor(2n/3)−1}.

The other member comes from reflection. Exchanging empty and marked
slots in both rings gives the second pair.

## What a projection hides

Pair each position with its opposite. Count zero, one or two marks
in each of the resulting p columns. This new ring still records how
often each directed triple occurs, now weighted by column counts.
It has lost some of the original information.

For example add one mark in every column to a projection that initially
had just three marks, one per selected column. This changes the entire
projected distribution, yet preserves the change in every weighted
triple count under reflection. In expanding the difference, terms
involving only one or two columns cancel. These two projections have
three and p+3 marks respectively. Could they both explain a closest
pair?

A single weighted sum answers this. By 178 every closest pair has
the same change under reflection as the three-mark example after
choosing the orientation. Apply the same change of coordinates to
both sides by multiplying positions by three and translating. The
reference then has marks at −2,−1,3. Take triples whose first two
positions are adjacent. Add the changes for even third offsets and
subtract those for odd third offsets. This gives

    2 × (marks at even positions minus marks at odd positions)
      × (adjacent marked pairs starting even minus those starting odd).

The result must be −2 in the selected orientation. Both differences
are integers, so they must have magnitude one. In particular **the
mark count is odd**. This excludes the p+3 example. The [controls](controls.csv)
test this false lead at seven primes.

One more case matters before dividing by the number of marks modulo p.
At exactly p marks, count triples whose last position is opposite the
first. For p≥7 the reference has none. This gives a first moment
condition incompatible with the third moment of the original triple
difference. At p=5 the reference does have an opposite pair, so we
handle that length directly. The [proof](PLAN.md) gives both sums.

## Large and small cases

For p≥23 the [certificate of 180](../180-witness/) still works with
ternary weights. That derivation uses the weight of each position
in a triple, and only its final step assumes binary values. Allowing
a third value raises the degree in that last step from six to nine.
There are still enough positions to force a constant outside three
columns. The only extra candidate for the background is one mark
per column, already excluded by the parity test.

For the remaining projections with p≥11 we can test all possibilities
without enumerating 2³⁸ binary words. Keep the orientation above, shift
the projection to mean zero modulo p, and allow only fewer than p
marks, switching to the complement of the mirror if needed. Choose
the mark count and sums of squares and fourth powers of marked slot
numbers modulo p. The other necessary moments then follow in order.
Four ternary values fix the residual cubic, giving at most 81
completions per choice.

| p | Moment choices | Completions tested | Ternary | Right number of marks | Full match |
|---:|---:|---:|---:|---:|---:|
| 11 | 605 | 49,005 | 6 | 4 | 1 |
| 13 | 1,014 | 82,134 | 2 | 1 | 1 |
| 17 | 2,312 | 10,368 | 2 | 1 | 1 |
| 19 | 3,249 | 1,215 | 2 | 1 | 1 |

Only the three-mark projection remained in [each test](small.csv).
One nonzero entry of the original triple difference then fixes all
three positions up to rotation. On lengths ten and fourteen we
[checked directly](census.csv) all 108 and 1,182 binary rotation
classes respectively. Both have exactly the four predicted masks in
the transformed coordinates.

Run `python run.py 186` from the project root. Verify with
`python -B experiments/186-opposite/check.py --details`. The checker
evaluates the moment identities along lines over the finite field
and solves the missing entries by a linear system. The driver instead
uses binomial expansions and cubic interpolation. The large-prime
argument also needs the independent check in 180.
