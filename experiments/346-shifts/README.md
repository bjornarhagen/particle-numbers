# 346 · How fast can two pairs check a product?

**For inputs through 32 turns we cut the wait from over
68 billion cycles to 56,426,498.** Both designs use
four movies and one final comparison as in
[344](../344-carriers/), with different added turns
and clock settings. The faster design needs clocks
accurate to about four parts in a trillion.

There is a limit to this saving. Double the range of
inputs and the shortest possible wait with two pairs
eventually grows by a factor of 64. With more pairs
the wait can grow more slowly.

## What do we count?

Choose a largest input M. Two waves carry positive
counts a,b up to M. A third carries a proposed product
c up to M². At radius one make two movies with counts
a+b and a−b, adding the same known number of turns
to both. Repeat with other shifts. Each pair can run
for its own time. Combine the changes in direction
and average against an exact scan of the third wave.

Choose all settings before seeing the inputs. The
test has to accept every true product and reject
every false one. That allows a rate error strictly
below half a turn over the scan. A common adjustment
is allowed. We assume the rotating branch, stable
phase and exact positions used in 344.

Here are the best possible growth rates for any
**fixed** number k of pairs, k at least two. Each
row holds up to positive factors that may depend on k.

| Quantity | Two pairs | Three pairs | k pairs |
| --- | ---: | ---: | ---: |
| Least maximum shift in turns | M² | M^(5/3) | M^(1+2/k) |
| Shortest wait in scaled cycles | M⁶ | M⁵ | M^(3+6/k) |
| Largest tolerable fractional clock error | M⁻⁷ | M⁻⁶ | M^(−4−6/k) |

The wait counts the longest run in parallel. Adding
up the times gives the same growth rates for fixed k.
Each clock can err in either direction. The two movies
in a pair share one clock.

## Why does it take so long?

The speed in these units is twice

    g(n) = √(1+n²)−1.

A pair with shift j and signed weight C runs for |C|/8
cycles. A negative weight reverses the comparison.
If F(n) is the sum of C g(n+j) over all pairs, the
combined gain is [F(a+b)−F(a−b)]/4. A square in
place of F would give ab exactly.

Even just testing a=b forces F close to a square
plus a constant at all even inputs from 2 to 2M.
The square bends at a constant rate. A single
shifted speed bends most near −j, then the bend
falls off like the inverse cube of the distance.

The [lower bound](PLAN.md#lower-bound-with-arbitrary-signed-clocks)
finds a long stretch between the centers of the
bends. It tests the change in slope at several
positions there. A fixed number of nearby shifts
cannot keep this change flat enough, even with huge
weights of opposite signs. One shift has to be at
least of order M^(1+2/k) away and still contribute
substantially to the bend. That costs time of order
the **cube** of the distance. Small timing errors can
then spoil the cancellation of large gains and losses.

To [attain all three rates](PLAN.md#match-the-orders-using-k-pairs),
choose k−1 positive shifts at equal steps and one
negative shift. Choose the last shift by solving
a cubic equation, then adjust the times to cancel
the unwanted slope and successive changes in the
bend. This works for odd k too.

## The best leading constant with two pairs

The [two-pair proof](PLAN.md#the-fastest-two-pair-comparison)
gives a more precise answer. The ratio of the
shortest possible wait to

    M⁶/(16√2)

tends to one. Near this limit the two shifts must
point in opposite directions and have nearly equal
sizes. After cancellation the first unavoidable
error comes from a fourth power. Centering it near
M/2 and changing the quadratic term balances its
extremes. Two test inputs in the limiting calculation
show that no choice of the lower powers and common
adjustment can do better.

Choose a factor r above 1/√2. Round J=rM² and
p=M/2 down to whole numbers. Use shifts J−p and
−J−p, with weights J³−2M²J+p and J³−2M²J−p. The
largest error tends to 1/(4r²). At M=32 with r=3/4
the shifts are 752 and −784. The maximum error is
about 0.44609 of a turn. A fractional error limit
of 3 × 10⁻¹² is safe and 4 × 10⁻¹² can spoil a match.

| r | Largest error at M=64 | Limit | All products correct at 64? |
| ---: | ---: | ---: | --- |
| 2/3 | 0.56336 | 0.56250 | No |
| 3/4 | 0.44485 | 0.44444… | Yes |
| 1 | 0.25018 | 0.25000 | Yes |

## What did the tests rule out?

All [predictions](PLAN.md#checks-before-scoring) held.
For 75 lists of shifts the [first test](moments.csv)
formed a weighted combination of changes in slope
that cancels every clock contribution exactly. If
the target square gives too large a result, **no
clock settings work**. For M=4,096, 65,536 and
1,048,576 this excluded all tested lists clustered
near zero or split between M and −3M. It never ruled
out the lists near M². Passing this test leaves the
actual choice of clocks open.

The [second test](designs.csv) checked 72 designs on
every ordered pair of inputs at M=8,16,32,64.
The two-pair formula above worked precisely for
r=3/4 and 1 on that grid. For the general construction,
the step between positive shifts is B M^(1+2/k)
rounded down. At B=4 all tested k from two through
six worked. At B=2 the first success was k=3, and
at B=1 it was k=4. The asymptotic bounds do not say
which k is fastest for a given finite range. They
also leave open the tradeoff when k grows with M.

## Replay and units

From the repository root run `python run.py 346`.
Use `python -B experiments/346-shifts/check.py --details`
to verify the saved rows. The [driver](shifts.py)
expands determinants recursively and uses interpolation
to set the clocks. The [checker](check.py) sums over
permutations and solves the clock equations by
elimination. Both bound the square roots using integers.

Columns ending in 9 give billionths rounded down.
In the first table multiply the normalized V by two
raised to the saved exponent. A result of at least
one excludes that list. In the second table S is
the positive step or J. Multiply `peak9` in units of billionths by S³ for
the largest absolute weight and divide by eight
for the wait. The error is in turns. Multiply
`speed9` in billionths by M S³ for the maximum sensitivity to
fractional clock errors. Divide `tolerance9` in billionths by M S³
for the fractional error threshold. Stay strictly
below it. Failed designs have zero tolerance.
