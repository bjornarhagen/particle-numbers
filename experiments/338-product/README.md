# 338 · Can three waves check 2 × 3 = 6?

**Yes. Multiply the arrows before the movies start.**
One fixed comparison then checks any proposed product
in the quadratic movie. Starting the movies separately
changes the answer. Even with feedback, no fixed
budget of noisy readings in our model guarantees 51%
accuracy on every triple.

## Watch the two clocks

Take waves making two and three turns. At every place
add their directions to make a wave with **five turns**.
Subtract instead to make another with **minus one**.
These are pointwise multiplication and multiplication
by a conjugate. [58](../58-multiplication/) explains how
**composition** would directly make six turns by using
one wave's direction as a position on the other ring.
Here we use arrows at the same place.

Start the [quadratic movie](../27-revivals/) on each
new wave. At the starting point one arrow spins 25
times per cycle and the other once. In a quarter
cycle the faster one gains **six turns**.

During that quarter cycle scan a third, still wave
backwards once around its ring. For six turns it
keeps pace. For seven it slips by a full turn.
Average the arrow showing the difference of these
directions over the whole scan and measure its length.
The result is **one for a match and zero otherwise**.
The starting directions do not matter. In general

    [(a+b)²−(a−b)²]/4 = ab.

This measures a turning rate. No wave with ab spatial
turns has to appear. The device assumes two prepared
fields, the specified rotating branch of the wave
equation, stable phases and an accurate scan. Measuring
the length can take [four brightness averages](PLAN.md#combine-before-playing-the-movie).

## What fails if we start the movies separately?

At one place and time each angle involves only its
own count and the square of that count. Multiplying
arrows in the detector adds these angles. We can also
combine many products and process them continuously
before adding independent uniform errors.

Challenge the detector with many equally likely input
pairs. Compare correct products with answers too large
by 6, then 24, then 120, continuing with the factorials.
At each step first take the range arbitrarily large.
The [proof](PLAN.md#why-separate-movies-lose) shows why
the probabilities of yes come together. Rational
phase coefficients eventually ignore the whole extra
amount. For irrational coefficients averaging over the
input pairs makes the rotating terms cancel on both
lists. Even a program that changes its settings after
each reading must fail somewhere. We assume a common
bound on the **expected** number of readings per input
and fixed positive noise widths.

With a known range we can supply a [table of answers](PLAN.md#a-control-supplied-with-the-range).
For inputs from one to eight we used all 64 products to
prepare weights on 4,096 triples of positions. Even the
still waves then passed every test through 64. Using
63 marks on the third ring gave two false hits. It
accepted 1 × 1 = 64 and 8 × 8 = 1.

## Can one random look work?

Use the two new movies and keep the initial difference
arrow as an exact reference. Look once, uniformly at
random during the scan. Compare the direction to that
reference with uniform error up to 1/8 turn on the
final reading. A match always lands within 1/8 turn.
For a wrong answer the arrow makes a whole number of
turns, so it lands there **one time in four**.

Say yes four times in five inside this arc and never
outside. That scores **80% on every triple**, the
[best possible guarantee](PLAN.md#one-noisy-direction)
for this one angle with any random timing. Or require
four independent readings to land in the arc. Matches
always pass and false answers pass once in 256.

Equal clock marks can give surprises. Suppose a,b
reach eight and c reaches 64. All 64 marks together
give a perfect average in the quadratic case. One
random mark out of 64 admits a false answer off by
32 half the time under the simple arc rule. At 128
marks every wrong answer is back down to one in four.
In general the first grid giving that guarantee has
twice the size of the smallest power of two covering
all possible products.

### Seven failed guesses about the clock

For a,b up to M and c up to M² we expected fewer than
26% false acceptances at 2M²−1 marks for every tested
M from eight up. At **9, 12, 16, 19, 23, 26, 30** the
worst case reached **13/49**, about 26.53%.

The explanation after scoring is that all seven grid
sizes are divisible by seven. Take M=16. The 511 marks
visit only seven different directions for a discrepancy
of 73 turns. The arc rule accepts zero with certainty
and each of the two closest directions with probability
3/7. That gives (1+6/7)/7.

This is the worst possible at 2M²−1 marks. The number r
of directions is an odd divisor of the grid size greater
than one. Neither three nor five can divide it, since
twice a square never leaves remainder one modulo either.
Thus r≥7 and the [exact acceptance](PLAN.md#what-if-we-only-have-l-clock-marks)
is 1/4+3/(4r²). Equality with 13/49 requires seven
directions, possible precisely when M leaves remainder
two or five on division by seven.

## When the movies run a little slow

The [finite radius movie](../27-revivals/) slows
the faster arrow more. The product falls behind by
a fraction of a turn or even several turns. We use
the full continuous average again. Accept a length
above 2/π, about 0.637. A lag of half a turn is
already too much.

For a,b up to eight and c up to 64, the slowest
case relative to the desired product is 8 × 8.

| Radius | Greatest lag in turns | True products missed | Can one common adjustment work? |
| ---: | ---: | ---: | :--- |
| 62 | 1.0315 | 6 | No |
| 63 | 1 | 6 | Yes |
| 64 | 0.9699 | 6 | Yes |
| 89 | 0.5089 | 1 | Yes |
| 90 | 0.4978 | 0 | Yes |

Run the reference a little faster in the product
channel. At radius 63 add about 0.500126 turns over
the scan, halfway between the smallest and largest
lags. Now the worst mismatch on a true product is
just under half a turn. A wrong answer differs by
more than half a turn.

In general the [sharp radius test](PLAN.md#how-much-radius-does-the-movie-need)
without adjustment is R>√2 (M²−1/2). With the
adjustment the smallest working integer radius is
**M²−1**. The tolerance to an extra rate error there
shrinks like 1/(2M⁴) turns per scan. The physical
duration in the finite model is πR² in the original
time units. No computational advantage follows from
this idealized comparison.

### Seven failed guesses about missed products

At radius M²−1 we predicted at least one in ten true
products would fail without adjustment. Every tested
M from eight up came in below that. The [lag table](lag.csv)
gives the counts before any correction.

| M | 8 | 16 | 31 | 32 | 64 | 127 | 128 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Misses out of M² | 6 | 21 | 55 | 66 | 231 | 861 | 861 |

Here is why, after scoring. Both inputs have to be
near the top. Using √(R²+n²)≤R+n²/(2R) in the lag
formula gives

    lag < ab(a²+b²)/(2R²) ≤ (a+b)⁴/(16R²).

The last inequality follows by expanding (a+b)⁴−(a−b)⁴.
Thus a miss requires a+b>1.68√(M²−1), since 1.68⁴<8.
For M=128 that means a+b≥216, leaving only a triangular
corner of 1+2+⋯+41=861 pairs. In fact counting this
corner gives every entry in the table.

As M grows, set x=a/M, y=b/M. Expanding the square
roots gives lag xy(x²+y²)/2 with uniform error O(1/M²).
Thus the missed fraction tends to the area in the unit
square where (x+y)⁴−(x−y)⁴≥8. The boundary has area
zero since each positive x gives at most one y on it.
This region contains the triangle x+y≥1.683 and lies
within x+y≥1.68. Indeed on the smaller triangle
|x−y|≤0.317 and 1.683⁴−0.317⁴>8. These two areas
put the limiting fraction **between 5.02% and 5.12%**.

Run `python run.py 338` or
`python -B experiments/338-product/check.py --details`.
The [driver](product.py) and [checker](check.py) agreed on
71 lag comparisons, 31 [clock ranges](aliases.csv)
and 28 [prepared controls](controls.csv). All other
[predictions](PLAN.md#tests-before-scoring) passed.
