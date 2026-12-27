# 389 · Which ring sizes change winner?

**Once alternation takes the lead it keeps
it.** In this motion a small change at one
dip reverses sign at the next. Compare how
fast small changes grow as we vary the
shape of a stationary wave from almost
uniform to deeply dipped.

Take an even number m of identical cells
and n turns around the whole ring, with
2n>m. Alternation is fastest throughout
on two cells and on four cells with three
turns. In every other case it starts behind,
ties for first place at one shape, then
wins alone.

On six cells with six turns, for example,
one pair beats alternation near uniform
length. With twelve turns two pairs beat
it. The two pairs fall behind one at a time.
Each pair represents two opposite phase
angles for changes from one cell to the next.

## Why 97 stands out

An odd ring cannot alternate all the way
round. After 97 reversals the change would
return with the wrong sign. **Double the
ring to 194 cells and double its turns.**
Now the alternating motion fits. Compare its
growth rate with those of the motions that
already fit the original 97 cells.

At one turn per cell, 29 pairs on the
original ring can beat that reference.
At eight turns per cell, 35 can. There is
just one more possible pair. It takes
**3,327 turns on 97 cells** to include it,
so the reference ring has 6,654 turns.
These wins all occur for sufficiently
shallow dips.

| Cells | Pairs at 8 turns per cell | Possible pairs | Least total turns to include them all |
| ---: | ---: | ---: | ---: |
| 96 | 35 | 35 | 590 |
| 97 | 35 | 36 | 3,327 |
| 98 | 35 | 35 | 245 |

The [128 ring sizes](thresholds.csv) have
their highest required turns per cell at 97.
The reason is arithmetic. Label a pair
by the phase angle 2πℓ/m with m/2<ℓ<m
and its opposite. The last possible index
is the integer just below m√3/2. For 97
cells this cutoff barely exceeds 84.
Put δ=3m²−4ℓ². At ℓ=84 we get δ=3, the
smallest possible positive value. The
last pair needs

    n² > 3m⁴/(8δ) + m²/8 − δ/32.

Small δ makes the first term large. The
two adjacent sizes give δ=92 and 588.
[Two integer recurrences](PLAN.md#how-many-turns-can-the-last-pair-require)
show that the least turn count can grow
like m² along one sequence of sizes and
like m to the power 3/2 along another.

## A test for any pair

Put v=(ℓ/m)²−1/4. A pair beats alternation
for some shape exactly when

    (2n/m)² (1−2v) > 1−v².

If it does, it beats alternation near
uniform length and crosses its rate exactly
once. Equality in this test gives a tie
only at the excluded uniform limit. The
motion that repeats unchanged from cell
to cell always loses to alternation.

The [one-cell test of 382](../382-transition/)
compares a number R with a fixed level
for each pair. The [critical shape of 386](../386-crossing/)
has R=0. Here we prove that R decreases
strictly along the whole family at fixed
phase advance per cell greater than π.
The shape parameter is the ratio of two
gaps between the stationary roots. The
proof [differentiates two integrals](PLAN.md#the-derivative-table)
whose limits move with the shape. Including
the motion of the endpoints cancels the
singular terms. A [polynomial sign test](gradients.csv)
then gives the direction of change.

The result concerns linear growth with
positive damping. It leaves open which
pair leads when several beat alternation,
the numerical location of each switch,
and whether the wave later loses turns.

## Reproduce

Run `python run.py 389` or
`python -B experiments/389-switches/check.py --details`.
The [driver](switches.py) uses polynomial
division and the integer pair test. The
[checker](check.py) uses exact elimination
on a grid and compares the limiting Fourier
eigenvalues. The four derivative identities
passed. Of 132 coefficients, 69 were
negative and the rest zero. All forecasts
passed.
