# 224 · When a column is invisible at almost every frequency

**The two closest pairs are forced even when the only big prime
factor is 7, 11 or 13.** Here n is coprime to three and divisible by
at least one of those primes. Use the [paired readings](../172-precision/)
and compare rings with different directed triple tables. Ignore
rotations. The closest pairs consist of the three marks

    0, floor(n/3)−1, floor(2n/3)−1

and their mirror, or the same placements with marks and empty
slots exchanged.

## What gets lost in a column

Suppose 7 divides the length. Put positions 0,7,14,… in one
column, positions 1,8,15,… in the next, and so on. The first
projection in [222](../222-shortpowers/) determines all seven
counts modulo seven up to a few explicit choices. But the same
count might describe either one mark or eight. And moving marks
around in each column has no effect on the count.

The second measurement sees those movements. Give each position
a weight varying periodically along its column. Compare two
opposite frequencies. The change of triple counts under reflection
tells us about a product of the two corresponding signals. The
[argument](PLAN.md#why-four-columns-might-suffice) compares
both their values and first derivatives. This reduces a problem
involving a potentially long ring to a system of linear equations
with just **four unknowns**. The trick only works when a particular
derivative W is nonzero.

The coefficients use arithmetic modulo the prime p. Some
frequencies require an extension of that field. To check them
all we used polynomial determinants and greatest common divisors.
If p is the largest remaining prime and n=p h, earlier cases leave
only multiples for which h divides the listed H.

| p | H | Roots with W≠0 | Determinants needed | Orders where W=0, with counts |
| ---: | ---: | ---: | ---: | --- |
| 13 | 3080 | 3075 | 1 | 1 (one), 7 (two), 14 (two) |
| 11 | 280 | 277 | 2 | 1 (one), 10 (two) |
| 7 | 40 | 39 | 2 | 1 (one) |

For **each** root with W≠0 the equations fix the product.
In particular, the signal from any column outside the three
special ones vanishes at that frequency. Only the exceptions in
the last column remain possible.

## Why the exceptions do not produce extra marks

At p=13 all exceptional frequencies repeat after 14 steps or
sooner. Therefore every ordinary column has period dividing 14.
We need only try all 16,384 binary strings of length 14,
retaining those whose frequencies all belong to the exceptional
set. Only two survive, all zeros and all ones. At 11 we tested
1,024 strings of length ten with the same result. At 7 only the
constant frequency was available from the start.

This step really uses the binary condition. Both longer cases
have nonconstant examples with field values. Add the frequency
−1 to the allowed set and even a binary alternating column can
pass in all three cases.

The ordinary columns have equal counts modulo p. Since p does
not divide h, they are either all empty or all full. With the
chosen orientation of the reflection, the full case would need
a product of three nonnegative integers to equal −1. The empty
case requires each special column to contain exactly one mark.
A single directed triple comparison now fixes the actual three
positions up to rotation.

## Why two determinants were needed

A separate check after scoring located **both** first misses at
the period-two frequency α=−1. The first determinant uses
coefficient rows (0,j) for j=1,2,3,4. Denote the columns for
a,b,c,a² by A,B,C,D in this paragraph.

* At 7 the first four rows have D=4A+3C. In fact this holds
  for every (0,j). Under simultaneous inversion of z,w the
  target signals swap when α=−1. Thus A,C,D are odd under
  inversion and B is even, by the formulas in the plan. On the
  row family (0,j), an odd column has only three independent
  entries before imposing the zero first derivative at w=1.
  That derivative vanishes because the calculation already
  enforces the value and derivative there. This holds separately
  for all columns by substituting the five independent choices
  of (1,a,b,c,a²) used by the checker. So A,C,D can span at most
  two dimensions on this family. Row (1,3) breaks the relation,
  giving 4 on the left and 2 on the right modulo seven.
* At 11 the first four rows have D=8B+4C. Already (0,5)
  breaks it with 5 on the left and 0 on the right. This failure
  is specific to the four chosen rows.

These are relations among the **columns** at one frequency.
The full equations still have rank four. The first derivative
W at this frequency is 8 before reduction, so −1 is outside the
exceptional roots in the last column of the table.

## Recheck

Run `python -B experiments/224-mixedroots/check.py`. The driver
expands the polynomials directly. The checker solves the two-by-two
systems at 21 suitable elements of quadratic fields and reconstructs
the degree-20 coefficients by interpolation. For this it uses
(a,b,c)=(0,±1,0),(0,1,1),(±1,1,0). It independently verifies
[all five determinants](ranks.csv), [56 possible orders](roots.csv)
and [36 controls](controls.csv). In the determinant records row
(i,j) is encoded as p i+j, and polynomial coefficients run from
constant to highest degree. The first driver run stopped before
writing results because a signed index in the direct comparison
lacked a modulo operation. The rerun wrapped both coordinates.

The cases left outside this argument and the preceding studies
are divisors of 40. This concerns measurement precision, without
classifying exact triple-table ties or subsequent winding.
