# 180 · Exactly two closest pairs at every prime length

**For a prime number p≥7 of slots, there are exactly two pairs of
rings closest under the equal-weight measurements of [172](../172-precision/).**
Count rotations as the same ring. The first pair uses three marks
and their mirror image. The other pair comes from exchanging marked
and empty slots in both rings.

For instance on eleven slots the three marks are at 0,2,6. The
mirror can be written as 0,4,6. The other pair leaves just those
positions empty. On a general prime ring use

    {0, floor(p/3)−1, floor(2p/3)−1}.

The result is specific to a measurement. At each site count the marks
in two windows of lengths s and t ending there, square the longer
count, multiply by the shorter count and average over sites. Divide by
s²t. Take all 1≤t≤s≤floor(2p/3) and measure distance by the largest
absolute reading difference. The minimum positive distance is

    2 / (p floor(2p/3)² floor(p/3)).

[178](../178-nearest/) proved the mirror relation at every length,
including composite lengths. The new step is **how many marks can a
closest ring have?** At fifteen slots the two six-mark masks 4757 and
4773 also attain the minimum. The restriction to primes matters.

## A short route through the proof

The [full argument](PLAN.md) reduces the problem to three unknowns,
independent of the number of slots. A small integer calculation
finishes it. Here is what the steps accomplish.

1. Count how many times each ordered pair of offsets finds a triple
   of marks. At the closest distance, the change in this table under
   reflection is exactly the same as for the three-mark example,
   after possibly reversing the first ring. This is the result of
   178. It says nothing yet about the total number of marks.
2. Multiply slot numbers by three and shift the marked set to have
   mean zero, all modulo p. The example becomes A={−2,−1,3}. For
   an unknown set X of m marks, use a formal series that stores the
   average of each power of the slot number. The product of three
   such series on variables summing to zero depends only on offsets.
   Reflection changes the sign of the odd terms. Thus the odd terms
   are known after accounting for the factor ρ=27/m³.
3. Take the logarithm of each one-variable series. At each new
   weight, two coefficients determine the next even and odd log
   terms. Three quantities remain free. Call them a and b for the
   changes in the first two even terms with the normalization in
   the [plan](PLAN.md#only-three-quantities-remain-free), and
   c=ρ²−1. Extra coefficients give polynomial equations for a,b,c.
   Only degrees strictly below p are used for the series. This keeps
   all the required divisions valid modulo p.
4. The exact calculation below forces a=b=c=0. Since ρ is 1 or −1,
   the remaining equations determine the power averages up to
   degree p−5 as those of A or its mirror. The difference between
   the normalized indicators of the two sets is then a polynomial
   of degree at most three on the field. Away from three positions
   this polynomial can only take two values. If p−3>6 it must be
   constant, since a nonconstant cubic can take each value at most
   three times. Thus X is the corresponding set or its complement.

The finite calculation covers p>27. We checked the equations at 23
separately and counted the possibilities directly through 19. Those
small cases also cover the exception to the cubic argument at seven.

## A failed plan and the calculation that worked

We originally expected to solve for every monomial aⁱ bʲ cᵏ up
to a suitable cutoff. This forecast failed before scoring. Even at
arbitrarily high cutoff there is a nonzero vector killed by the
matrix. The [amendment](PLAN.md#a-failed-forecast-found-before-scoring)
explains why. A formal series exp(−t)(1+t) gives the extraneous
solution to the highest-weight terms. These highest terms alone
ignore the lower terms of the actual three-mark example.

The weaker test was also set out before scoring. Instead of recovering
all monomials independently, try to recover just a,b,c. At cutoff
D=12 the 79 equations involve 101 monomials. Their rank modulo 1009
is only 43. **Just 33 rows give exact combinations that isolate
all three variables.** Each combination equals one of

    63,504,000 a,     63,504,000 b,     63,504,000 c.

The factor is 2⁷ × 3⁴ × 5³ × 7². All three combinations vanish for
a closest pair, so a,b,c vanish over every field in scope. This is
an integer identity in the polynomial coefficients. The prime 1009
was used to select rows. No inference about all primes rests on a
rank computed at only one prime.

To verify the [certificate](certificate.csv), take the extra equations
in increasing weight r and then increasing coefficient index i≥2.
Discard zero equations. Clear each remaining equation with its
least positive common denominator. For each, include multiples by
monomials of weight at most 12−r, counting a,b,c with weights 1,2,3.
Order these by increasing weight then increasing exponents of c,b,a.
Number the resulting rows from zero. The last three columns of the
file give the respective integer multipliers. Add the weighted rows
column by column and verify all 101 columns in each sum.

An additional observation after scoring is that the last used row
is 47. The multiples of the first three equations at r=6,7,8 occupy
rows 0 through 49. Thus the calculation only needs series through
degree 19. With the denominator check at each r, it already applies
for p>19. We retained the scheduled separate test at 23.

## Checks and limits

* [Ranks](rank.csv) record all seven cutoffs through 18. The three
  flags in each of the last columns give success or failure for the
  indicated powers of a,b,c in that order, modulo 1009. The integer
  combinations for the first powers are what the proof uses.
* At [p=23](primes.csv) five extra equations left only (0,0,0) among
  5,819 possible triples. At [p=7,11,13,17,19](controls.csv) we
  checked 36,148 rotation classes, with exactly four matching rings
  at each length. The two 15-slot controls match with six marks.
  Dividing by six to form an average modulo fifteen fails.
* [witness.py](witness.py) uses the inverse series for sinh.
  [check.py](check.py) instead computes power sums by the cubic
  recurrence and solves for each new coefficient by applying sinh
  directly. It retains lower-order terms even where extra equations
  require them to vanish. This keeps the integer rows comparable
  before substituting a solution. It checks the certificate by
  integer summation and rechecks the small cases using cyclic gaps.
* Run `python run.py 180` from the project root to regenerate and
  `python -B experiments/180-witness/check.py --details` to verify.

This identifies the rings at the smallest positive reading difference.
It gives no prediction of a winding change. The later [classification
for all lengths](../228-halves/) also covers composite rings.

## A shorter calculation found after scoring

The first three extra equations alone force a=b=c=0. Write F₆,
F₇ and F₈ for their left sides after clearing denominators as above.
These are rows 0, 23 and 39 at D=12, before multiplying by any
nonconstant monomial. Put L=35a+6a²+12b. Two integer identities
give a direct elimination.

    F₈ + (145+33a)F₇ + (11706+5550a+450a²+900b)F₆ = 392L
    5F₇ + (1031+300a)F₆ = 56(25L²+702L−1500a)

For every prime p≥23 these equations are available through series
degree 19. When all three F terms vanish, the first identity gives
L=0. Then the second gives a=0 and the definition of L gives b=0.
Finally F₆(0,0,c)=−1620c gives c=0. All factors we divide by have
prime divisors at most seven.

This shortcut was outside the original plan. The [checker](check.py)
now verifies both polynomial identities coefficient by coefficient,
as well as the specialization of F₆. It still checks the original
33-row certificate and the separate test at 23.
