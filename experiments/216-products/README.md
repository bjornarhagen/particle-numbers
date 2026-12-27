# 216 · One prime power is enough

**A ring of 50 slots has just two closest pairs. So does one of
115 slots, or 575.** All three lengths are composite. The same
rule holds at every length n satisfying these two conditions.

* Three does not divide n.
* Some prime p≥5 contributes a factor pᵉ≥23 in n. For example,
  5² or 23 alone suffices. The other factors can be arbitrarily
  large.

As in [172](../172-precision/), give each ring a table of directed
triple counts. Compare rings whose tables differ, by the largest
difference of the paired window readings up to width floor(2n/3).
The pairs hardest to separate at that resolution use **three marks
or three empty slots**. In each case put those three positions at

    0, floor(n/3)−1, floor(2n/3)−1.

Reflect to get the other member. Ignore shifts around the ring.
This conclusion is about the precision needed to distinguish
tables. It gives no law for the motion of a wave.

At n=75, although 25 divides the length, three also divides it.
[188](../188-columns/) gives twenty closest pairs there.

## What would a false answer look like?

Take n=50. After a permutation of the positions, [178](../178-nearest/)
tells us exactly what to check. Compare each ring with its own
mirror. At every pair of offsets, the difference between the
two triple counts must agree with that for A={0,1,5}.

Pair opposite positions into 25 columns. Count how many marks
are in each column. If we add one mark per column, leaving two
in columns 0,1,5, this projection gives exactly the same differences
as A. Why? In the product of three counts, the new terms involve
at most two of the original columns. Their sums stay the same
under reflection. The projection alone cannot tell a 28-mark
ring from our three-mark example by this test.

Now separate the two positions in each column by parity.
In the 28-mark ring take every even position and both positions
in the three special columns. Weight triples by +1 if their
last two positions have the same parity and by −1 if opposite.
At offsets 5 and 4 in the projection the weighted differences
for the example and the alternative are +1 and −1 respectively.
The [controls](controls.csv) record these modulo five as 1 and 4.

## Why the test extends to many positions per column

1. Pick the entire power M=pᵉ in n, with remaining factor h.
   Number each position by its remainders modulo M and h.
   They identify the position uniquely. There are M columns
   with h positions each. The [larger](../197-powers/) and
   [smaller prime-power](../211-smallpowers/) arguments apply
   to **counts** until their final binary step. They say that
   modulo p all but the three special columns have the same
   count, after allowing for symmetries.
2. Instead of parity use any nonconstant frequency in the
   h positions of a column. The [proof](PLAN.md) works with
   roots of unity in an extension field modulo p. It couples
   that frequency to its inverse and the unweighted counts.
   The result over all offset pairs is a matrix of rank four
   supported on just six nonzero positions in each direction.
3. This matrix uses three shifts of one signal and three
   reflected shifts of another. If those six vectors were
   independent the matrix would have rank six. Their span
   can therefore have at most one direction beyond the
   four already visible. That gives two independent equations
   restricting where shifted signals can be nonzero.
4. Solving the two equations leaves three possibilities.
   The signal can be confined to A, confined to a different
   pair of positions, or have a constant background in addition
   to A. The two exceptional positions for a signal and its
   partner would force nonzero entries on incompatible rows.
   A constant background would require three frequency factors
   to agree, which happens only for the constant frequency.
5. Hence every column outside A has zero signal at every
   nonconstant frequency. Each such binary column is either
   empty or full. Their counts agree modulo p and a full
   column has h marks, coprime to p. They all make the same
   choice. Returning to integer counts, a single triple
   difference of +1 rules out full columns and requires one
   mark in each special column. The original offsets then
   fix their placement.

## Independent checks

The [rank checks](ranks.csv) give four for every one of 116
field comparisons. The common frequency factor worked only
at the constant frequency. The [shift tests](columns.csv)
checked 2,516 possible lines for the remaining direction.
All gave the predicted dimension and support, including the
exceptional cases. Bit i of `support` indicates whether a value
at position i can be nonzero.

The [400 controls](controls.csv) include both orientations and
complements, and fake projections with at least p extra positions
per column in the larger cases. The unweighted column comparison
accepted all sixteen alternatives. Every one failed at a
predicted weighted comparison. The listed `projected` count
uses ordinary integers, while `mixed` is reduced modulo p.

[products.py](products.py) follows the ratios between positions.
[check.py](check.py) solves sparse systems, counts triples with
cyclic bit shifts and rechecks every alternative. Use
`python run.py 216` and `python -B experiments/216-products/check.py --details`.
The general result depends on the analytic argument and on the
earlier coefficient checks in 180, 197 and 211.
