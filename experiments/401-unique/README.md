# 401 · How close must an almost perfect sorter be to a grid?

**At the 38-site minimum every perfect
sorter needs equal weights. Double the
site positions around the circle and they
must form a regular grid.** Removing the
prime 137 from the allowed list leaves
both facts unchanged. It changes how far
a slightly imperfect sorter can move
away from that grid.

## What counts as a small error?

Use counts from 129 through 257, discarding
multiples of 2,3,5 and 7. That leaves 24
primes and seven composites. Take one
pure wave and send the collected power
to two ports, prime and composite. For
**each** allowed count, at most a fraction
ε may go to the wrong port. This is the
chance of a wrong answer in one reading.

An average can hide a larger error.
With 22 sites the [sorter in 400](../400-ports/)
scores 47/48 overall with equal weight
for the two groups. It always misreads 257.
Requiring certainty costs [38 sites](../398-sorter/).
Keep that minimum number as ε approaches
zero and allow all settings to vary.

Measure the largest weight or position
error after matching to the nearest regular
grid. Use radians for angles after doubling.
A common rotation is free. Each physical
site may also move by half a lap, since
this reverses its sign for all the odd
counts and we can adjust the projection
accordingly.

| Inputs | Sites | Largest possible distance, up to constant factors |
| --- | ---: | --- |
| Screened list | 38 | √ε |
| Remove 229 | 38 | √ε |
| Remove 137 | 38 | ε^(1/4) |
| Remove both | 38 | ε^(1/4) |

The fourth root shrinks more slowly.
For example, divide ε by 16 and the
square-root scale falls by four. The
fourth-root scale only halves. These
rates hold for sufficiently small errors.
The proof supplies no numerical threshold
or exact ratio of distances.

## Why one pair matters

For each prime and composite, subtract
one count from the other and divide by
two. Allow both signs. Each resulting gap
gives a test of the sites and weights.
The overlap between those two inputs must
vanish for perfect sorting. At error ε
its magnitude is at most 2√ε.

On a 38-site grid, **55 and −21 differ
by two full sets of 38**. They see the
same repeating pattern of weight errors,
but amplify a small angular change by
different amounts. Having both tests lets
us separate the effects of moving a site
and changing its weight.

Just one pair gives gap 55 in this list.

    (247−137)/2 = 55

Remove 137 and only −21 remains in that
residue class. The opposite class loses
−55 too. Now a sinusoidal change of weights
and positions can cancel the first-order
signal in **every** required test. The
[second-order test](PLAN.md#a-missing-constraint-at-q38)
uses −42, −4 and 34 to detect what remains.
The leading signal is quadratic in the
movement. The proof also constructs a sorter
whose wrong-port power is at most a constant
times the fourth power of the movement.

## Does the number 137 itself matter?

We designed another finite list to check
the effect. Keep 137, remove 163,197,221,
239,247 and add 103 and 391. All pass
the same small-prime screen, though the
promise now spans 103 through 391 and
includes only the specified counts.
This gives the fourth-root rate. Add the
prime 281 and the square-root rate returns.

    (391−281)/2 = 55

In both cases 38 sites remain necessary
and sufficient. The effect follows the
gap. These targeted tests give no evidence
for a connection to a physical constant.

## Why is the perfect grid unique?

On the original 38-site list the required
gaps fix almost every overlap between
consecutive scaled counts. The [proof](PLAN.md#why-every-perfect-38-site-arrangement-is-regular)
works out whether the missing overlaps
at 17 and 22 can be nonzero. The same
coefficient in a dependence between
39 vectors would have to be both too
large and too small, using two different
parts of the equations. Thus 38 consecutive
vectors are mutually perpendicular. This
forces equal weights and regular spacing
on the doubled circle.

## Check the results

The [23 steps](paths.csv) check the two
paths used to bound that coefficient.
The [83 lists](designs.csv) include every
settled case of 398 and the three extra
controls. All forecasts passed. The final
column gives the denominator of the
exponent. Eighty rows gave 2 and three
gave 4. Among the twenty single deletions
retaining the 38-site proof at N=129, only
deleting 137 gave 4.

From the project root run `python run.py 401`
or independently check the saved data with
`python -B experiments/401-unique/check.py --details`.
Both use standard Python. The finite checks
cover the lists, path estimates and algebra.
The limiting rates rely on the proof.
