# 178 · The closest distinguishable rings are always mirrors

**At the exact precision limit of [172](../172-precision/), two
different triple tables can only come from rings that are mirror
images up to rotation.** This works at prime and composite lengths
alike. A real exception appears in an intermediate frequency test
at eight slots. Even there the final result survives.

This compares normalized measurements made by counting marks in two
windows ending at the same site. Square the longer count, multiply
by the shorter one and average over sites. Divide by the product of
the three widths. Use all lengths through K=floor(2n/3), where n≥6
is the number of slots. The distance is the largest absolute difference
over this list. Rings with identical directed triple counts already
agree exactly. We are comparing the closest pairs **above** zero.

## Why the same triangle keeps appearing

Write h=floor(n/3). The [sharp distance](../172-precision/) is
2/(n K² h). Three almost equally spaced marks attain it. Put them
at 0,h−1,K−1 and compare their reflection.

Now suppose a different pair of rings meets this limit. The gaps in
their raw readings are integers. Pair counts and parity force all the
readings retained in 172 to agree except one. At widths K and h there
is a difference of exactly two raw units, up to sign. Subtraction
recovers each directed triple count. The two rings have the same mark
count and the same pair counts, so all the marginal sums cancel in
these subtractions.

Consequently **the entire difference in their triple counts** is the
one from the three almost equally spaced marks. Wherever these three
gaps occur in one direction there can be a one-count imbalance with
the opposite direction. All other directed shapes balance exactly
between the two rings. This remains true even when the rings have many
more than three marks. See the [reconstruction argument](PLAN.md#just-one-oriented-triangle-can-change).

## A mirror test in frequency space

For each frequency k put a unit arrow at every mark j, with angle
2πkj/n. Add the arrows to get X(k). Reflection conjugates the sum,
which flips its imaginary part. Translation rotates it by a fixed
angle times k. We want to remove translations from the comparison.

Multiply three such sums whose frequencies add to zero modulo n.
This product is called the bispectrum. Translation has no effect.
It is also a Fourier reading of the directed triple counts.

* Equal pair counts force the two products to have equal lengths.
* The difference between them is exactly that for the three-mark
  mirror comparison. It is purely imaginary.
* Two complex numbers of equal length with a nonzero purely imaginary
  difference must be conjugates.

It suffices to test frequencies 1,k,−1−k for k from 1 through n−2.
If every such difference is nonzero, the conjugate comparison at
frequency k fixes the next one, up to the same rotation per step.
After a whole lap, the rotation must correspond to shifting the ring
by a whole number of slots. That leaves only a reflected input. The
[proof](PLAN.md#frequency-test-for-reflection) makes this propagation
precise.

### When can a comparison vanish?

At a prime length a [short calculation modulo that prime](PLAN.md#independent-prime-check)
rules out every vanished difference among nonzero frequency triples.
At composite lengths a different argument is needed.

When three divides the length, the three nearly equally spaced marks
give two simple Fourier formulas according to whether three divides
the frequency. Both imply a nonzero comparison. Otherwise multiply
all the slot numbers by three modulo n. This just reorders the slots
and frequency labels. The three marks become 0,1,5 after translating.
The corresponding polynomial factors as

    1+t+t⁵ = (1+t+t²)(1−t²+t³).

This leads to [an exact list of exceptions](PLAN.md#only-eighth-roots-can-cause-the-loss).
A comparison vanishes only if eight divides the length and three does
not. Then the frequencies must be 1,3,4 or 7,5,4 in any order, measured
in units of n/8. Conversely each of those twelve comparisons vanishes.

For example, at n=16 the triple 2,6,8 gives no information about
orientation. Every triple starting at frequency one still works.
Only at n=8 does the exceptional list interrupt the argument. At
that size a direct enumeration of all 36 binary rotation classes
gave exactly two closest pairs. Both were mirrors.

## What the tests found

The [frequency checks](roots.csv) covered 182,660 ordered triples at
sizes 6 through 80 and 137. All frequencies were nonzero and summed
to zero modulo the length. Exactly 84 comparisons vanished, at lengths
8,16,32,40,56,64,80. Only two vanished in the frequency-one tests.

The [ring counts](census.csv) examined 177,074 rotation classes. There
were 31 [closest pairs](examples.csv), each a reflection.

| Search | Number of pairs | Marks |
|---|---:|---|
| All inputs at six slots | 1 | 3 |
| All inputs at 7 through 19, except 15 | 24 | 3 or all but 3 |
| All inputs at 15 | 4 | 3, 6, 9 or 12 |
| Six marks only, at 20 through 31 | 2 | One pair each at 21 and 27 |

The additional six-mark examples at lengths 15,21 and 27 follow the
[gap orders of 126](../126-gaps/). Complementing every bit preserves
the size of the difference since the lower moments agree. These tests
alone cannot tell us all possible mark counts on larger rings.

Run `python run.py 178` from the project root and verify with
`python -B experiments/178-nearest/check.py`. The [driver](nearest.py)
compares all triple tables and uses cyclotomic remainders. The
[checker](check.py) uses measured window counts and sums of powers
of primitive roots. Neither search assumes that a closest pair
consists of reflections.
