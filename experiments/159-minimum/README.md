# 159 · How many marks can hide forever?

**Seven marks suffice on every prime ring from seventeen onward except
nineteen.** Nineteen needs eight. This counts the fewest marks allowing
two rings to look identical at every width of the register.

At a site, add the current bit, then r times the preceding bit, then r²
times the bit before that and so on. At each width keep the histogram
of all readings, including repetitions, without tracking the sites.
We can choose any one retention 0<r<1 in advance. Both rings use that
same r forever. We identify rotations and keep distinct reflections.

| Number of slots n | Minimum marks |
|---|---:|
| 1 through 14 and also 16 | No pair exists |
| 19 or 28 | 8 |
| Multiples of three from 15 | 6 |
| All remaining lengths | 7 |

The retention may depend on the length. A different question is how
many marks suffice at a *given* retention. [157](../157-necklaces/)
provides examples for one value at every length from seventeen, often
with more marks than the minimum in the table.

## Why a scarce label can give the ring away

Imagine running the register from the infinite past. Write down the
steady reading at each mark. Use the same label for equal readings.
These labels give more than a histogram. The all-width observation
determines how often each ordered pair of labels occurs at each lag,
by the [projection argument](PLAN.md#the-lower-bound-for-an-arbitrary-size).
The reason is that each extra lap gives another linear combination of
the same two readings. Infinitely many directions determine a finite
collection of points.

A label occurring just once gives an origin. Its lag counts to all
the marks recover their positions. On an **odd** ring even a label
occurring twice suffices. Align its two sites on both rings at 0 and h.
At lag i the counts from that label give x(i)+x(i+h). If a second
mask y gives the same readings, their difference f=x−y obeys

    f(i+h) = −f(i).

Stepping by h returns to the start after an odd number of steps. Thus
every entry of f equals its own negative. This rules out two distinct
rings. On even rings the shift may have even order.

With at most five marks and no unique label, the only nonuniform cases
have label counts 2+2 or 2+3. Their numbers of adjacent equal pairs
already determine the cyclic order. Given successive labels with
values U,V, the gap g is fixed by V=1+r^g U. One label forces equal
spacing. With six marks, [152](../152-weights/) gives exactly the
multiples of three from fifteen on. Complementing the bits sends
each reading to the total weight minus that reading. So it suffices
to exclude examples up through half the ring size.

## Why nineteen is special

At seven marks on an odd ring the only possible nonuniform split
is 3+4. If all three of the minority label are isolated the other label
forms runs of lengths 1,1,2 up to rotation. That determines the order.
Otherwise both labels occur next to themselves. Call their two same-label
gaps b and c with b<c. The shorter cross gap a satisfies 1≤a<b and the
longer is b+c−a. The two cross transitions occur equally often. This
leaves just two possibilities for the length.

    n = 3c + 4b    or    n = 4c + 3b,    c>b≥2.

For n=19 only b=2 could work and neither equation gives an integer c.
This explains why a seventh mark still cannot hide. For n=28 we need
the finite test below because the odd-ring argument need not apply.

## The finite part of the proof

For each remaining size and count, enumerate the rotation classes and
keep pairs with matching gap multisets and equal ordered pair counts.
Both are necessary for the histogram equality. The resulting
[comparisons](small.csv) cover 46,711 rotation classes. We included
nineteen as a check.

| Slots | Marks | Rotation classes | Candidate pairs | Left unresolved |
|---:|---:|---:|---:|---:|
| 14 | 7 | 246 | 150 | 0 |
| 16 | 7 | 715 | 368 | 0 |
| 16 | 8 | 810 | 537 | 0 |
| 19 | 7 | 2,652 | 1,312 | 0 |
| 28 | 7 | 42,288 | 21,446 | 0 |

Two independent polynomial tests rejected all 23,813 candidates over
the **whole interval** 0<r<1. The [driver](minimum.py) compares power
sums of one-lap readings at marks at each lag. The [checker](check.py)
compares lists of windows ending at marks. If a word is more common
on one ring, some different word must have exactly the same weighted
sum on the other ring. Each match requires a root of a polynomial in
r. Intersecting the possible roots eliminates the candidates. Both
arguments only need necessary conditions.

## Constructing all the examples

Use the [two-label method](../157-necklaces/). Arrange u zeros and v
ones as u−1 zeros followed by v−1 ones followed by 01. Compare with
the reversed label list. Each label represents a mark. Give 00,01,10,11
the respective gaps c,1,b+c−1,b and use the [special retention](../140-blind/).
The length is cu+bv. On nineteen slots, for example, take three zeros
and five ones with b=2 and c=3. At twenty-eight take four of each with
b=2 and c=5.

The [parameter table](PLAN.md#constructions) covers every eligible
length. The [examples](examples.csv) through 200 slots include 185
explicit pairs. In each mask bit i marks slot i. We verified that the
rings differ up to rotation and agree on the ordered label counts
at every lag. The construction and the lower bounds together give the
all-length result.

From the project root run `python run.py 159` and
`python -B experiments/159-minimum/check.py --details`.
