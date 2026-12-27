# 157 · An ambiguity at every prime from seventeen

**One fixed retention hides whole sequences of histograms at every
length from 17 onward.** This includes prime rings. The restriction to
multiples of three in [152](../152-weights/) came from requiring exactly
six marks. On seventeen slots, seven marks suffice.

The retention is β≈.754878, the solution of β²+β³=1 in (0,1).
For each site add the current bit to β times the bit before it, then
β² times the bit before that, and so on. A histogram keeps the list of
results from all sites, with repetitions, after discarding the locations.
The two rings give the same histogram at every width, including repeated
laps. Comparisons use exact values of β.

## A seventeen-slot example

Start from two kinds of marks labeled 0 and 1. **Both kinds put a one
on the physical ring.** Use the labels only to choose how far to the
next mark.

| Transition | 00 | 01 | 10 | 11 |
|---|---:|---:|---:|---:|
| Gap in slots | 3 | 1 | 4 | 2 |

Read a list of labels one way and then the other, starting at a suitable
point each time. The resulting physical rings differ even if we allow
both rotations and reflections.

| Labels | Gaps | Marked sites |
|---|---|---|
| 0011101 | 3,1,2,2,4,1,4 | 0,3,4,6,8,12,13 |
| 0010111 | 3,1,4,1,2,2,4 | 0,3,4,8,9,11,13 |

If the label list has u zeros and v ones, the physical length is
3u+2v. Put u−1 zeros together, then v−1 ones, then 01. With u,v both
at least three, reversing this list changes the length of the run after
the longest stretch of zeros. For any odd n≥17 take u=3. For any even
n≥18 take u=4. In each case v=(n−3u)/2 is an integer at least three.

## Why the histograms agree

The distance between two marked sites depends only on four things.

* How many transitions l lie between them
* The label x at the start
* The label y at the end
* The count j of ones strictly between them

Add the gap rule 3+x−2y over all l transitions. The distance is
3l+x−2y−j. Reversing the label list preserves how often each choice of
these four numbers appears.

For like endpoints this follows by reversing each segment. To see why
it also works for unlike endpoints, slide a window of l labels around
the ring. Watch its count of ones. It moves from j to j+1 precisely
when a zero leaves and a one enters with j other ones between them.
It moves from j+1 to j in the opposite case. Over a whole lap it must
cross that boundary up and down equally often.

At the special retention each label specifies the value of the steady
register at its mark. Label 0 gives 1/(1−β³) and label 1 gives
1/(1−β²). Between marks that value decays by β each step. As in
[145](../145-labels/), the ordered counts for every pair of labels at
every distance determine all the finite histograms. The [proof](PLAN.md)
also covers many other gap choices.

## A way to tell them apart, and a way to defeat it

On seventeen slots the first difference in the **binary words** appears
at width seven. The changed words with both ends marked have interior
delays 2,3 on one ring and 1,5 on the other. The weights cancel because

    β²+β³ = β+β⁵ = 1.

Keep both a seven-step and a two-step reading at the same site. The
short reading sees the mark at delay one. Denoting the register by h,
sum h(7)² h(2) over the sites. The first ring minus the second gives
**−2β⁷**. This works for the whole run construction above.

Now choose u=43 and v=4. This gives 47 marks on 137 slots. Try two
arrangements of the same labels, each compared to its own reversal.

| Arrangement | Zero runs between successive ones | What two widths see |
|---|---|---|
| Long runs of each label | 0,0,1,42 | The 2/7 comparison separates the rings |
| Ones spread far apart | 9,10,11,13 | Even all nine-slot word counts agree |

In the second example any ten labels contain at most one 1. Those ten
labels give nine gaps, enough to count every nine-slot physical word
by starting at each possible offset within the first gap. We can make
the separation between ones as large as we like. **No fixed finite
collection of widths suffices across all ring sizes**, even when readings
at the same site stay together.

## Why the plastic constant appears

Think of the labels as a necklace, meaning a circular list up to rotation.
Each zero costs three slots and each one costs two. Every necklace that
differs from its reversal produces a pair of hidden rings. The gap code
preserves each transition, so distinct reversal pairs give distinct
pairs of physical rings.

On a line, adding a last label to make total weight n requires total
weight n−2 or n−3 first. A geometric growth rate ρ must therefore satisfy

    ρ^n = ρ^(n−2) + ρ^(n−3),     or     ρ³ = ρ+1.

This is the [plastic constant](https://mathworld.wolfram.com/PlasticConstant.html),
about 1.324718. Dividing the first equation by ρ^n shows why **its
reciprocal is exactly β**. On a circle we must account for repeated
patterns, remove necklaces agreeing with their own reversal and count
each remaining pair just once. The [exact count](PLAN.md#how-many-such-pairs-are-there)
uses the [Perrin sequence](https://mathworld.wolfram.com/PerrinSequence.html).
The number of pairs divided by ρ^n/(2n) tends to one.

There is a built-in way to break the match. Choose other positive
integer gaps a<b<c as in [140](../140-blind/). With coprime b,c the
growth rate uses just the two weights b,c. The special retention also
depends on a. They are reciprocals exactly when c−b=b−a. The equality
for 1,2,3 comes from this spacing condition. It need not hold for
other triples.

An exponential count can still describe a tiny fraction of binary rings.
There are at least 2^n/n rotation classes. Since ρ<2, the fraction covered
by this construction tends to zero. There may be other ways to produce
a tie.

## How many examples?

The table counts **unordered pairs from this construction**. We keep
circular label lists up to rotation, remove those agreeing with their
own reversals and divide the number left by two.

| Slots | Label necklaces | Symmetric | Distinct reversal pairs |
|---:|---:|---:|---:|
| 15 | 6 | 4 | 1 |
| 17 | 7 | 5 | 1 |
| 19 | 11 | 7 | 2 |
| 27 | 75 | 21 | 27 |
| 137 | 392,815,344,642,362 | 109,870,576 | 196,407,617,385,893 |

Two methods agreed on the [counts](counts.csv) through 200 slots. From
100 through 200 the leading approximation above was within 0.1% of
the answer when errors are measured relative to that approximation.
The retention and reciprocal growth rate agreed for gap parameters
(1,2,3) and (3,4,5). Their order reversed between the two controls
(1,3,4) and (2,3,5).

We also enumerated the 222 reversal pairs through 30 slots. Each gave
identical histograms at β through two laps. The [51 selected comparisons](probes.csv)
include 50 long-run pairs. Reading in the opposite direction or using
retention 1/2 first separated each at width seven. In the final
separated-ones example, zero in those columns means no difference
through seven. The last column is the mixed difference divided by β⁷.

Run `python run.py 157` from the project root and verify with
`python -B experiments/157-necklaces/check.py --details`. See
[159](../159-minimum/) for the exact minimum number of marks and
[162](../162-history/) for the delayed separation on 137 slots.
