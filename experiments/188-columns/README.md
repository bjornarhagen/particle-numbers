# 188 · The closest pairs when three divides the length

**Divide the ring into three equal arcs. Count positions one third
of a ring apart as a column. Every closest pair has exactly two
partially filled columns.** One column contains one mark, the next
one backward contains two. All other columns are empty or full.
There is an exact rule for which ones are full.

Use the [normalized readings of two windows](../172-precision/) and
consider pairs with different directed triple tables. The distance
between two rings is the largest absolute difference over those
readings. [178](../178-nearest/) proved that a closest pair must
consist of a ring and its reflection up to rotation. We count each
unordered pair only once.

For a length n=3h with h≥2 we get **exactly φ(h) closest pairs**,
where φ(h) counts the numbers from 1 through h−1 relatively prime
to h. For each such m there is one pair with 3m marks.

| Ring length | h | Possible mark counts | Pairs |
|---:|---:|---|---:|
| 6 | 2 | 3 | 1 |
| 15 | 5 | 3, 6, 9, 12 | 4 |
| 18 | 6 | 3, 15 | 2 |
| 21 | 7 | 3, 6, 9, 12, 15, 18 | 6 |
| 27 | 9 | 3, 6, 12, 15, 21, 24 | 6 |
| 42 | 14 | 3, 9, 15, 27, 33, 39 | 6 |

The drop from four at fifteen to two at eighteen has a precise
cause. A step of two or three can never visit every column when
there are six. On seven columns every nonzero step works.

## Make the nine-mark example on twenty-one slots

Start with a single mark at slot 0. Skip back one column and leave
only slot 20 empty in that column. Its two marks are at 6 and 13.

We need m=3. Take the unique step d for which m steps go back one
column modulo seven. Here d=2 since three steps of two reach six.
Fill the two columns visited before arriving at six.

| Slots | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 0–6 | ● | · | ● | · | ● | · | ● |
| 7–13 | · | · | ● | · | ● | · | ● |
| 14–20 | · | · | ● | · | ● | · | · |

Reverse the walk around this ring to get its partner. Compared
with the three-mark example we added six marks, yet the change
under reversal in every ordered triple count is identical. The two
rings still differ by only two raw units in just one paired reading,
at widths 14 and 7.

## Why no other patterns survive

The [proof](PLAN.md) uses all the changes in triple counts under
reversal. Call this table the defect. A closest ring can be oriented
to have the defect of the basic three marks at 0,h−1,2h−1.

1. **Count marks by remainder on division by three.** The defect
   determines the product of the three differences between class
   counts. It is −2. The three counts must be consecutive integers
   in a prescribed cyclic order. A second sum then fixes every pair
   count modulo three.
2. **Count the columns modulo three.** Put a coefficient one at
   each marked position in a polynomial X. Pair counts give a product
   of two copies at opposite frequencies. Triple counts give a
   product of three. We need the residues of the coefficients of X
   after folding the ring into h columns. The key identity modulo
   three is z^(3h)−1=(z^h−1)³. Each root comes with three times
   the multiplicity needed for this folding. This leaves enough
   information after division and a square in the proof to force
   the folded polynomial to be a shift of 1−z⁻¹. Its only nonzero
   coefficients modulo three are 1 and 2. This step also works
   when h itself is a multiple of three.
3. **Locate the two partial columns in the original ring.** Fix
   one offset at h. Comparing the two lowest nonzero frequencies
   of the remaining offset forces the one missing slot to lie
   immediately before the singleton. Otherwise the positions could
   agree in the folded picture and miss in the actual ring.
4. **Determine the order of full columns.** The preceding steps
   fix every frequency outside the multiples of three. Mixed triples
   of frequencies give a real part at each remaining frequency
   after division by a known factor. Taking triples from these
   remaining frequencies gives a multiplication rule for points on
   the unit circle. Going around once runs through all h roots of
   unity in fixed steps d. This forces d relatively prime to h and
   gives exactly the full columns above. The same calculation works
   backward, proving that every predicted example is a solution.

## Independent checks

The [direct search](census.csv) covered all 117,100 rotation classes
at lengths 6,9,12,15,18 and 21. Every accepted orientation matched
the predicted mask and every prediction appeared. A separate
[test of 267 constructions](examples.csv) included rings of up to
729 slots. Each had the full defect predicted. Reflecting and
exchanging marked and empty slots gives the construction for h−m
after translation.

The [24,573 controls](controls.csv) let every other column be full or
empty and moved the missing slot around its three possible positions.
On 42 slots, each position of that hole gave six matches after
projection. Only the aligned location worked in the complete test.
Even with the hole aligned, the slice at a fixed offset of fourteen
accepted 64 patterns, of which only six matched the full defect.

Run `python run.py 188` from the project root to regenerate. Verify
with `python -B experiments/188-columns/check.py --details`. One
implementation uses intersections of shifted bit masks. The other
forms cyclic products by packing counts in base 65,536. The bounds
keep digits separate. The finite checks challenge the formulas.
The argument at untested lengths relies on the proof.

This counts the inputs hardest to separate at a specific precision.
It does not show that their waves acquire different turns.
