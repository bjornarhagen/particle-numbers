# 218 · Sixteen slots can determine a longer ring

**Whenever sixteen divides the length and three does not,
exactly two closest pairs occur.** The first uses marks at

    0, floor(n/3)−1, floor(2n/3)−1

and their mirror. In the other pair those three slots are empty
and the others marked. We ignore rotations. As in
[172](../172-precision/), compare rings with different directed
triple tables by the largest difference in the paired window
readings through width floor(2n/3).

This extends [216](../216-products/) to lengths such as 16, 32,
80 and 112. It does not distinguish all rings by triple counts.
We are classifying the pairs at a specific **positive** distance.

## Why count modulo two?

Suppose n=M h, with M the largest power of two dividing n.
Group positions with the same remainder modulo M into columns.
Each column contains h positions. Keep just the parity of its
mark count. We know from a signed sum of [186](../186-opposite/)
that an odd number of marks is necessary.

After relabeling by [178](../178-nearest/), the reference has
marks at A={0,1,5}. Encode the column parities as coefficients of
a polynomial X(z) whose exponents wrap modulo M. Write z=1+x.
Modulo two, zᴹ−1=xᴹ. The [proof](PLAN.md) compares X with
A(z)=1+z+z⁵ through order M−1 in x, using a second variable y
for the second position in a triple. It allows translations of
the columns throughout.

A first discrepancy at order d can survive the
[first comparison](orders.csv) only when d=6,14,30,62,…,
two less than a power of two, or at the last order M−1.
The reason is the binary identity (x+y)ᑫ=xᑫ+yᑫ when q is a
power of two. A last-order discrepancy just flips every parity.

## The exception at six is a mirror

Modulo two adding and subtracting give the same result. Thus
the difference in triple counts between a pattern and its
reflection loses its sign. Both A and its mirror A* must pass.
Their series start as

    A  = 1+x⁴+x⁵,
    A* = 1+x⁴+x⁵+x⁶+x⁷+…

When the first extra coefficient is at six, we switch to the
mirror and the disagreement moves to higher order. This step
can happen only once.

At q=d+2≥16 the [next test](poles.csv) uses the coefficient
of x^(q−1)y⁷ in the equation multiplied by r=1/[(1+x)(1+y)]−1.
A surviving discrepancy would give one where the equation
requires zero. The coefficient of x in the change under reflection
begins at y⁶, and r at x=0 begins at y. No terms are lost
even when q=M.

At q=8 both exponents are seven. The full coefficient then
vanishes for either candidate checked, including one that
fails to match the mirror through order seven. Here is why.
For any binary mask this coefficient sees only the difference
of triple counts at offsets (0,0) and (−1,−1) against their
reflections. The two offsets in each comparison coincide.
Repeating the same binary entry turns the count into an
ordinary mark or pair count, which is unchanged by reflection.

## What survives at sixteen?

The [direct search](controls.csv) compares every binary mask
with the target in the relabeled coordinates. Count all
translations separately for this check.

| Columns | Tested | Same difference modulo two | Same signed difference |
| ---: | ---: | ---: | ---: |
| 8 | 256 | 32 | 16 |
| 16 | 65,536 | 64 | 32 |

At sixteen, the 64 are precisely the translates of A, its
mirror and both complements. Only A and the complement of the
mirror preserve the sign. No even mark count passed even
the parity comparison. The calculation for eight is a smaller
control. It gives no general proof for multiples of eight.

For h>1 a parity match alone leaves many possible masks. At
80 slots we added two entire layers of 16 marks to A. This
kept every column parity but changed the signed differences
at 1,608 offset pairs with 0<a<b<80. To finish the proof
we use [216's two-frequency argument](../216-products/PLAN.md#a-second-projection-that-detects-the-extras)
to force every ordinary column to be uniform. The last step
returns to full integer counts to distinguish the two signs.

The rank proof requires the original polynomial products of
degree at most 15 to have no wrapping. Sixteen suffices. A
draft incorrectly suggested two extra positions in the
common-root intersection at this boundary. Both reviewers
caught the error before scoring. Using B−4 in place of the
mistaken S−4 gives exactly {0,2,5,6}. The separate degree
check gives the same four positions.

## Verification

[evenpowers.py](evenpowers.py) works with powers of z and uses
binary exponents to extract the [mixed coefficients](poles.csv).
[check.py](check.py) multiplies bivariate series through x^(q−1)
and y⁷, and checks both the full product and its linear part.
The `switch` entry encodes the first eight coefficients of the
difference from the mirrored target, bit zero first. At q=8
it is either 0 or 128 depending on the choice of b. At q≥16
it is 192.

For the [controls](controls.csv), census rows count the parity
class indicated by the parameter. Columns a,b,c,d give agreement
modulo two, agreement with sign, extras and missing predictions.
The driver intersects cyclic bit masks. The checker instead
counts triangles by their three cyclic gaps. The remaining rows
give supports as bit sets, ranks over the four-element field,
and the example at 80 slots. The checker uses two binary
coordinates per field element to verify those ranks independently.

Use `python run.py 218` and
`python -B experiments/218-evenpowers/check.py --details`.
The extension to all powers and all allowed odd cofactors uses
the proof as well as these finite tests.
