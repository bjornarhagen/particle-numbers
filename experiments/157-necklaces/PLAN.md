# 157 · Can every histogram agree on a prime ring?

[152](../152-weights/) showed that six marks can hide from every histogram
only on a ring with length divisible by three. Here we change the number
of marks while keeping one fixed retention. The smallest case comes from
[145](../145-labels/). All counts below refer to the construction described
here, which may miss other ambiguities.

## Reverse a list of levels before placing the marks

Fix positive integers a<b<c, d=b+c−a and the root r in (0,1) satisfying

    1−r^(b−a)−r^b+r^d=0.

Take any circular list of zeros and ones. These are **labels of marks**.
A clockwise transition from label x to y gives a gap g(x,y) to the next
mark, measured in slots.

| x | y | g(x,y) |
|---|---|---|
| 0 | 0 | c |
| 0 | 1 | a |
| 1 | 0 | d |
| 1 | 1 | b |

Code this list and its reversal separately to get two rings. Each label
contributes one marked slot. With u zeros and v ones the total length is
n=cu+bv. All four gaps are distinct. Thus the list can be recovered from
the gaps, up to choice of starting mark. A list differing from its reversal
up to rotation therefore gives two distinct rings. They are also distinct
up to reflection. Reversing the order of the gaps of a valid list could
encode another list only if the edges x→y and y→z also fit in reverse
order. This requires z=x at every position. The resulting list has period
at most two and agrees with its own reversal.

## Why the two readings agree

For any number of consecutive steps l from label x to label y let j
count the ones **strictly between** them. Since

    g(x,y) = c+(b−a)x−(c−a)y,

the total distance between the marks is

    lc+(b−a)x−(c−a)y−(c−b)j.

Reversing the label list interchanges the endpoints of each such segment.
Counts with equal endpoints therefore agree immediately. For unequal ends
consider a moving window of l labels. Its number of ones increases from j
to j+1 precisely when 0 exits and 1 enters, with j ones in between. The
reverse crossing occurs when 1 exits and 0 enters, with the same interior
count j. On a full lap each upward crossing of this boundary has a matching
downward crossing. This proves that the two rings have identical **ordered
lag counts of every pair of labels**. Use l=1,…,u+v−1 for pairs of distinct
marks. The diagonal pairs coincide by the common multiplicities.

As in [145](../145-labels/PLAN.md#prediction-1--every-single-time-histogram-agrees)
the steady register has levels A=1/(1−r^c) and B=1/(1−r^b) at marks labeled
0 and 1. The four transitions still satisfy the same steady recurrence.
Every steady level indicator on all sites is a linear combination of
shifted mark indicators by that same calculation. Consequently both rings
give equal ordered lag counts of every pair of steady levels. Subtracting
r^t times the earlier level from the current one proves equality of the
register **histograms at every width t**, even over repeated laps. We need
no correspondence between sites at different times.

## One retention, including prime sizes

Use (a,b,c)=(1,2,3). Then β²+β³=1 gives the required retention.
For any u,v≥3 take

    X labels    0^(u−1) 1^(v−1) 0 1
    Y labels    0^(u−1) 1 0 1^(v−1).

The powers on labels count repetitions. The unique longest zero run is
followed by a different number of ones, so these lists differ up to
rotation. This covers n=15 and every n≥17. Use u=3 at odd lengths and
u=4 at even lengths and take v=(n−3u)/2. At n=17, seven marks suffice.

The gaps in order are

    X   3^(u−2) 1 2^(v−2) 4 1 4
    Y   3^(u−2) 1 4 1 2^(v−2) 4.

All changed gap runs totaling at most six slots are a surplus 312 on X
and 141 on Y, each costing six. To check this, the single and consecutive
double gaps have identical counts. Of triples not inside a constant run,
the only other possible cost at most six is 122, occurring equally on both
sides. Four consecutive gaps cost at least seven. Thus the first difference
in binary word counts has width seven. Inside words with both ends marked
the changed delays are 2,3 on X and 1,5 on Y. Their sums of powers both
equal one at β. The [endpoint argument](../145-labels/PLAN.md#prediction-2--a-mixed-cubic-sees-the-difference-at-the-first-opportunity)
therefore gives

    Δ Σ_i hᵢ(7)² hᵢ(2) = −2 β⁷

for X minus Y, with the two readings at the same site. The second reading
supplies the missing association. At retention 1/2, or reading backwards
at β, the ordinary histogram should separate at seven.

### Can the 2/7 test always rescue the answer?

Take 137 slots and u=43,v=4. The run construction above has 47 marks.
Now keep those counts but separate the ones by zero runs of lengths
9,10,11,13 in that order. Reversing the cyclic order gives a different
list. Every ten consecutive labels contain at most one 1, so all ten-label
word counts agree in the two orientations. Any physical nine-slot word
is fixed by starting at an offset within the gap after a mark and knowing
the next nine gaps. These are specified by ten labels, and one can count
all possible offsets within the first gap. Therefore all nine-slot word
counts agree. Even the same-site 2/7 remedy must fail here. Increasing
all four zero runs proves that **no fixed finite set of widths** can
suffice for this construction across all sizes.

## How many such pairs are there?

A necklace is a label list considered up to rotation. Use weight 3 for
a zero and 2 for a one. Let N_n count necklaces of weight n, R_n those
unchanged by reversal up to rotation, and A_n=(N_n−R_n)/2 the number
of distinct unordered hidden pairs produced by reversing a necklace.

Define S₀=3, S₁=0, S₂=2 and S_n=S_{n−2}+S_{n−3} for n≥3, the
[Perrin sequence](https://mathworld.wolfram.com/PerrinSequence.html).
With φ(d) the count of integers from 1 through d coprime to d, predict

    N_n = (1/n) Σ_{d dividing n} φ(d) S_{n/d},
    R_n = R_{n−4}+R_{n−6}+[2≤n≤6],      R_j=0 for j≤0.

To check the first formula average over rotations of a list with k
letters. A rotation of order d fixes lists made of d copies of a block of length m=k/d
with weight n/d. Exactly φ(d) such rotations have order d. Write
p(z)=z²+z³. Summing over m≥1 with weight 1/(md) gives the coefficient
of z^(n/d) in

    (1/d) Σ_{m≥1} p(z)^m/m.

Multiplying its coefficient by n gives the coefficient of z^(n/d) in
z p′(z)/(1−p(z))=(2z²+3z³)/(1−z²−z³). These are S_j for j≥1.

To count R_n average the number of lists fixed by each reflection. Each
symmetric necklace has k/s distinct rotations and s fixing reflections
for a stabilizer of s rotations. Each contributes exactly one after
averaging over the k reflections. In odd length every reflection fixes
one label. In even length half the reflections fix two and half fix none.
A pair of interchanged labels contributes p(z²). Thus the generating
series for R_n is

    [ p(z)+(p(z)²+p(z²))/2 ] / [1−p(z²)]
        = (z²+z³+z⁴+z⁵+z⁶)/(1−z⁴−z⁶).

The real positive root ρ of ρ³=ρ+1 is the
[plastic constant](https://mathworld.wolfram.com/PlasticConstant.html).
The other two roots are complex conjugates of magnitude ρ^(−1/2).
The sum of the three nth powers satisfies the initial values and
recurrence of S_n, so S_n=ρ^n+O(ρ^(−n/2)). For d≥2 each S_{n/d} is
O(ρ^(n/2)), and R_n is also O(ρ^(n/2)) by its recurrence. Hence

    A_n ∼ ρ^n/(2n),      ρ=1/β.

At prime n>3 the necklace formula reduces to N_n=S_n/n because S₁=0.
The construction gives many examples at each large n. It can still
describe a vanishing fraction of all binary rotation classes since
there are at least 2^n/n of those.

### Try to break the match between growth and retention

With general labels the weights are b and c. For coprime b,c the
same generating series with p(z)=z^b+z^c has a unique smallest pole
for z p′(z)/(1−p(z)) at the positive root t of p(t)=1. Equality in
the triangle inequality on its circle would require z^b,z^c both
positive, hence z=t. The simple pole has leading term 1/(1−z/t).
All other terms and reflections contribute slower exponential growth.
Thus the corresponding rate is 1/t.

The blind retention equation evaluated at t has left side

    1−t^(b−a)−t^b+t^(b+c−a) = t^c−t^(2b−a).

The two roots therefore agree **exactly when a,b,c form an arithmetic
progression**. This observation came from an independent review of
the label argument. Use (3,4,5) as a second match, (1,3,4) for t below
the blind retention, and (2,3,5) for t above it.

## Tests and controls

1. Save `counts.csv` for every n=1,…,200. Compare both recurrence
   counts against direct enumeration of weighted necklaces and their
   reflected partners through n=30. Independently count through 200
   by fixing the two label multiplicities and using binomial coefficients.
   Predict positive A_n exactly at n=15 and every n≥17. Check all
   prime simplifications. Give special attention to 17, 19 and 137.
   At n≥100 predict 2n A_n β^n within .001 of one. Use rational brackets.
2. At every enumerated nontrivial reversal pair through n=30 check
   noncongruence even under spatial reflection, exact ordered lag counts
   by mark type and ordinary histogram equality at β through width 2n.
   Work in integer coordinates for 1,β,β² as in [152](../152-weights/).
   Test also every canonical example above for n=15 and every n from 17 through 64.
   At n=137 use both examples with u=43,v=4.
   Save the canonical tests in `probes.csv`. Compare the binary words,
   mixed moment, reversed direction and half-retention controls at
   widths through seven with all predictions. Predict the separated
   control ties in each of these tests through width seven. Any wrong
   sign, tie or separation rejects the corresponding prediction.
3. For the four parameter triples test both root equations by exact
   arithmetic or disjoint rational brackets. Check the matched and
   mismatched predictions independently. Keep these checks separate
   from the count of pairs for (1,2,3).

The all-width conclusion depends on the construction and proof. The
finite table does not count all possible causes of a tied histogram.
No given eventual winding follows from such a tie.
