# 152 · Which six-mark rings can hide from every histogram?

At a special retention [145](../145-labels/) found a pair with equal
histograms at every width. Here we predict a converse for **all lengths**,
with a finite stopping rule. We derived the argument below before running
these tests.

## Claim

Fix any 0<r<1. On an n-slot ring put ones at six sites, zeros elsewhere.
At width t observe the entire multiset of

    hᵢ(t) = Σ_{0≤j<t} r^j x_{i−j}

over the n possible sites i. All indices are cyclic. No association of
sites between different widths is retained. Compare distinct rings up to
rotation, keeping the direction fixed.

Predict equality of the first **2n histograms** if and only if, up to
interchanging the two rings, their successive gaps have the following
form for positive integers a<b<c and d=b+c−a.

    X    c a d a b d
    Y    a d c a b d
    1 − r^(b−a) − r^b + r^d = 0.

In this case every later histogram agrees as well by [145's proof](../145-labels/PLAN.md).
The equation has just one solution in (0,1) for each such triple by
[140](../140-blind/PLAN.md#predictions-about-the-roots). In particular n
must be 3(b+c). This claim uses full histograms. There could be other
coincidences of the sums of cubes alone.

## Extract information at both ends

Let vᵢ=xᵢ+r vᵢ₋₁ be the unique periodic steady register. Then
hᵢ(t)=vᵢ−r^t vᵢ₋ₜ. Write

    F_t(z) = Σ_i exp(z hᵢ(t)),     F_0(z)=n.

A finite multiset of real numbers is determined by its sum of exponentials
as a function of z>0. Divide the difference of any two sums by the term
with the largest exponent, take z→∞, and repeat after removing that
exponent. This is an exact identity, without numerical fitting.

For 1≤t<2n subtract the shorter-window contributions.

    F_{t+1}(z) − F_t(z) − F_t(rz) + F_{t−1}(rz)
      = (e^z−1)(e^(r^t z)−1) Σ_{i: xᵢ=xᵢ₋ₜ=1} exp(z(hᵢ(t)−1)).

Indeed the four terms toggle the current and oldest bits independently.
The cyclic sum allows the shift of the right endpoint in the last two.
The formula also works if the two endpoints have the same physical site.
It recovers the multiset of hᵢ(t) restricted to endpoint bits 11.
Likewise F_t(z)−F_{t−1}(rz) recovers the values with current bit one,
using factor e^z−1 and subtracting the current bit in the exponent.
F_{t+1}(z)−F_t(z) recovers those with oldest bit one, using factor
e^(r^t z)−1. Subtraction gives both 10 and 01 multisets separately.
At t=n the current-bit restriction gives all **marked levels** vᵢ at
the six marks since hᵢ(n)=(1−r^n)vᵢ.

## Four projections recover the marked pairs

Fix a lag 1≤l<n. Consider the multiset of points (A,B)=(vᵢ,vᵢ₋ₗ)
for endpoint bits 11, 10 or 01, separately. For each choice of the two
bits we know the projections A−qB with

    q = r^l, r^(l+n), r^(l−n), r^(l−2n).

Use widths t=l,l+n in the given order. At t=n−l,2n−l exchange the two
end bits and multiply the projections B−r^t A by −r^(−t). The four
directions are distinct, including at l=n/2.

**Counting observation.** Two point multisets of size m agreeing in
more than m distinct projection directions are equal. Cancel shared
points first. Each leftover point on one side needs a partner on the
other side in each direction. No distinct partner can serve twice.

Write m for the number of marked pairs 11 at lag l. If m≤3, the four
projections already determine all these pairs. If m≥4, each of 10
and 01 contains just 6−m≤2 points. We thus know both of these point
multisets. Subtract their marked coordinates from the six marked levels
to get the two marginals of the 11 points. These are two further
projection directions, so the 11 points are determined for m≤5.
Finally m=6 means that l is a period of the input. Then v also has this
period and all the pairs are diagonal, known from the six levels.

We conclude that the **ordered lag counts of every pair of marked
levels** are known. We do not claim that 2n is the shortest possible
stopping rule.

## Reduce to six labels

Label each mark by its steady level. At lag l from a mark of level U
to one of level V, the equality V−r^l U=1 holds precisely when there
is no intervening mark. Any such mark contributes a strictly positive
term. Thus the ordered adjacent counts of the six cyclic labels are
known, and the gap of each realized transition U→V is uniquely fixed
by the two levels.

A label occurring just once determines the ring immediately. Align its
mark and read the other positions relative to it. If all six labels
coincide, the gaps are identical. The remaining multiplicities are
4+2, 2+2+2 and 3+3. Use the [classification of six symbols](../126-gaps/PLAN.md#the-finite-classification)
or check this restricted enumeration again. Up to rotation, exchanging
the rings and simultaneous renaming, predict only the following pairs
of different label words with equal ordered adjacent counts.

| Multiplicities | First | Second |
|---|---|---|
| 4+2 | 000101 | 001001 |
| 2+2+2 | 010212 | 012021 |
| 3+3 | 001101 | 001011 |

In the first row the second word has a repeated half. Since each ordered
transition fixes its gap, its lag n/2 carries every mark to the same label.
The first word cannot have this property.

For each label j with value V_j put D_j=log_r(1−1/V_j)>0. The level
exceeds one by periodicity and positive retention. The gap from i to j
is log_r(V_j−1)−log_r(V_i). On any closed walk through labels these
terms telescope to the sum of D_j over the arrivals. In the second row
n=2(D₀+D₁+D₂). The two marks labeled 0 are antipodal in the second word.
In the first their forward separation through the single 1 is D₀+D₁,
strictly less than n/2. This contradicts identical lag counts.

In the last row we may take label 0 to have the smaller level A and 1
the larger B. Swapping these names only exchanges the two words up to
rotation. Write c,b,a,d for the gaps on 00,11,01,10 respectively.
The gap formulas give

    a<b<c,     a+d=b+c,
    A=1/(1−r^c),     B=1/(1−r^b)=1+r^a A.

These imply 1−r^(b−a)−r^b+r^d=0. Reading off the six gaps gives
c a b d a d and c a d a b d, the claimed pair after a rotation
and exchange. This proves necessity subject to the finite classification.

## A fixed retention and a finite sequence

Choose β from the 15-slot example of 145, so β²+β³=1 in (0,1).
Multiplying by 1−β+β² gives β+β⁵=1 after rearrangement.
The tie equation forces b−a=1, since otherwise β^(b−a)+β^b≤1.
It next forces b<5 because β+β⁵=1. Therefore

    β^(c−a) = 1−β^(5−b),     b=2,3,4.

Using the two identities gives the following exhaustive prediction.

| a | b | c | n |
|---:|---:|---:|---:|
| 1 | 2 | 3 | 15 |
| 2 | 3 | 5 | 24 |
| 3 | 4 | 8 | 36 |

The initial c values are consecutive Fibonacci numbers. The same
retention rejects the next candidate (4,5,13) because b=5 would
require β^(c−a)=0. This is a finite consequence of two power identities.

## Tests and attempts to break the argument

1. Enumerate the reduced label words twice. One calculation should
   permute labels of given multiplicities, the other should generate
   all equality patterns on six positions. Check the three predicted
   rows including reflection and cyclic order. Save `patterns.csv`.
2. Independently enumerate **every** six-mark rotation class for n=6
   through 27 and n=36, at β. Keep reflections separate. Count all
   unordered ties for the histogram at width n alone, for the sequence
   1,…,n and for 1,…,2n. A width-n histogram mismatch can eliminate a
   pair before checking other widths. Predict the last two counts are
   equal in this finite test and contain only the three displayed pairs.
   A difference between these counts would refute the shorter stopping
   prediction while leaving the 2n proof open. Verify the surviving pairs
   by mask and by every ordered lag count of marked levels. Include a
   separate comparison of (4,5,13) at n=54. Save `unrestricted.csv`.
3. Use exact integer triples for coefficients of 1,β,β². This basis is
   independent over the rationals since x³+x²−1 is cubic with no rational
   root. On the three predicted ties and the extrapolation control,
   explicitly check the endpoint cancellations for all 1≤t<2n as formal
   sums of exponentials and check the four projections at every lag.
   Use all four endpoint choices. Keep disagreements visible.

The finite sweep checks the predictions at one retention. The
all-retention result depends on the written proof and the short symbolic
enumeration. No noise tolerance or general classification of scalar
cubic histories is inferred.
