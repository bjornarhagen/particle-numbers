# 172 · Exactly how much error can paired readings tolerate?

Use the [paired history](../162-history/) at **r=1**. On a binary
ring x of length n≥6 set

    h_i(s) = Σ_{j=0}^{s−1} x_{i−j},
    Y(s,t) = Σ_i h_i(s)² h_i(t),    P_s=Y(s,s),
    y(s,t) = Y(s,t)/(n s² t),       1≤t≤s≤K=floor(2n/3).

The goal is the whole table T(d,j)=Σ_i x_i x_{i−d} x_{i−j} of directed
triple counts, including repetitions. Write C(d)=T(d,0) and m=C(0).
Some rings have identical triple counts. No claim is made about
distinguishing those. We know n. Errors can vary independently, with
either sign, in each normalized entry.

## Prediction

Put h=floor(n/3), R=K² h, ε=1/(nR). Predict

* Every error strictly below ε in absolute value permits exact recovery.
* At ε two different T tables can give the same observed data.
* Therefore the minimum possible maximum coordinate difference between
  exact y lists with different T is 2ε.

The preceding [sufficient bound](../162-history/PLAN.md#what-if-the-readings-are-rounded)
had K−1 in place of h. The new threshold is larger by (K−1)/h.
The [retrospective example](../162-history/README.md#one-number-out-of-171)
already showed why we cannot go any further at n=6q+3.

## How to omit less precise readings

With δ=0 for n divisible by three and δ=1 otherwise, retain the
diagonal, the first column and only those interior entries satisfying

    1<t<s,    t ≤ n−s−δ.

The others have larger t where the raw error could be larger. We
will recover their information by moving the origin of a triple
and by using marginal sums. This subset is sufficient. We make no
minimality claim about its size.

Undo the normalization. The raw errors are strictly below s²t/R.

1. On column one the upper bound is at most 1/h≤1/2. Round to the
   nearest integer, in particular recovering m=Y(1,1).
2. On the diagonal the upper bound is at most K/h≤5/2. Since P_s≡sm
   modulo six, rounding to that residue class is exact.
3. With P_0=0 the [pair formula](../162-history/PLAN.md) gives

       C(d)=Y(d+1,1)−Y(d,1)−(P_{d+1}−2P_d+P_{d−1})/3.

   This covers d=1,…,K−1. Since K−1≥floor(n/2), symmetry gives all C.
4. At every retained interior entry, s²t≤s²(n−s−δ)≤R. Indeed the
   cubic increases up to 2(n−δ)/3. For n=3h or 3h+1 that is K. For
   n=3h+2 it lies between K−1 and K and the value at K exceeds that at
   K−1 by h. The value at K in all cases is R. Raw errors are below
   one. The parity is known since q²≡q modulo two implies

       Y(s,t) ≡ Σ_{0≤i<s, 0≤j<t} C(i−j)   modulo two.

   Round to the nearest integer with that parity.

## Why the missing part is redundant

Process the spans d=1,…,K−1 in increasing order. Put s=d+1 and
c=n−d. A triple 0,j,d with 0<j<d has cyclic gaps j,d−j,c in the
direction of increasing delays. Cycling these gaps just changes
the origin among the three marks. Any triple with a gap larger
than c was already recovered at a smaller span.

The [mixed subtraction](../162-history/PLAN.md#how-to-isolate-one-triple)
for 0<j<d reads

    2 T(d,j) = Y(d+1,j+1)−Y(d+1,j)−Y(d,j+1)
               +Y(d,j−1)+Y(d−1,j)−Y(d−1,j−1).

Use zero for any entry with t=0. This recovers every j≤c−2−δ.
The earlier rows have greater cutoffs. We also know the row total

    6 Σ_{j=1}^{d−1} T(d,j) = P_{d+1}−2P_d+P_{d−1}−6 C(d).

Only a few positions remain. Skip any j outside 0<j<d.

* For j>c a larger gap settles the question.
* For j=c, rotation gives T(d,c)=T(d,d−c). Since
  3d≤3(K−1)≤2n−3−δ, d−c≤c−3−δ. This entry is known.
* For δ=0 this leaves only j=c−1, given by the row total.
* For δ=1 we may still need j=c−1 and c−2. To get j=c−1, suppose
  it lies in range. The other short gap is a=d−c+1≥1. It satisfies
  a≤c−3 by the inequality above. In the marginal

      Σ_{z≠0,a} T(a,z) = (m−2) C(a)

  any z strictly between 0 and a leaves the large gap n−a=2c−1.
  All the other choices have two gaps summing to 2c−1. Unless
  one exceeds c, those two are c−1,c in some order. Thus the
  only two terms potentially unknown are T(d,a) and T(d,c−1)
  by rotation. The first was recovered at the same span. Subtracting
  gives the second. Now j=c−2 follows from the row total.

Finally complete the table as in [162](../162-history/). The only
gap multisets left consist of three positive integers adding to n
and each at most n−K. When n=3h or 3h+2 the only possibilities are
respectively (h,h,h) and (h,h+1,h+1). For n=3h+1 the possibilities
are (h−1,h+1,h+1) and (h,h,h+1). Each is one cyclic class. Marginals
at lag h determine the missing value for 3h and 3h+2. For 3h+1
use the lag h−1 first and then h, dividing by the known numbers of
positions. This proves exact recovery under the strict error bound.

## Why a better tolerance is impossible

Take a three-mark ring with successive gaps a<b<c and its mirror.
Use the gap choices of [162](../162-history/).

| n | a | b | c |
|---|---:|---:|---:|
| 3h | h−1 | h | h+1 |
| 3h+1 | h−1 | h | h+2 |
| 3h+2 | h−1 | h+1 | h+2 |

Then a+b=K−1. The pair counts agree. A triple spanning fewer than K
slots cannot use all three marks. At K it must use both endpoints,
and the middle delay is a on one ring and b on the other. In expanding
Y(K,t), terms with a repeated tap or the short factor at an endpoint
contribute equally. Using the middle tap as the short factor gives two
orders for the others and distinguishes only a<t≤b. Thus the only
changes are two raw units in row K, starting at t=h. The largest
normalized difference is 2/(n K² h). Midpoint data can arise from
either ring with errors up to ε, even using every entry.

## Scoring and controls

* On all binary rotation classes from n=6 through 13 group by exact
  triple table. Compute the minimum distance over **all different
  tables**, once with every y and once with the retained subset.
  Save `distances.csv` with class counts and the number of distinct
  unordered table pairs at each minimum. Predict both minima equal
  2ε, without a prediction on multiplicities.
* For n=6,…,200 compare the three-mark mirrors directly. Check every
  entry and the stated support. Save `witnesses.csv` with the gaps,
  the number of terms retained, the first changed t, the maximum gap
  and the loss of separation after deleting just (K,h) from the
  **full** measurements. Removing that coordinate should leave a tie
  for 3h and 3h+1 and a smaller maximum difference 2/(n K² (h+1))
  for 3h+2.
* Save `margins.csv` for all classes at 6,…,13, all 10,966 six-mark
  classes at n=27, and both 137-slot pairs of [157](../157-necklaces/).
  Test the decoder at errors of 99% of ε. Alternate the sign by
  coordinate using (−1)^(s+t) and repeat with every sign reversed.
  Expect all T tables to match direct counting. Test a displacement
  of 101% of ε in entry (K,h) of the hard mirrors for the same
  lengths. Nearest-parity rounding should jump by two in either
  direction. At exactly ε the midpoint argument already rules out
  a uniform guarantee.
* Work with exact integers or fractions. One implementation should
  reconstruct T explicitly from the retained triangle. A second
  should verify that this subset alone determines T and check the
  distances and margin inequalities independently. Neither should
  consult the discarded data to fill missing entries. Report any
  failure, including a mistaken size or sign.
