# 228 · The last short lengths

For the [paired readings](../172-precision/) of a binary ring at
**every n≥6 coprime to three**, we predict exactly two closest
pairs among different directed triple tables. The distance is the
maximum absolute difference of the normalized readings. Identify
rotations and count each unordered pair once. Put three marks at

    0, floor(n/3)−1, floor(2n/3)−1

and compare their reflection. For the other pair exchange all
marks and empty places.

This is conditional on the earlier proofs and replays. For a
length coprime to three, the following cases exhaust all but a
short list.

* [216](../216-products/) covers any prime power pᵉ≥23 at p≥5.
* [218](../218-evenpowers/) covers a factor of 16.
* [222](../222-shortpowers/) covers 17 and 19.
* [224](../224-mixedroots/) covers the remaining factors 7,11,13.

If all apply, n must otherwise divide 8·5=40. Check **8,10,20,40**,
including the first two as controls against [178](../178-nearest/)
and [186](../186-opposite/). Also test 14 and 16. We predict the
same count at each. The case 3 dividing n has an independent
[answer](../188-columns/) and is outside this search.

## Separate odd and even positions

After [178's relabeling](../178-nearest/PLAN.md) the task is to
find X with the same change of directed triple counts under
reflection as A={0,1,5}, choosing the sign by reflection. Write

    T_X(a,b)=Σᵢ xᵢ x_{i+a} x_{i+b},
    Δ_X(a,b)=T_X(a,b)−T_X(−a,−b).

By [186](../186-opposite/PLAN.md#an-obstruction-seen-by-the-two-halves)
we know for any even n under test that

    Σ_b (−1)ᵇ Δ_X(a,b) = 2 v Σᵢ (−1)ⁱ xᵢ x_{i+a}   for odd a,
    v=Σᵢ (−1)ⁱ xᵢ.

Indeed shifting i in the second term reverses its weight. The
target has v=−1 and at a=1 the sum is −2. Thus |v|=1. Exchange
marks and empty places and reflect together if needed so the
number of marks is at most m=n/2. This keeps Δ unchanged.
Then shift to make v=−1. Now write

    E_i=x_{2i},    O_i=x_{2i+1},    |E|=k,    |O|=k+1,    2k+1≤m.

All further shifts preserving v are even and act simultaneously
on the two m-slot rings.

For **two even offsets**, the target has no triples of distinct
marks, since the three do not all have the same parity. Repeated
positions cannot contribute to Δ. Thus

    Δ_E(a,b)+Δ_O(a,b)=Δ_X(2a,2b)=0       for every a,b.

Use the whole table or one coordinate per triangle with distinct
positive gaps r<s<t summing to m. Use Δ(r,r+s) for this
coordinate. Choosing another anchor cyclically permutes the gaps
and reflection reverses their order. Thus every permutation gives
this value or its negative. Equal gaps give zero.

Enumerate necklaces on m slots by increasing number of marks,
meaning one ring up to rotation. Group them by these tables.
For each E try only O with the opposite table. If E and O have
minimal periods e and o respectively, their relative shift runs
from zero to gcd(e,o)−1. Indeed adding e or o to that shift does
not change the simultaneous rotation class, and any equivalence
comes from these changes. The two stabilizer sizes m/e and m/o
divide k and k+1 respectively. Their greatest common divisor is
therefore one. This implies lcm(e,o)=m, so each simultaneous
orbit has m elements and there are eo/m choices of relative shift.
Before imposing the opposite-table condition the total count is

    binom(m,k) binom(m,k+1) / m.

For odd offset 2d+1 use the alternating condition above. With
C_d=Σᵢ E_i O_{i+d} require for all d modulo m

    C_d−C_{−d−1} = [d=0]+[d=2]−[d=−1]−[d=−3].

Indeed the first count comes from even starting sites and the
second from odd ones, and the right side uses E={0}, O={0,2}.
At m=5 the middle positive and last negative entry cancel.
Check all surviving masks against the full integer target Δ.

## Tests and rejection

Use n=8,10,14,16,20,40. Use exact independent implementations.
One can count triangles with shifts and bit operations, the
other by listing positive gaps. Use distinct generation methods
for the rotation classes.

* In `buckets.csv` count by n,k the eligible E and O classes,
  distinct tables and matching class pairs. Include the orbit
  count before filtering, the sum over compatible shifts and
  the survivors after the alternating and full comparisons.
  Report the number of distinct occupied tables shared after
  negating one side. Predict at both 20 and 40 the opposite-table
  and alternating tests each discard at least one candidate.
  Record whether the final comparison still removes any, without
  assuming the earlier tests suffice.
* In `pairs.csv` record every final X up to rotation as a binary
  mask with bit i for slot i and using the smallest integer
  representative. Predict only the translate of A for Δ_X=Δ_A
  under the orientation and size conventions. Record its mirror,
  complement and complemented reflection. Require four distinct
  rings and two closest pairs.
* In `controls.csv` compare direct unrestricted binary enumeration
  of all masks with Δ_X=Δ_A at n≤16 to the search result including
  the restored complement of the reflection. Check the orbit
  sizes from the period formulas and the binomial count above.
  On the final two pairs at every length invert the permutation
  by three and directly compare all paired readings through
  floor(2n/3). Predict exactly the normalized margin in 172.
  Compare with the positive-gap witnesses at 0, floor(n/3)−1
  and floor(2n/3)−1 after accounting for rotation and reflection.

A failed classification at any tested size or a failed
exhaustion argument withdraws the general claim. Preserve any
counterexample in normalized coordinates and distinguish it from
a miss in a filtering forecast. This concerns closest pairs of
rings with different triple tables. It neither counts exact
ties nor predicts their subsequent wave motion.
