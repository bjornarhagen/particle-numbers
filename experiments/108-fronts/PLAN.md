# 108 · Why do eleven rules keep seeing the difference?

[104](../104-detectors/) tested a family of two rings with equal counts of every word until length 2p+1. After p synchronous nearest-neighbor updates a cell can just see that width. Of the 256 elementary cellular automata, 11 gave unequal populations at this first opportunity for each p = 9, 11, 13, 15, 17. One rule number alternated. Some signs changed around powers of two.

Here is a candidate explanation for **all odd p ≥ 9**. It combines a written argument with a finite calculation over small states. In developing it we inspected the old p ≤ 17 readings and traced the short boundary states in memory. The direct tests at larger p and the changed-center test below are fresh predictions. No claim of priority is intended.

## Predictions for X minus Y

Use the same general pair as in [104's construction](../104-detectors/PLAN.md), with any odd q and ℓ at least 3. The result should be independent of both. The rule number has bit 4a+2b+c equal to the output on left, center and right bits a,b,c.

| Rule | Predicted population difference at update p |
|---|---|
| 160, 250 | +1 |
| 122, 161 | +2 |
| 26, 181, 182 | −2 |
| 146 | +2 when p+1 is a power of two, otherwise −2 |
| 164, 218 | +1 when p−1 is a power of two, otherwise +2 |
| 22 | 0 for p ≡ 1 modulo 4. Otherwise −1 when p+1 is a power of two and +2 elsewhere |
| 151 | +2 for p ≡ 1 modulo 4, otherwise 0 |
| All others | 0 |

This gives ten fixed rules and either 22 or 151. The dyadic effects include composite p such as 15, 33 and 63. A change to the detector should erase the sign change of 146. Before evaluating each local word, set its **central** input to one. Predict −2 at every tested width. This is a separate local readout at each start, not a global change to the initial row.

## The two fastest paths

Write p = 2r+1. Place the first window on coordinates −p,…,p. From 104, the difference in counts of entire windows has exactly eight terms. The two endpoints a,c can be switched separately. A third bit b selects one of two interiors.

* At b=0 mark the negative even positions.
* At b=1 mark every negative position and each positive odd position.

Other interior positions are empty. Write U(a,b,c) for the final center bit given these inputs. For fixed b let

    E_b = U(1,b,1) − U(1,b,0) − U(0,b,1) + U(0,b,0).

The population gap is D = E₁ − E₀. This uses the full histogram identity of 104 and holds for any local readout. In the last update the left input L(a) only sees the left endpoint, the center M sees neither, and the right input R(c) only sees the right endpoint. For a local update f put

    H(m) = f(1,m,1) − f(1,m,0) − f(0,m,1) + f(0,m,0).
    E_b = H(M) · [L(1)−L(0)] · [R(1)−R(0)].

The last identity follows by checking whether each endpoint map is constant, the identity or a reversal. A changed endpoint can reach the final gate only by moving inward on **every** step. The other two inputs on this path are independent of that endpoint. If a gate ignores the incoming change once, the distinction cannot catch up. For context on local sensitivities see [Bagnoli, Rechtman and Ruffo](https://arxiv.org/abs/cond-mat/9811159).

Simplify the two backgrounds. Define Bⱼ(x) = 1 on the even positions x ≤ 2j−2 and zero elsewhere, for j=0 or 1. Let T_f(j) be the endpoint interaction E for that background, always allowing a and c to override the endpoint values. The b=0 background is B₀. Reflect and complement the b=1 input to get B₁. Its rule becomes f*(a,b,c) = 1−f(1−c,1−b,1−a). Reversing both endpoint bits preserves their mixed difference, whereas complementing the output negates it. Thus

    D_f = −T_f(0) − T_{f*}(1).

We can analyze a single advancing boundary for both contributions.

## Elimination by a finite certificate

1. Discard any f with H(0)=H(1)=0. Discard a rule for T if either endpoint dies in the first three updates. In that time the nearer left interior alternates and the right interior is empty, for either Bⱼ and p ≥ 9. It suffices to test p=9 since the inputs on either path use at most the nearest six interior sites. Expect 29 rules to remain.
2. For the following 14 rules, either endpoint must die in the updates starting at times r through r+3. This is early enough because r+3 ≤ 2r−1.

       30, 62, 73, 82, 97, 98, 106, 114, 121, 158, 166, 210, 234, 242

   To certify this for all r ≥ 4 evolve Bⱼ on the infinite line without the endpoint overrides. Denote that background by Vₜ(x). Track just the following two strips at k = −2,…,7.

       Aₜ(k) = Vₜ(−t+k)       Aₜ₊₁(k) = f(Aₜ(k−2), Aₜ(k−1), Aₜ(k))
       Bₜ(k) = Vₜ(t−k)        Bₜ₊₁(k) = f(Bₜ(k), Bₜ(k−1), Bₜ(k−2))

   Here Bₜ(k) denotes a moving strip, distinct from the initial background Bⱼ(x). For k < 0 the entire dependency interval lies on the periodic side of the corresponding boundary. Copy k = −2,−1 to supply k = −4,−3 since the exterior period divides two. The pair of strips therefore evolves autonomously.

   At t=r+i the left endpoint can affect x=−p+t. Going inward it encounters the two bits Aₜ(2i), Aₜ(2i+1). The right endpoint encounters Bₜ(2i), Bₜ(2i+1) in reverse spatial order. Those interior bits are untouched by either endpoint. Test whether the corresponding local outputs are equal when flipping the incoming bit. Use i=0,1,2,3, so k never exceeds 7. Iterate the strips until the first repeated pair. Check every r ≥ 4 up to the start of the cycle and then one complete period. This is a finite test of every subsequent r, since the same four consecutive states recur.
3. For 6, 14, 134 and 142 the background stays fixed. Only 000, 010, 100 and 101 occur, and the rules preserve the middle bit on these words. For 113 it alternates between this background and its complement. At t=p−2 the center three bits are 000 for j=0 or 010 for j=1, complemented for 113. Inspection of the local gate shows the left change dies in the first case and the right change dies in the second. The incoming changes at this step are at −2 and +2.
4. Rules 90, 105, 150 and 165 are affine over bits with addition modulo two. The two outer coefficients are equal. Every changed interior site when switching b has its reflected partner and none lies at zero. Equal coefficients of these pairs cancel modulo two. Here D vanishes even if the individual endpoint interactions survive.

## The six remaining rules

These arguments concern the canonical backgrounds Bⱼ, before adding the contribution from f*. All computations of a path count below use parity. We use the elementary identity that the binomial coefficient C(n,k) is odd exactly when k and n−k share no binary one. Indeed, modulo two, (1+x)^n is the product of (1+x^(2^a)) over the set bits a of n.

* **250** takes the OR of the neighbors. At time p the center uses the OR of all the odd positions. Only a and c can be set there. Thus T=−1.
* **122** takes the OR of the neighbors at a vacant center and their exclusive OR at an occupied center. The background has no adjacent marks. It evolves as neighbor OR, extending the alternating pattern one site to the right each update and switching its parity. At time p−1 the center is occupied. The two endpoint paths stay on the opposite parity, so the other outer input at each prefinal step is zero. Both differences stay +1 and H(1)=−2, giving T=−2.
* **181** sends all four initial background words to one and keeps the all-one background. Both endpoint changes reverse sign once on the first step and keep their new signs until the last gate. H(1)=2, giving T=2.
* **218** acts as neighbor exclusive OR on the alternating background, because at each update only one parity can carry marks. Both endpoint paths on the opposite parity transmit unchanged. At time p−1 the central bit has parity

      Σ_{k=0}^{r−1} C(2r,k) + j C(2r,r).

  The middle coefficient is even. The sum before it is 2^(2r−1) − C(2r,r)/2. Since C(2r,r)/2 = C(2r−1,r−1), this is odd exactly when r is a power of two. H(0)=−2 and H(1)=−1, so T=−1 when p−1 is a power of two and −2 otherwise.

The two remaining cases use a moving boundary for rule 146. Related structures in this rule are discussed by [Letourneau](https://doi.org/10.25088/ComplexSystems.19.2.143).

### 182 via rule 146

Rule 182 becomes 146 under the reflection and complement above. The transformed background is one to the left of d = 2−2j and has alternating bits starting with zero at d. Both endpoint values are one in this background. Rule 146 takes neighbor exclusive OR at a vacant center and neighbor AND at an occupied center.

In the moving coordinate z=x−d+t the region z < 0 stays one. For z ≥ 0, even sites stay zero. At t=1 all odd sites in this region are zero too. Subsequently the bit at z=2k+1 takes the exclusive OR of its old value and the previous odd value at z=2k−1, with a fixed one at −1. These statements follow directly from the local rule. Induction gives C(t−1,k+1) modulo two at t ≥ 1.

An endpoint on the left transmits unchanged through the solid ones. On entering the alternating region, its path has odd z, and the next center is an even z carrying zero. Its influence passes via exclusive OR. The right path also has odd z and passes via exclusive OR. The last gate sees a vacant center. Thus the final output flips for either endpoint flip. With both endpoints one it equals the background value

    C(p−1,(p−d+1)/2) modulo two.

At d=2 this is the even middle coefficient. At d=0 it is C(2r,r+1), odd exactly when r+1 is a power of two. Indeed (r+1) and (r−1) have no common set bit precisely in this case. The interaction for 146 is +2 for an odd coefficient and −2 otherwise. Reversing the output gives the opposite T for 182. For the changed-center measurement the b=1 input now uses d=2. The b=0 input still loses its left influence on the first update. This predicts the disappearance of the sign change.

### 22 via two steps at a time

Rule 22 outputs one exactly when one of its three inputs is marked. On a background with only even sites occupied, call the bits at 2i the row vᵢ. After one step, the even bits are unchanged and odd sites hold the exclusive OR of adjacent v bits. After two steps the odd bits are zero again and the even row has undergone one update of **146**, as inspection of the eight local cases shows.

Initially vᵢ is one for i < j and zero for i ≥ j. Thus in z=i−j+t after t double steps the region z < 0 stays one, nonnegative even sites stay zero and the odd site 2k+1 holds C(t,k+1) modulo two. This starts with a zero tail at t=0 instead of t=1.

At time 2t the endpoint paths are on odd sites. Let x,y be the next two even-row bits inward, with x nearer the path. The first update uses x and a zero. The second uses x XOR y and y. The product of the two transmission factors is +1 except for (x,y)=(0,1), when it vanishes. The left path sees x at z=−r−j+2t and y at z+1. The right sees x at z=r−j and y at z−1.

* If r−j is even, at t=(r−j)/2 the right pair is 0,1. For z=0 the inward bit is the fixed one at −1. Otherwise it is C(t,t) modulo two.
* If r−j is odd, both x positions are odd. With x inside the solid region it equals one, and otherwise y is zero. Both paths survive. The center at the last gate has value C(r,(r−j+1)/2) modulo two. For j=1 this is an even middle coefficient. For j=0 it is odd just when r+1 is a power of two. H(0)=−2 and H(1)=1.

Combining these six rules with their transforms gives the predicted table. The alternation depends on which of two alignments survives. The changes at powers of two come from parity in Pascal's triangle.

## Tests and scope of the formal proof

* In `classification.csv` record the transform, H and the initial path tests for every rule. In `cycles.csv` retain every distinct paired strip in step 2, with the successor state and the offsets of any blocking gates. Check closure, completeness and the four-step condition independently.
* In `trials.csv` evaluate all eight exceptional words directly by shrinking from both ends. Test all rules at odd p = 3 through 129, plus 137, 255, 257, 511, 513, 1023, 1025. Record the predicted and observed gaps for p ≥ 9. For p = 3, 5, 7 require the previous counts 30, 15, 12 of rules with nonzero gaps. At p = 2047, 2049, 4095, 4097 test the twelve candidate rules in the table plus 90 and 150 as controls. Include the forced-center 146 check at every p. One incorrect sign or count rejects the corresponding prediction.
* The driver packs the eight outputs into one byte per site. The checker uses independent update logic and tests the state certificate using the original local gate. The probes evaluate the exact expression from 104, avoiding a full wave simulation. None of this predicts winding or asserts special behavior for primes.
* In `Fronts.lean` use Lean 4.28 with Std to prove locality, factorization of the endpoint interaction for arbitrary reach, and persistence of a lost endpoint along a fastest path. Also prove the eight-word response for arbitrary integer readouts on 104's **sparse 27-slot** example. The all-rule classification above relies on the written argument and finite strip certificate. It is outside the scope of the formal proof.
