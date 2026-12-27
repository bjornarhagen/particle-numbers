# 129 · A sharp observation width for binary rings

What if we remove the six-mark restriction in [126](../126-gaps/)? Suppose the observer knows the number of occurrences of every **consecutive**, oriented k-bit word, with all starts allowed and wrapping at the end. Write Hₖ for this vector. Assume exact counts. Rings are considered the same under rotation. Reversing the reading direction can give a different answer.

**Claim.** For every n ≥ 6 the smallest width that identifies every binary ring of n slots is

    k = floor(2n/3).

The same width is necessary and sufficient when the observer also has all pair counts. This is a statement about the worst case. For example, a pair that splits at seven slots can coexist with another pair on the same 27-slot ring that needs eighteen. The claim concerns identification of a pattern. It says nothing about which winding the pattern produces.

## Related work and scope

* [Ota and Manada, Theorem 1](https://www.jstage.jst.go.jp/article/transfun/E107.A/3/E107.A_2023TAP0015/_pdf/-char/en) give a necessary and sufficient criterion for unique reconstruction in terms of a weighted automaton for the substring data. We seek one width working for **all** inputs at a given n.
* [Luchinin, Puzynina and Rao](https://arxiv.org/abs/2412.03289) study sets of scattered subwords. Such a reading may skip slots. Here a reading visits every slot of its window and the observer retains the multiplicities.
* The third-order correlation counts below are usually called the 3-deck. They allow arbitrary offsets among the three positions. The [Fourier method of Jaming and Kolountzakis](https://nyjm.albany.edu/j/2003/9-12.pdf) and the [cyclic group classification and corrections by Keleti and Kolountzakis](https://arxiv.org/abs/math/0603415) explain why these counts alone can suffice at some sizes and fail at others. We use the Fourier formulation, then exploit an extra constraint supplied by a shared long word. We use [Kneser's addition theorem as stated by DeVos](https://arxiv.org/abs/1303.3539) in the proof.

The following argument was developed for this project. We make no claim of priority. Numerical tests can expose errors. The assertion for unbounded n rests on the written proof.

## Lower bound with three marks

Let n = 3p+b, b in {0,1,2}. Use clockwise distances between successive marks as follows.

| b | Three gaps |
| ---: | --- |
| 0 | p−1, p, p+1 |
| 1 | p−1, p, p+2 |
| 2 | p−1, p+1, p+2 |

Compare the ring with its reflection. All gaps are distinct, so reflection gives a different rotation class. All pair counts match. The sum of the two shortest gaps is k−1. Any shorter window than k contains at most two marks, and the pair and single counts determine all its word counts by subtraction. At width k a word with three marks in the indicated order distinguishes the orientations.

## What Hₖ already determines

Let X be the binary signal, m its number of marks, and

    C(a)   = Σⱼ X(j) X(j+a),
    T(a,b) = Σⱼ X(j) X(j+a) X(j+b).

The indices lie in the cyclic group G of order n. The observer can sum over arbitrary fillings of a k-word to give the count of any specified taps within that word. Since k > floor(n/2), this gives all C(a). Repeated taps in T reduce to singles and pairs. For three different taps, let the gaps between successive taps be the positive clockwise distances. A gap ≥ n−k+1 leaves the three taps inside a k-slot arc. Only triples with all gaps ≤ n−k can remain hidden.

List the hidden gap multisets by n modulo three. Each is invariant up to rotation under reordering since at least two gaps coincide. The corresponding T values are consequently independent of the order of those gaps.

| n | Possible hidden gaps | Pair distance a to use |
| --- | --- | --- |
| 3p | p, p, p | p |
| 3p+1 | p−1, p+1, p+1 | p−1 |
| 3p+1 | p, p, p+1 | p |
| 3p+2 | p, p+1, p+1 | p |

For each listed a, the gap from 0 to a must be unsplit in a hidden triple. Otherwise the remaining gap exceeds n−k. Therefore the row gives the only possible hidden value in

    Σ_{z ≠ 0,a} T(a,z) = (m−2) C(a).

The number of hidden placements is known and positive. Subtract the visible counts and divide by this number. This recovers the full 3-deck.

## A shared word limits the number of missing frequencies

Suppose two rings X,Y have equal Hₖ. We can assume m>0. Write X̂(s) = Σⱼ X(j) exp(−2πi sj/n) and likewise for Y. Taking the finite Fourier transform of C yields |X̂|². The two-dimensional transform of T yields

    X̂(u) X̂(v) conjugate(X̂(u+v)).

Both expressions agree between the two signals. Let S be their common Fourier support, Z its complement, and r = |Z|. The phase ratio φ = Ŷ/X̂ on S has modulus one, with φ(0) = 1, φ(−u) = 1/φ(u), and

    φ(u+v) = φ(u) φ(v) whenever u,v,u+v all belong to S.

Align one shared k-word by rotating the signals so that they agree on the last k slots. The difference polynomial Σⱼ (X(j)−Y(j)) zʲ has degree at most n−k−1 if nonzero. It vanishes at the distinct nth roots corresponding to the r holes, and also at 1 since the mark counts agree. A nonzero difference therefore forces r ≤ n−k−2 < n/3. If it vanishes identically, reconstruction is finished.

We will prove the following stronger implication. For two binary signals with the same 3-deck and fewer than n/3 missing Fourier frequencies, the phase ratio extends to a character of G. A character has the form exp(2πi cs/n) for an integer c, so the two signals are translates by Fourier inversion.

## Which shifts could give inconsistent phase ratios?

For every t in G put

    Uₜ = {u ∈ S : u+t ∈ S},    gₜ(u) = φ(u+t)/φ(u).

Every Uₜ has size at least n−2r > n/3. Let E be the set of t for which gₜ is nonconstant. By multiplicativity E ⊆ Z. Negation preserves E. More generally E and Z are invariant under multiplication by any unit modulo n. Indeed the automorphism sending a primitive nth root of unity to its unit power sends each Fourier value to its new frequency and preserves equality and inequality of ratios. This uses the rationality of the signals.

On G outside E denote the common value by ψ(t). It extends φ, since for t in S we may use u=0. If s,t,s+t are outside E, choose u with u,u+s,u+s+t all in S. This is possible since 3r<n. Telescoping gives ψ(s+t)=ψ(s)ψ(t). When E is empty the claim follows.

### Step 1. A nonconstant shift would force whole cosets of holes

Fix t in E. Partition Uₜ into nonempty parts A,B, each a union of entire level sets of gₜ, with no value shared. For u in A and v in B put s = u−v. The values of gₛ at v and v+t are unequal, since equality would give gₜ(u)=gₜ(v). Hence

    F = A−B ⊆ E ⊆ Z.

Let H be the stabilizer of F under translation. Write h = |H| and q = n/h. Kneser's theorem gives

    |F| ≥ |A+H| + |B+H| − h.

Divide by h. The number of H cosets in F is strictly less than q/3, while the number met by Uₜ is strictly greater than q/3. The first is at least the second minus one. Thus q = 3a+b with b = 1 or 2, F consists of exactly a cosets, Uₜ meets a+1, and the cosets met by A and B are disjoint. In particular a ≥ 1. Since |Z∖F| < bh/3 < h, F is precisely the union of all whole H cosets in Z. It follows that F is symmetric under negation.

The sets F and F−t are disjoint. An overlap would contain a whole coset, giving

    |Uₜ| = n−2r+|Z ∩ (Z−t)| ≥ n−2r+h > (a+1)h.

In particular t is outside H. Every coset outside F and F−t meets Uₜ. Otherwise its points would be covered by the extra holes or their shifts, requiring at least h extra holes in two distinct cosets. Thus q−2a = a+1, forcing b=1. Also t lies in F. If it did not, Uₜ would meet H. A point there could have no difference in F with any other point of Uₜ, since Uₜ avoids F and F is symmetric. That contradicts the partition.

### Step 2. All such unions of cosets are nested

Consider two choices leading to H,H′, F,F′ with h ≤ h′. We show F′ ⊆ F. Set g = |H ∩ H′|, x = h/g and y = h′/g. In any coset of H+H′ there are y cosets of H and x of H′. Every coset of one kind meets every coset of the other in g points. Let i and j count the respective full cosets in F and F′ inside this region. The two bounds on the extra holes give

    j(y−i) < x/3,    i(x−j) < y/3.

If j>0, the first implies i>2y/3 since x ≤ y. The second forces j=x, and then the first forces i=y. This proves inclusion.

Every t in E lies in its own F and every F is contained in E. Therefore the largest F equals E. Choose a t in the largest one outside all strictly smaller ones, possible by nesting. For this t every partition gives F=E. Fix any s in E and write s=u−v from such a partition. As in step 1, gₛ separates v and v+t. Choose a partition by its values separating those two points. The resulting F′ contains t by symmetry. By the choice of t, F′ must be E. Applying the disjointness in step 1 at s gives

    E ∩ (E−s) = ∅    for every s in E.

In particular no sum of two elements of E belongs to E.

### Step 3. The only possible exceptional shifts are 2 modulo 4

Use the quotient G/H of order q=3a+1 from the largest F. The image of E consists of a residues. It has the same no-sum property because E is a union of whole cosets. It is invariant under units modulo q. Every such unit lifts to a unit modulo n by choosing residues avoiding the other primes via the Chinese remainder theorem. Elements of a given order in a cyclic group are related by multiplication by units.

No occupied residue can have odd order, since doubling preserves an odd order. Therefore q is even and a is odd. Negation symmetry then forces the unique nonzero self-inverse residue q/2 into the image. An element of order divisible by four would retain its order on adding q/2, again impossible. Indeed in its cyclic subgroup of order d the addition multiplies it by 1+d/2, coprime to d. All occupied residues have orders divisible by two exactly once. Thus they are either all odd or all even according to the power of two in q.

In the partition chosen above take u−v=t. We have gₜ(−u−t)=gₜ(u), so −u−t belongs to A. Subtracting v gives −2u in E. Hence all occupied residues are even. Two disjoint translates E and E−t now occupy 2a even residues, so 2a ≤ q/2. With q=3a+1 and a≥1 this forces q=4. Thus E is precisely the set of frequencies congruent to 2 modulo 4.

### Step 4. Binary values exclude this exception

On the subgroup of multiples of four, ψ is a character. It extends from that subgroup to a character of G by choosing a fourth root consistent with ψ(4). Explicitly, for n=4h take ψ(4)=exp(2πi c/h) and extend by exp(2πi cs/n). Rotate Y to divide the ratio by this character. Now ψ is one on multiples of four, constant λ on the class 1 modulo 4, and λ⁻¹ on the class 3 modulo 4.

Group positions into columns j,j+h,j+2h,j+3h. The four-point Fourier transform down a column at residue p is the sum of the spatial Fourier modes of indices congruent to p modulo 4, each multiplied by its inverse-transform phase at j and divided by h. This follows by summing the four geometric terms. In particular the missing residue 2 forces the two alternating sums of bits to agree in each column. Each column is constant or a rotation of 1100.

At least one column is nonconstant, otherwise the support lies in multiples of four. For that column the first harmonic is nonzero and is multiplied by λ from X to Y. Both columns must be rotations of 1100. Thus λ is a fourth root of unity and ψ agrees with a character on its whole domain. This contradicts E being nonempty. The upper bound follows.

## Falsification tests

1. For n=6 through 18 enumerate every binary ring up to rotation. Compare the full histogram and the histogram one slot shorter. Require no ties at k and at least one tie among rings with equal pair counts at k−1. Check all triple counts across tied 3-decks, recording every ambiguous pair and the smallest number of missing Fourier frequencies there. Compute the holes using exact polynomial arithmetic. Check each lower construction directly, also at 19, 23, 27, 31, 64, 97 and 137.
2. For n=6 through 50 try **every** unit-invariant frequency support containing zero with r<n/3. This includes supports that no binary input realizes. Check how much follows from equal ratios alone. For each t start with the comparisons gₜ(u)=gₜ(−u−t) and make all entries equal for t in S. Close under transitivity and the reversible rule

       gₜ(u)=gₜ(v)  ⇔  g_{u−v}(v)=g_{u−v}(v+t).

   Predict that all shifts close except precisely the class 2 modulo 4 when 4 divides n and that whole class is absent. Indeed a partition into unions of equivalence classes satisfies the arguments in steps 1–3, including propagation of a failed comparison in both directions. In the exceptional case arbitrary unit phases λ and λ⁻¹ on the odd classes give consistent partial ratios. Choosing λ with λ⁴≠1 witnesses a real ambiguity at each missing shift of residue 2. Both odd classes meet Uₜ because the extra holes number less than n/12. This tests an intermediate step without using binary values.
3. Try to drop hypotheses. The binary masks 315 and 441 at length 12 were selected in a small pilot as a sparse-support 3-deck tie. Verify their non-equivalence, Fourier zeros, equal triple counts and distinguishability by the requested width. At n=8 compare the integer signals (10,6,5,6,0,6,5,6) and (8,6,9,6,2,6,1,6). Verify equal third-order correlations and only two Fourier holes despite inequivalence by rotation. These are controls on the dense-support lemma. Neither pair is offered as a counterexample to the binary histogram statement.

Save the ring comparisons in `widths.csv`, the support checks in `frequency.csv` and the two failures under weakened assumptions in `controls.csv`. A separate checker will regenerate rings, frequencies and the equality closure independently. No floating-point identity tests or new wave simulations are required.
