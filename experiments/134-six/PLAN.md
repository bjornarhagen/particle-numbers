# 134 · What can hide from every triple on a six-mark ring?

[102](../102-windows/) explains how a cubic memory reads counts of three marked positions. Do those counts determine a ring with exactly six marks? A negative example is already known from 102, and the answer for 27 follows from known results about prime powers. Here we ask for **every** ring size and every six-mark input.

Write X for a subset of the cyclic group of order n and also for its indicator. Put

    C(t) = Σᵢ X(i) X(i+t),     T(s,t) = Σᵢ X(i) X(i+s) X(i+t).

All lags are directed. The full table T, including repeated positions, is the three-point correlation or 3-deck. A rotation does not change it. Reflection can change it.

**Claim.** Among six-mark rings considered up to rotation the only distinct unordered pair with equal T occurs when n=12d for an integer d≥1. It consists of the following two sets of positions multiplied by d.

    X = {0,1,3,4,5,8},    Y = {0,3,4,5,7,8}.

These are masks 315 and 441 at size twelve. They are reflected copies up to rotation. We predict exactly one such tie at each multiple of twelve. We will test the two finite steps of the proof below independently. The plan follows the earlier results in [102](../102-windows/README.md#when-the-first-word-arrives-earlier) and [129](../129-recovery/), a pilot on the row sums below and a check of the example's four-mark counts. It precedes our new enumerations.

For context, [Keleti and Kolountzakis](https://arxiv.org/abs/math/0603415) classify cyclic group orders where **every subset** is recoverable from the 3-deck. [Pebody](https://doi.org/10.1017/S0963548303005807) studies reconstruction by counts of subsets in finite abelian groups. Our focus here is the fixed cardinality six. We use [Kneser's addition theorem as stated by DeVos](https://arxiv.org/abs/1303.3539). We make no claim of novelty.

## A single exact retention

Consider the raw sums P of [102](../102-windows/README.md#what-a-history-of-cubic-readings-measures), with P₀=0 and

    Pₜ = Σᵢ (Σ_{j=0}^{t−1} rʲ X(i−j))³.

For t=w+1 ≥ 2 the second difference Qₜ=Pₜ−(1+r³)Pₜ₋₁+r³Pₜ₋₂ retains only cubic terms containing both end positions. At r=1/7 this gives

    7^(2w) Q_{w+1} / 3 = C(w)(1+7^w) + 2 Σ_{j=1}^{w−1} T(j,w) 7^j.

The right side is an integer. Its remainder on division by seven gives C(w), between zero and six. Subtract C(w)(1+7^w) and divide by two. The base-seven digits give T(j,w) because these counts are also at most six. The choice seven comes from bounding a digit. Any larger integer base works too. This does not explain why a particular pair separates in seven **slots**.

Through width k this determines all marked pairs and triples that fit within k consecutive positions. Conversely those counts determine the P readings. By [129's marginal calculation](../129-recovery/PLAN.md#what-hₖ-already-determines), at width K=floor(2n/3) they determine the remaining triples. That argument needs only pair and visible triple counts. Thus subject to the claim above an exact history through K suffices except on the displayed pair. For n≡3 modulo 6, n≥15, the last width is necessary in the worst case by [126](../126-gaps/). In particular the proposed sharp bound on 27 slots is 18 readings.

This is an exact-arithmetic result. For t≥1 store Aₜ=7^(3t−3)Pₜ, an integer. With A₀=0 the decoder uses

    [A_{w+1} − 344 A_w + 343 A_{w−1}] / (3·7^w).

If starting from raw Pₜ measured with error, absolute error strictly below 1/(2·7^(3t−3)) suffices to recover Aₜ by rounding. This is only a sufficient tolerance. At t=18 it requires resolving a denominator of 7⁵¹. Known normalization can be undone before this test. We assume exact inputs and exact rational scaling, without asserting that a floating-point or physical instrument provides this precision.

## Reduction to a small cyclic group

Suppose X and Y are inequivalent and have equal T. They have equal C since C(t)=T(t,t). The set of lags with positive counts is X−X=Y−Y. Both patterns lie in cosets of the subgroup these differences generate. Translate each into that subgroup and identify it with a cyclic group of order N. All nonzero counts lie within it. We prove N≤16. Call this the reduced group.

Three special counts at a nonzero lag are impossible.

* C(t)=1 gives the whole signal relative to the unique start of this pair, by reading T(t,u) over u.
* C(t)=5 gives the whole signal relative to the single missing start, by reading C(u)−T(t,u).
* C(t)=6 makes both signals periodic with period t. In the quotient by this period the sets have at most three marks and equal triple counts, dividing by the size of the period subgroup. Up to three marks are identified by a triple including repeats.

### First force five shared marks

Form a six-row matrix F with one row per mark x of X and one column per lag t. Its entry is X(x+t). Define G the same way for Y. Let

    FᵀF = GᵀG = T,    D=FFᵀ,    B=FGᵀ.

The entries of D are counts C of differences between row starts in X. The entries of B count the overlaps of the two rings when a mark in X and a mark in Y are aligned. Both include the aligned position. Each shift with overlap b gives exactly b entries of B equal to b. We have

    BBᵀ = D²,     B1 = D1.

The second identity follows from Fᵀ1=Gᵀ1=C. In each row, sums and sums of squares agree between B and D.

Assume all overlaps are at most four. The diagonal of D is six and the other entries are in {2,3,4}. Comparing 21 possible sorted off-diagonal rows with 84 possible sorted rows of B leaves just these cases.

| Off-diagonal D | Whole B row |
|---|---|
| 22233 | 114444 |
| 33333 | 144444 |

If u rows have the second type, B has 24+u entries equal to four. This number is divisible by four. The only positive option u=4 would force at least four threes in each of the two remaining rows of D by symmetry. So u=0.

Write D=4I+2J+A with I the identity, J the all-ones matrix and A the adjacency matrix of the lag-three-count edges. Every vertex has two neighbors. Since B is one modulo three entrywise, BBᵀ is zero modulo three. Meanwhile

    D² = 16I + 48J + 8A + A².

Two adjacent vertices must therefore share a neighbor. This makes A two triangles.

Write B=4J−3M where M is binary with two ones per row and per column. The column assertion follows by the same argument for Y. The identity above gives MMᵀ=2I+A since A²=2I+A. Distinct rows within each triangle share one column, and rows in different triangles share none. Each column has two ones, so the three pairs inside each triangle use three distinct columns. Order the columns so M consists of two diagonal blocks J₃−I₃.

The matrix D is invertible. On vectors with zero mean in each triangle it acts by 3, just as B does. On the constant vector both act by 18. On the difference of the triangle indicators D acts by 6 and B by −6. Hence O=BᵀD⁻¹ exchanges the two triangle means and leaves deviations from each mean fixed. We have G=OF, since FᵀD⁻¹F projects onto the row space of F and G has the same row space by equality of their Gram matrices.

Any column with three ones in F must therefore fill a whole triangle. Otherwise exchanging the means adds a nonintegral amount to each entry. Choose a lag t with C(t)=3. Its three starts fill one triangle, and each ends within the same triangle because its lag has count three. Translation by t permutes this triangle, so t has order three and that triangle is a coset of the order-three subgroup. Every edge of the other triangle also has a lag of count three. Applying the same reasoning to that lag shows the second triangle is a coset of the same subgroup, unique in a cyclic group. This would give C(t)=6.

Thus there must be a shift with overlap five. An overlap of six would make the patterns equivalent.

### Move one mark

Translate so X=U∪{0} and Y=U∪{d}, where U has five marks, d≠0 and neither 0 nor d is in U. Write H for the subgroup generated by d and r for its size. Each H coset is empty, full or partial according to its occupancy in U.

Pair equality gives

    U(z) + U(−z) = U(z+d) + U(d−z).

Thus U(z)−U(d−z) is constant on each H coset. On a partial coset this constant must vanish. The set of marks on partial cosets is symmetric under z↦d−z.

If a nonzero lag t lies outside U∪(−U), no pair at lag t uses the moved mark on either ring. Let R be the shared set of starts of pairs at this lag. Then

    T_X(t,u) − T_Y(t,u) = R(−u) − R(d−u).

It follows that R is a union of full H cosets in U. Consequently **every nonzero difference from a mark on a partial coset to any other mark of X belongs to U∪(−U)**.

### Case 1. No full coset

Now |X−X|≤11. Suppose N>16. Let h be the size of the stabilizer of X−X. Kneser's theorem gives

    |X−X| ≥ (2c−1)h

where c counts the stabilizer cosets meeting X. For h=2 or 3 the bound forces c=6/h, making X periodic. For h≥4 there must be at least two cosets since X generates the reduced group and X−X cannot be the whole group. This gives at least twelve differences. So h=1, and equality holds at eleven.

In particular U and −U are disjoint, with no antipodal lag in X−X. Also U=d−U. At every nonzero lag in X−X exactly one ordered pair uses 0. Since no lag count is one, U−U=X−X. The involution z↦d−z on U has exactly one fixed point p, because five is odd and 2p=d has at most two solutions in a cyclic group. Write

    U = p + {0, a, −a, b, −b}.

Up to sign the distances inside U are a, b, a+b, a−b, 2a, 2b with multiplicities 2, 2, 2, 2, 1, 1 in each orientation. They represent exactly five different distances up to sign. Two of the first four cannot coincide up to sign as the resulting lag count in X would be at least five. The last two cannot coincide as a±b would have order two. Hence exactly one of the last two coincides with one of the first four.

Exchange and negate a,b as needed. The possibilities reduce to 3a=0, b=2a or b=3a. They all contradict N>16.

1. If 3a=0, U−U consists of the three full cosets of ⟨a⟩ through 0,b,−b and the two points ±2b. These eleven points are distinct. The full coset p,p±a avoids zero, so p=b±a after a possible change of signs. Here p=b would put 0 in U. The remaining entries p±b must represent a and 2b up to sign. Thus 4b=±a. These generators give a group of size at most twelve.
2. If b=2a, the difference set of U has at most nine elements.
3. If b=3a, the unsigned distances are 1,2,3,4,6 times a. Since p belongs to this list up to sign, a generates the group. Take p=2a,4a or 6a after changing signs, as p=±a or ±3a would put 0 in U. For p=2a both a and −a lie in U. For p=4a or 6a, U contains 5a, absent from the list even up to sign for N>16.

### Case 2. A full coset

Some partial mark remains or X and Y would differ by translation by d. Hence r is 2, 3 or 4. Work in the quotient by H. Denote a full class by O and a partial class by x. The entire coset at O−x must be in U∪(−U) by the difference condition. O cannot be zero.

* For r=4 there is one partial mark p. It satisfies 2p=d, so its projected class x has order two. The coset at O−x must be at O or −O, since the other classes hold at most two points in U∪(−U). Thus 2O=x and the quotient has size four. This gives N=16.
* For r=3 there are two partial marks. If their classes differ, each partial class contains at most two points of U∪(−U), by the symmetry of the partial marks. Both classes must belong to {0,2O}. Closure under negation then makes 2O a nonzero element of order two. If the classes coincide, their class x has order two since the zero class has only one place left after excluding 0,d. Now O−x cannot equal x since O≠0. It must equal −O. Either way the quotient is generated by O of order four and N=12.
* For r=2 with one full coset, project X to a set E of size five. The difference set E−E lies within the zero class, the three partial classes closed under negation, and ±O. So |E−E|≤6. Kneser's bound forces the stabilizer of E−E to have size at least four. If E met two or more stabilizer cosets this would give at least twelve differences. Hence E lies in one such coset. It contains zero and generates the quotient, which therefore has size at most six. This gives N≤12.
* For r=2 with two full cosets there is one partial mark p with 2p=d. At an odd Fourier frequency k each full coset contributes zero. Put z=exp(−2πikp/N), so z²=−1. The coefficients of X and Y are 1+z and z²+z, respectively. Their ratio is z, defined for every odd k. The [Fourier identity of the 3-deck](../129-recovery/PLAN.md#a-shared-word-limits-the-number-of-missing-frequencies) extends the same ratio formula to every supported even frequency by writing it as a sum of two odd ones. Thus Y is a translate after all.

The quotient in each case is generated by the displayed occupied classes because X contains zero and generates the reduced group. This completes the reduction to N≤16.

## Exact checks and attempts to break the claim

1. Save the 21 possible sorted off-diagonal rows and every matching row in `overlaps.csv`. Independently check the moment elimination by enumerating ordered rows.
2. Enumerate all six-mark rotation classes at n=6 through 16. Verify the only full T tie is the displayed pair at twelve. This finite step completes the proof, since a tie on a reduced subgroup embeds by multiplication by the subgroup spacing. Independently enumerate through n=30 as a further challenge. On each length count ties and their orientations, enumerate every pair with the same C and compare first unequal word width with first unequal cubic reading. Save counts and maximum widths in `sizes.csv`. Treat a permanent tie separately.
3. Verify the decoder from directly computed integer sums of cubes for every six-mark ring through n=16. At larger enumerated lengths verify the examples attaining the largest finite delay until a cubic distinction. Test the proposed worst-case reading bound and sharpness at 15,21,27.
4. In `controls.csv` check the displayed ambiguity at spacings d=1,2,3,10,137. The first differing word should come at width 4d+1. Test the product of four marked bits at offsets d·(0,1,2,4), predicting zero in X and one in Y. For the largest dilation compare all triple shapes directly without computing huge powers for every start. Also check the seven-mark pair 635 and 889 on fourteen slots from [102](../102-windows/witnesses.csv) to challenge the fixed-cardinality hypothesis. It should tie on all triples despite a length indivisible by twelve.

Use no wave simulations or floating-point equality tests. The all-size result depends on the written reductions, the finite checks and Kneser's theorem. Its use of one retention is a sufficient condition. We make no minimality claim about the integer base.
