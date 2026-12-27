# 100 · When does the memory forget a distinction?

Use the [one-way memory of 99](../99-memory-ring/PLAN.md) on a binary ring of known odd length n ≥ 3. Preserve the direction around the ring. Forget the starting slot. Include the two constant masks when testing complete identification. The gain r is real with 0 < r < 1.

    y_i(0) = 0
    y_i(t+1) = x_i + r y_{i−1}(t)
    P_t(r) = Σ_i y_i(t)³

The device reads P_t divided by n(1 + r + … + r^(t−1))³. Compare entire polynomials. This is equivalent to equality at any one transcendental gain, such as 1/e, by the [transcendence of e](https://web.math.utk.edu/~afreire/m400su06/transcendence%20of%20e.pdf). At a complete lap the normalized result also describes all later complete laps and the steady limit. We make no general sufficiency claim for any single rational gain.

## Proposed classification

**For odd n ≥ 3 the complete-lap cubic curve identifies every binary mask up to rotation exactly when n is prime or a product of two primes, counting repetition.** The positive argument uses only the mean and selected products of Fourier coefficients. The negative construction ties even if every possible gain is read.

### Why two prime factors are still enough

Let F(k) be the Fourier coefficient of the mask, with a negative exponential and normalization 1/n. The pole argument in 99 gives the products F(k)² F(−2k) for every nonzero k. The value at r = 0 gives the mark count. For each divisor d of n consider frequencies whose exponential has order d. By the [substitution argument of 97](../97-bispectrum/README.md), equal products determine that whole group of coefficients up to one common slot translation, with a possibly different translation for each d. Zero groups agree as well. The argument applies at d = 3 because the product then equals F(k)³.

The prime case follows immediately. If n = p², align the order-n group. Then the difference has period p. It is constant in each column of positions congruent modulo p. A binary column can change only by flipping between completely empty and completely full. The column sums therefore agree modulo p. They are also cyclic translates by the order-p group and the mean. If the translation is nonzero, it cycles through every column. A partial column forces all sums equal, so nothing changes. If all columns are empty or full the two masks are already translates.

For n = pq with distinct odd primes, index the slots by residues modulo p and q. After aligning the order-n group, the residual difference is a row function plus a column function because every mixed Fourier coefficient vanishes. The row sums are translates by the order-p group and the mean. Differences between any two row sums of the residual are multiples of q, since residual entries are integers and the difference between two rows is constant. The common residue of the row sums vanishes modulo q because the grand total is zero and p is coprime to q. A nonzero row shift now forces all row sums of the input to be equal, or every row to be full or empty. In the latter case the masks are translates. Apply the same test to the columns. If both sets of sums agree without a shift, the residual row-plus-column function is zero.

### Counterexamples with three or more factors

Write n = pqℓ for arbitrary odd p,q,ℓ ≥ 3. Set m = pq. Number positions from zero. Take

    A = {2pj : 0 ≤ j < q}.

Build B periodically modulo m. Divide this period into q blocks of p slots. In each even block 0,2,…,q−3 mark offsets 1 through p−1. In block q−2 mark the odd offsets only. Leave the last block empty. Compare the unions X = A ∪ B and Y = A ∪ (B+p).

* The positions in A occupy exactly one slot in each column at multiples of p modulo m. The other occupied columns are full. A translation matching the masks would preserve A, impossible for a nonzero shift because the gap from its last point to 0 is uniquely longest. A reflection preserving A sends 1 to 2p(q−1)−1, whose column is absent from Y. The complete pair counts agree. Summing the contributions of A modulo m gives a p-periodic array, so either translation of B has the same cross terms. The same projection argument works for the Fourier products. At frequencies of order dividing m, shifting by p leaves the projected A unchanged. At all other frequencies B vanishes. Doubling preserves order since n is odd.
* Through tick 2p the window cannot contain two marks of A. Contributions using at most one distinct mark of A are independent of the shift of B by p. At tick 2p+1 the q−1 closely spaced pairs in A contribute. Their starts modulo m cover every multiple of p except (q−2)p. Write d for the difference of the two B masks. At offsets j = 1,…,2p−1 past that omitted start, d is −1 on even j and zero on odd j. Thus **T(2,2p) is larger by one in X**, with T from 97, and

      P_{2p+1,X} − P_{2p+1,Y} = 6 Σ_{j=2,4,…,2p−2} r^(4p−j) > 0.

* For the complete-lap equality take the unnormalized steady memory a of A and D of d. Summing over columns modulo m makes the terms involving one a cancel again in the difference of the cubes. Only 3 Σ a_i² D_i remains. The squared response a_i² follows a memory rule with gain r² and impulses 2a_i−1 at marks of A. Thus the remaining sum divided by three is Σ_{i in A}(2a_i−1)W_i, with W_i = Σ_{k≥0} r^(2k) D_{i+k}. The W values sum to zero over A. Also a_{2pj} = c + C r^(2pj) since each mark after the first obeys a_{2pj} = 1 + r^(2p) a_{2p(j−1)}. It remains to check the weighted sum of W.

Here is the coefficient test for that cancellation. Put u = r^p. At multiples of p,

    (1−r³) W_i = Σ_{k≥1} r^k d_{i−k} + Σ_{k≥0} r^(2k) d_{i+k}.

At a nonzero even block offset b, d follows the q-periodic sequence e = (1,−1,…,1,−1,0). At an odd offset it follows o(j) = −e(j+1). For the appropriate sequence s, the offset contributes r^(p−b) P_s(u) + r^(2b) Q_s(u) to (1−r³) Σ_{j=0}^{q−1} u^(2j) W_{2pj}. Here P_s and Q_s denote the following auxiliary polynomials, separate from the time-dependent measurement P_t.

    coefficient of u^(2h+δ) in P_s = Σ_{j=0}^{min(h,q−1)} s(4j−1−2h−δ),   δ = 0,1
    coefficient of u^(2h)   in Q_s = Σ_{j=0}^{min(h,q−1)} s(h+j).

Q_s has only even powers. For h ≥ q−1 all sums vanish. For 0 ≤ h ≤ q−2 both Q sums equal 1 if h is even, minus 1 if 2h ≥ q−1, with zero for each unmet condition. The sequences differ only at q−2 and q−1, which occur together or neither. Antisymmetry of e around −1 makes the even coefficients of P_e and the odd coefficients of P_o vanish. Their remaining coefficients equal −Σ_{j=0}^h e(−2h+4j). In the latter sum pair opposite arguments. Only 0 and the pairs ±(q−1), ±(q+1) can contribute, giving exactly the Q coefficient before the minus sign. Thus P_e = −u Q and P_o = −Q with Q = Q_e = Q_o. The sum over b cancels by

    Σ_{b=1}^{p−1} r^(2b) = Σ_{odd b} r^(p−b) + Σ_{even b} r^(2p−b).

This proves equality of the full cubic curves. The argument concerns the prescribed linear memory followed by a cubic average. We claim no priority. For comparison, the much richer full three-point count distinguishes all masks at odd prime powers and at products of three odd primes by [Keleti and Kolountzakis, Corollary 1.1](https://eigen-space.org/ps/three.pdf#page=5).

## Earlier observations

Before this plan we tried structured columns on 27 slots, including A = {0,6,12} and the single full column 1 or 7 modulo 9. These six-mark inputs tied at exactly ticks 1–6, 9, 18, 26, 27 among the first 27 ticks. The same cancellation holds at n = 9ℓ, ℓ ≥ 3. The B terms project as above. For the two single columns, the three W values are proportional to (r⁶,−1−r⁶,1), which cancels by the recurrence for a.

Exploratory checks included small progressions, inspection of coefficient dependencies for odd p,q through 13, and direct checks by a second reader for p,q in {3,5,7}, ℓ in {3,5}. The general construction and proof are informed by these observations. They are distinct from the new prefix and control comparisons.

## Tests on fixed examples

1. In `columns.csv` test the count and **all** diagonal products together on all rotation classes including constants at n = 3,5,9,15. Use integer counts of a+b−2c modulo n for marked triples. Their Fourier transform gives all products up to normalization. Also test structured families for (p,q) = (5,5), (5,7), (7,5), (7,7) at n = pq. Use all unions of columns modulo p, then separately a singleton at 0 plus any union of columns excluding column 0. Count distinct rotations and distinct outputs. Require equal counts. Compare with the count alone.
2. In `witnesses.csv` and `prefixes.csv` take every ordered p,q,ℓ from {3,5,7}, allowing repetitions. Compare all q shifts B+kp for k = 0,…,q−1. The specified witness pair always means k = 0 and 1. For the three sparse 9ℓ cases compare just columns 1 and 7. Check pair counts, Fourier products, T(2,2p) or T(4,6) in sparse cases, equivalence under rotation or reflection, first and last distinguishing ticks, the full polynomial at every tick and the first predicted gap. For sparse cases expect 6r⁸ at tick 7. Check full-curve equality and the loss of an earlier distinction at tick n.
3. For each of the 27 general cases try two changes to A. Move the mark at 2p forward by m. Separately replace the spacing 2p by p. Both keep the same projection modulo m and hence the pair and diagonal matches. Test whether **each** change breaks the complete-lap tie for the specified pair in every case. Retain exceptions.
4. For every prefix of every family report distinct polynomial counts, number of unique members, largest tie and affine rank of the coefficient vectors. Compare with each family's complete-lap values. Test whether some earlier time separates every distinct rotation, where the maximum rank occurs, and whether the full lap ever loses all distinctions. Also report the signed difference of the normalized witness readings at r = 1/2. Compare this rational gain separately from the entire curve. No claim that every gain or every initial ring is covered by the numerical checks.

## Separate corollary for even lengths

For the raw, uncentered binary reading, even sizes 2, 4, 6, 8 and 10 suffice. We checked these five cases independently before this plan froze. Including the two constant masks gives 3, 6, 14, 36 and 108 rotation classes, all with distinct full-lap polynomials. Repeat the finite check by evaluating the integer coefficient lists packed in base 1,024. Each coefficient counts at most n³ choices of slot and two delays since the third delay is fixed by the degree. Thus there is no carry between digits for n ≤ 10. Compare with the nonconstant counts in [99](../99-memory-ring/).

For **every even n ≥ 12**, [Keleti and Kolountzakis, Theorem 2.22](https://eigen-space.org/ps/three.pdf#page=12) give binary subsets of the cyclic group that are not translates but have identical complete three-point counts, including repeated offsets. See also [Corollary 1.1](https://eigen-space.org/ps/three.pdf#page=5). Expanding the cube at any tick gives

    P_t(r) = Σ_{0≤u,v,w<t} r^(u+v+w) T(u−v,u−w).

The published counterexamples therefore tie at every gain and every tick. This negative result follows by deduction. The positive small cases need a direct check because compressing a complete three-point portrait can lose information.
