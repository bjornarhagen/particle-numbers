# 97 · Can one cubic reading tell which slots were occupied?

[89](../89-homometry/) found two launch masks on 13 slots with identical pair counts at every lag and different final windings. Read the launch alone here. Keep the direction around the ring, forget the origin, and count a rotated mask as the same object. Reflections stay distinct unless they are rotations. Exclude the two constant masks, which have no nonzero frequency.

## One global reading

Use binary masks x on n slots and the following normalization.

    F(k) = Σ_j x(j) exp(−2πijk/n) / n
    B = F(1)² conjugate(F(2))
    S = Re(exp(−iπ/4) B)
    v(t) = 2 Re(F(1) exp(it) + exp(iπ/4) F(2) exp(2it))

Changing the starting slot cancels out of B. This is one product in the [bispectrum](https://pmc.ncbi.nlm.nih.gov/articles/PMC5966049/), the Fourier transform of the three-point correlation up to normalization and index convention. The only triples of frequencies in v that sum to zero are permutations of (1,1,−2) and their negatives. Thus mean(v³)/6 over one period gives S. Seven equally spaced samples suffice because the highest harmonic of the cube is six. Six samples can mix that harmonic into the mean. The phase t sweeps a synthesized waveform from two measured coefficients. It is independent of the model's time.

**Prediction.** For n ≥ 3, the exact scalar S distinguishes all nonconstant masks up to rotation if and only if n is prime. This requires a known n and exact binary values. Both frequencies use the whole ring. One real number at unlimited precision can contain arbitrarily many bits.

* At an odd prime p, F(k) cannot vanish for k ≠ 0 mod p. A binary polynomial of degree at most p−1 vanishing at a primitive pth root must be a multiple of 1 + z + … + z^(p−1). Compare [Levinson and Markel](https://whale.seas.upenn.edu/vmarkel/EPUBS/IEEETSP_2021_69_3484_AAM.pdf) on the known-origin binary Fourier problem.
* Write ζ = exp(−2πi/p). If two S readings coincide while the complex products differ by Δ, then Δ/conjugate(Δ) = −i. This is impossible in the field of rational expressions in ζ. Its roots of unity have orders dividing 2p, by [Conrad's notes, Theorem 4.1](https://kconrad.math.uconn.edu/blurbs/galoistheory/cyclotomic.pdf#page=7).
* Hence B agrees. Substitution of ζ^k for ζ preserves rational equalities for every k ≠ 0 mod p. Let R be the ratio of first Fourier coefficients and σ the substitution ζ → ζ^(−2). Since conjugate(F(2)) = F(−2), equal products give R² σ(R) = 1. Thus σ(R) = R^(−2). The substitution permutes finitely many powers, so for its order d this gives R^((−2)^d−1) = 1. Its order is odd, so it divides p. Then R = ζ^j. Substitution of ζ^k for ζ gives ratios ζ^(jk) for all nonzero frequencies, a rotation. A remaining difference in the zero frequency would add a constant, impossible between two nonconstant binary masks.
* For odd composite n = ab, a,b ≥ 3, let H = {0,a,…,(b−1)a}. The masks {0} ∪ (H+1) and {0} ∪ (H+2) both give F(1) = F(2) = 1/n, since each polygon sums to zero at both frequencies. A translation matching them must preserve the singleton in its own residue class modulo a. This fixes 0, leaving the distinct polygons. For n = 2m ≥ 6 use {0,…,m−1} and replace slot 1 by m+1 in the second mask. Both have one mark per opposite pair, so F(2) vanishes. Only the first is consecutive. On four slots compare two adjacent marks with two opposite marks. Their products vanish for different reasons.
* On two slots there is only one nonconstant rotation class and F(2) is the mean. On three slots F(2) is the conjugate of F(1), and the two possible mark counts give opposite scalar signs. These small cases cannot test handedness. At primes p ≥ 7 the marks {0,1,3} have three different circular gaps. Their reflected order cannot be a rotation, yet all pair counts agree. Every translation-invariant polynomial of degree at most two in a single binary mask is a sum of weighted pair counts, a count term and a constant. This gives a lower bound on the degree for this class of measurements.

For **any odd n and rational input**, the same substitution argument shows that matching S is equivalent to matching F(1) up to a slot rotation. If F(1) is zero then B is zero. Conversely a zero B requires zero F(1), since F(−2) is its image under the invertible substitution. With nonzero coefficients the ratio argument works unchanged, and a rotation clearly preserves B. Primality enters when recovering a binary mask from F(1). The projection angle is also a choice. For any nonzero rational a,b, equality of a Re(B) + b Im(B) with Δ ≠ 0 would imply Δ/conjugate(Δ) = −(a+ib)/(a−ib), forcing i into the same field. We test equal weights and the zero-phase control. The information comes from a globally measured initial arrangement, before any wave evolution.

## How much of the ring must local measurements cover?

Let T(a,b) count translations placing marks at all three offsets 0,a,b. Include coincident offsets to retain pairs and the total count r. [Radcliffe and Scott](https://people.maths.ox.ac.uk/scott/Papers/reconzn.pdf#page=6) proved prime-size reconstruction from the full three-point data. [Keleti and Kolountzakis, Corollary 1.1](https://eigen-space.org/ps/three.pdf#page=5) give the full classification. All masks are determined for powers of odd primes, products of at most three odd primes counting repetitions, and n in {2,4,6,8,10}. This allows many composites. The scalar test is more restrictive.

Keep only T(a,b) with 0 ≤ a ≤ b ≤ w. The arc contains w+1 slots including its endpoints. Predict that for **every n ≥ 6**, the least w retaining all distinctions in the full portrait is floor(2n/3)−1. This can hold even when the full portrait fails to identify every mask.

1. Write n = 3q + s. For s = 0, 1, 2 respectively, use a three-mark mask with gaps (q−1,q,q+1), (q−1,q,q+2) or (q−1,q+1,q+2). The three distinct gaps distinguish the mask from its mirror in the full portrait. The shortest arc covering all three marks has width n minus the largest gap, exactly the predicted w. Narrower windows miss all distinct-site triples and the pair counts agree.
2. At the predicted width the observed pairs already cover all separations by reversal. Each omitted triple must have all gaps strictly less than n−w. For s = 0 this leaves only (q,q,q). For s = 1 it leaves (q,q,q+1) and (q−1,q+1,q+1). For s = 2 it leaves only (q,q+1,q+1). Each shape has repeated gaps, so its order up to a cyclic shift is unique.
3. Use Σ_b T(a,b) = r T(a,0) with b ranging over the ring. Fix a = q. This equation recovers the count for the shape containing gap q because its unknown terms are copies of that count. For s = 1 use a = q−1 for the other shape. Neither chosen separation nor its reverse occurs in the competing shape. All remaining terms are known. Thus the local portrait determines the full one.

These arguments adapt standard Fourier and counting facts. We make no claim of priority.

## Exhaustive tests and precision limits

Enumerate one representative per nonconstant rotation class for every n from 3 through 19. Give each class equal weight. Repeat the comparisons within the fixed count r = floor(n/2). Score the number of distinct outputs, the number of classes alone at their output and the largest tie. No fitting or discarded cases.

* In `windows.csv`, report all forward widths from 0 to floor(2n/3), which covers the entire portrait. Also compare all pair counts. Check the predicted minimum width on the unrestricted population, and retain any difference at fixed count.
* In `resolution.csv`, measure S, the unshifted Re(B) and both components of B. Identify exact ties by integer polynomial reduction at roots of unity. In particular, Re(B) must tie every reflected pair. Check that seven-sample means recover S to 10⁻¹² on every mask.
* Use the same total budgets of 8, 12, 16, 24 and 32 bits. Split equally between components for complex B. Use half-open uniform bins on [−1/8,1/8], putting an internal boundary into the upper bin, and include the right endpoint in the last bin. For a nonzero frequency, summing over the marks or the complementary mask bounds |F| by min(r,n−r)/n ≤ 1/2. This gives a common fixed range without fitting to the data. Use high precision and check exact bin boundaries. Test whether 16 bits and whether 32 bits identify **every** unrestricted class at each prime. A high percentage alone fails this test.
* In `examples.csv`, include the closest scalar pair at each prime with at least two candidates, explicit composite collisions, the spatial mirror controls and the two 13-slot launches of [89, group 274](../89-homometry/README.md). Check the latter by rebuilding the seventh-degree velocity profile at slot length 8, strength 1 and grid spacing 1/32. Divide the two velocity coefficients by the known gain and within-slot responses. Compare with the mask coefficients and show the effect of replacing seven samples by six.
* Compare the closest prime spacing with the upper bound 1/(4(M−1)) for M distinct classes in the fixed range. An additive scalar error strictly smaller than half the minimum spacing guarantees separation by nearest reading. At half that spacing the two closest values can agree. This is an ideal readout limit, with no assumed noise distribution. It neither prices the global Fourier measurement nor models errors in pulse preparation.

The new tests identify a launch under stated assumptions. They do not predict the winding or require the field to calculate the statistic.
