# 97 · One reading can distinguish every pattern on a prime ring

**For a known ring size n ≥ 3, one exact cubic reading distinguishes every nonconstant binary pattern up to rotation if and only if n is prime.** The reading mixes the first two Fourier harmonics of the entire ring. A local instrument faces a different limit. On 19 slots it takes an arc of 12 slots to preserve all distinctions available from three-point counts.

The word **exact** matters. On 19 slots all 27,594 rotation classes give different readings. After uniform conversion to 16 bits, just 656 classes have a reading to themselves. Even at 32 bits, 12 pairs still tie. We checked all 58,794 nonconstant classes on rings of 3 through 19 slots. The proofs below cover larger sizes.

## What the instrument reads

Mark each slot j with x(j) = 0 or 1. Keep the direction around the ring but discard the starting slot. A mirror image counts as different unless a rotation matches it. Exclude the empty and full rings because all their nonzero frequencies vanish. Define

    F(k) = Σ_j x(j) exp(−2πijk/n) / n
    B = F(1)² conjugate(F(2))
    S = Re(exp(−iπ/4) B) = (Re B + Im B)/√2.

Rotating the mask multiplies F(1) by a phase and F(2) by its square. They cancel in B. This is a single entry of the [bispectrum, a Fourier representation of the three-point correlation](https://pmc.ncbi.nlm.nih.gov/articles/PMC5966049/). To obtain S directly, synthesize two tones with a known relative phase.

    v(t) = 2 Re(F(1) exp(it) + exp(iπ/4) F(2) exp(2it))
    S = mean(v³)/6.

Only the frequency triples (1,1,−2) and (−1,−1,2), including permutations, contribute to the mean over a period. The cube has no harmonic above six. Seven equally spaced samples therefore give its mean exactly in ideal arithmetic. Six can also pick up the sixth harmonic. These samples are of the synthesized waveform. Measuring the two input coefficients already requires information from the whole ring.

### The launches that fooled every pair measurement

In [89, group 274](../89-homometry/README.md), these two four-pulse patterns had identical initial pair statistics. We rebuilt the launch velocities at grid spacing 1/32, using the same seventh-degree pulse and normalization. For each frequency k = 1, 2, the velocity coefficient is F(k) times the known gain and the within-slot average of p(z) exp(−2πikz/13). The uniform background contributes zero. Dividing by those factors recovered the two mask coefficients to within 4 × 10⁻¹⁷.

| Marked slots | Seven samples, S | Six samples |
| --- | ---: | ---: |
| 0, 1, 3, 9 | +0.00228554 | +0.00160249 |
| 0, 2, 5, 6 | −0.00070792 | −0.00148925 |

The separation is already present in the input. We selected and mixed the launch harmonics ourselves. This result gives no rule for converting the sign of S into final winding.

## Proof for the global reading

**First recover the first harmonic up to rotation.** Take any odd n and rational inputs. Write ζ = exp(−2πi/n). Every Fourier coefficient belongs to the field K of rational expressions in ζ. We use two standard facts about [cyclotomic fields](https://kconrad.math.uconn.edu/blurbs/galoistheory/cyclotomic.pdf#page=7). Replacing ζ by any primitive nth root preserves rational equalities. Every root of unity in K has order dividing 2n. In particular K excludes i.

1. Equal readings S require equal complex products B. Otherwise the difference Δ between products satisfies Re Δ + Im Δ = 0, so Δ/conjugate(Δ) = −i, impossible in K. The angle π/4 is convenient. Any nonzero rational weights a and b on the two components work, since a tie would give the ratio −(a+ib)/(a−ib) and put i in K.
2. The substitution σ taking ζ to ζ^(−2) is invertible because n is odd. It sends F(1) to F(−2) = conjugate(F(2)). So B = 0 exactly when F(1) = 0. If both products are nonzero and equal, let R be the ratio of the first coefficients. Then R² σ(R) = 1.
3. Iterating σ(R) = R^(−2) until the substitution returns to the identity gives R^((−2)^d−1) = 1 for some positive d. This exponent is odd. The order of R therefore divides n, so R = ζ^j for some slot shift j. Conversely, such a phase on F(1) gives its square on F(2) by the same substitution, preserving B. Thus at every odd n, S carries exactly the information in the first coefficient up to slot rotation for rational inputs.

**Where the prime enters.** At a prime p the minimal polynomial of ζ is 1 + z + … + z^(p−1). Rotate one mask to make its first coefficient agree with the other. Their difference polynomial has degree at most p−1 and vanishes at ζ. Its coefficients must all be equal. Two nonconstant binary masks cannot differ by a nonzero constant. This proves the claim at primes, including the impossibility of a zero first coefficient. [Levinson and Markel, Theorem 1](https://whale.seas.upenn.edu/vmarkel/EPUBS/IEEETSP_2021_69_3484_AAM.pdf#page=4) give a related result for binary Fourier coefficients with the origin retained.

**Counterexamples at every composite size.** Each pair below has equal mark counts.

* For an odd composite n = ab with a,b ≥ 3, let H = {0,a,…,(b−1)a}. Compare {0} ∪ (H+1) and {0} ∪ (H+2). Both polygons sum to zero in harmonics 1 and 2. Both masks give F(1) = F(2) = 1/n. A rotation matching the masks would have to match their unique singleton residue classes modulo a and hence map the lone mark 0 to 0. The two polygons differ. On nine slots this gives {0,1,4,7} and {0,2,5,8}.
* For n = 2m ≥ 6, start with {0,…,m−1} and move mark 1 to m+1. Each mask has one mark per opposite pair, making F(2) zero. Only the first mask is consecutive. At n = 4 two adjacent marks have F(2) zero, while opposite marks have F(1) zero.

At n = 2 there is only one nonconstant rotation class and F(2) is the mean. At n = 3 the two harmonics are conjugates and S simply separates one mark from two. For primes p ≥ 7 the cubic degree has real content. The mask {0,1,3} and its mirror have identical pair counts and distinct circular orders. Any rotation-invariant polynomial of degree at most two can be averaged over rotations to express it using only constants, the count and pair counts. It cannot distinguish those masks. The unshifted cubic Re B also ties mirrors because reflection conjugates B.

## Proof of the shortest sufficient arc

Let T(a,b) count positions j where j, j+a and j+b are all marked. Keep repeated offsets, which supply pairs and the total count r. The full collection determines every mask up to rotation for prime sizes by [Radcliffe and Scott, Theorem 3](https://people.maths.ox.ac.uk/scott/Papers/reconzn.pdf#page=6). It also works for many composites. [Keleti and Kolountzakis, Corollary 1.1](https://eigen-space.org/ps/three.pdf#page=5) give the complete list, powers of odd primes, products of at most three odd primes counting repetitions, and 2, 4, 6, 8, 10. On nine slots the full portrait separates all 58 classes, while S gives only 39 values. On 12 slots even the full portrait gives only 349 values for 350 classes.

Restrict to 0 ≤ a ≤ b ≤ w. These counts still average over **every** starting slot. The window spans w steps and contains w+1 slots. For every n ≥ 6 the smallest width preserving all distinctions in the full collection is

    w = floor(2n/3) − 1.

Write n = 3q+s. The table supplies a difficult three-mark pattern and the gap shapes omitted at the proposed width.

| s | Gaps between consecutive marks of the difficult pattern | Omitted gap shapes |
| ---: | --- | --- |
| 0 | q−1, q, q+1 | (q,q,q) |
| 1 | q−1, q, q+2 | (q,q,q+1) and (q−1,q+1,q+1) |
| 2 | q−1, q+1, q+2 | (q,q+1,q+1) |

**Necessity.** Each difficult pattern has three distinct gaps, so its mirror has a different cyclic order. The full portrait separates them. The shortest arc containing the three marks spans n minus the largest gap, exactly w steps. Narrower windows miss every distinct-site triple in either pattern and all pair counts agree.

**Sufficiency.** At w all pair counts are available by reversal. Any missing triple must have all three gaps below n−w. Since they sum to n this leaves exactly the shapes in the last column. Each has a repeated gap, hence only one cyclic order. The identity Σ_b T(a,b) = r T(a,0) over all b recovers the missing terms. Set a = q. Every unknown term in this sum is a copy of the count for the shape containing q. When s = 1, set a = q−1 for the other shape. Neither gap nor its reverse occurs in the competing shape. This recovers everything the full portrait can distinguish, including when it already has ties.

On 19 slots width 10 leaves 12 classes ambiguous and width 11 resolves all of them. Restricting to exactly nine marks changes the minimum to 9. These proofs use established Fourier and counting results. We make no claim of priority.

## How much precision survives?

The [plan](PLAN.md) fixed uniform bins on [−1/8,1/8] for each real channel. The bound follows by summing F(k) over either the marks or their complement, giving |F(k)| ≤ 1/2 for k = 1, 2 and n ≥ 3. The table counts classes whose **own bin is unique**. Each rotation class has equal weight.

| Slots | Classes | S, 16 bits | S, 24 bits | S, 32 bits | Closest S gap | Upper bound from range alone |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 2 | 2 | 2 | 2 | 0.05238 | 0.25 |
| 5 | 6 | 6 | 6 | 6 | 0.002161 | 0.05 |
| 7 | 18 | 18 | 18 | 18 | 0.0002266 | 0.01471 |
| 11 | 186 | 170 | 186 | 186 | 7.04 × 10⁻⁷ | 0.00135 |
| 13 | 630 | 402 | 626 | 630 | 9.29 × 10⁻⁹ | 3.97 × 10⁻⁴ |
| 17 | 7,710 | 662 | 7,406 | 7,710 | 3.70 × 10⁻¹⁰ | 3.24 × 10⁻⁵ |
| 19 | 27,594 | 656 | 23,564 | 27,570 | 3.41 × 10⁻¹² | 9.06 × 10⁻⁶ |

The 16-bit test failed at every tested prime from 11 up. The 32-bit test failed at 19. With exactly nine marks known on 19 slots all 4,862 classes were alone at 32 bits. Splitting the same budget across Re B and Im B gave 23,862 unique classes out of 27,594 unrestricted, while unshifted Re B alone gave 1,022 even at exact precision. The comparison depends on the fixed ranges and bin placement. It does not cover adaptive conversion.

The closest pair on 19 slots gave −0.000303081157396 and −0.000303081153987. They occupy the same 32-bit bin. For ideal nearest-value classification with additive error, an absolute error below half the smallest gap, about 1.70 × 10⁻¹², guarantees separation. At half a gap the errors could move both readings to their midpoint. This bound assumes perfect preparation and calibration.

### What follows for 137

Every nonconstant binary mask on a prime ring has p different rotations. Thus M = (2^p−2)/p classes must fit into the output. At **p = 137**, M ≈ 1.27171 × 10³⁹ lies strictly between 2¹²⁹ and 2¹³⁰. Even a perfectly assigned fixed-length output needs **at least 130 bits**. This is a counting lower bound. It does not promise that a uniform 130-bit sensor will separate them.

Sorting M distinct readings inside an interval of length 1/4 leaves M−1 gaps. At least one gap is at most **1/[4(M−1)] ≈ 1.966 × 10⁻⁴⁰**. The closest actual gap could be much smaller. The local result gives w = 90, or 91 slots, with gaps (44,46,47) supplying the mirror obstruction. These are deductions without enumerating 137-slot masks. The same arguments apply to every odd prime. Nothing here singles out 137 as a physical constant.

## Reproduce the checks

Run `python run.py 97` to regenerate the tables and `python -B experiments/97-bispectrum/check.py` to verify them.

* [windows.csv](windows.csv) gives pair and local triple counts. [resolution.csv](resolution.csv) compares the shifted scalar, plain real part and complex reading. The `half` group uses floor(n/2) marks. Each table records the number of input classes, distinct outputs, unique classes and largest tie.
* [examples.csv](examples.csv) gives closest pairs, composite collisions, mirror witnesses and the two rebuilt launches. Coefficient and sample columns use floating point, so exact zeros can appear as tiny residuals. The gap column uses the higher-precision calculation.
* The [driver](bispectrum.py) counts triples with a given value of a+b−2c modulo n. It reduces integer polynomials at roots of unity of order lcm(8,n) to test exact equality, then uses cosine values at 55 decimal places for binning. It treats rational boundaries exactly, checks a margin for irrational readings and verifies the seven-sample formula on every class.
* The independent [checker](check.py) constructs rotation classes by extending periodic prefixes, evaluates local triples on slot arrays and computes both Fourier coefficients directly at 42 decimal places. It repeats the comparisons, verifies the closest pairs and checks the additional sixth-harmonic contribution in the six-sample average.
