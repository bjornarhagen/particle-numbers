# 318 · What happens when we remove the easy composites?

Choose a count uniformly from the primes in [N,2N), or uniformly from the composites in that same range. Give the two groups equal prior probability. A simple camera can score extremely well because most composites fail at least one small residue check. What happens if we exclude those easy cases?

**Prediction.** With the single growing screen below, the distributions of the **entire observation history** for the two groups approach one another in total variation for every fixed observer of [305](../305-movies/). This also applies to the fields with fixed profiles and bounded time windows per reading in [307](../307-forcing/). In particular the best balanced accuracy given these observations tends to 1/2. The observer can randomize and select later measurements from earlier reports. There is no common convergence rate over instruments. A sufficiently precise fixed camera can be perfect over any preassigned finite range.

Use z=⌊√(10 log₂ N)⌋. Screen the composite group by keeping only counts divisible by none of the primes ≤z. Keep the prime group unchanged. We also predict the same indistinguishability in the iterated limit, first N→∞ with a fixed screen, then z→∞. We make no average-case claim for all possible composite distributions.

## How to get an excellent ordinary score

For an integer cutoff z let M be the product of primes through z. A stationary pure winding gives the phase n/M in turns at position 1/M. With calibrated initial phase and error less than 1/(2M), the phase identifies the residue modulo M. Say prime on the residues coprime to M. A separate setting for each small prime is another option.

Let ρ=∏_{p≤z}(1−1/p). For fixed z the fraction of all counts passing this check tends to ρ. Primes have density zero and all sufficiently large primes pass. Hence balanced accuracy tends to **1−ρ/2**. For z=7 this is 31/35. The limit can be made arbitrarily close to one since

    1/ρ = ∏_{p≤z} (1+1/p+1/p²+…) ≥ Σ_{j=1}^z 1/j.

Increasing z costs more settings or finer precision. Against the screened composites the same yes/no rule has accuracy exactly 1/2 when N>z. A different rule could still use the precise residues or other wave measurements. We compare full report distributions to cover all such decision rules.

For distributions P,C let TV be the supremum of |P(B)−C(B)| over events B. With equal prior probabilities the best accuracy is (1+TV)/2, by using the event where P's density exceeds C's relative to P+C. TV is also half the integral of the absolute density difference. This permits the final decision rule to know the two distributions for each N.

## Compare single harmonics

Write e(t)=exp(2πit). Fix real α,β and compare averages of

    e(αn+βn²).

We use two known results about primes.

* For a fixed modulus d, each coprime class contributes asymptotically N/(φ(d) log N) primes in our interval. Here φ counts the coprime residues. This follows by subtracting the endpoint estimates in [Montgomery and Vaughan, Corollary 11.20](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf#page=24). For a fixed modulus even the possible secondary term has exponent strictly below one.
* If α or β is irrational the prime average tends to zero by [Rhin's polynomial theorem](https://doi.org/10.4064/aa-23-3-217-248), as in [305](../305-movies/PLAN.md#why-no-such-margin-separates-primes) and [Bergelson et al., proof of Theorem 2.1](https://people.math.osu.edu/bergelson.1/BKMS_PrimePowers.pdf#page=13). The interval version follows from the averages up to N and 2N and the prime count estimate.

For composites use first the periodic weight

    w(n) = 1/ρ on counts coprime to M, zero otherwise.

It has mean one per period. The chosen rule has M≤z! and log(z!)≤z log z=o(log N). In particular M≤N^(1/16) eventually. Also 1/ρ≤z by including all integers 2,…,z in the product of j/(j−1). The total weight divided by N is 1+O(M/N) by completing periods. Primes contribute at most O(z/log N), tending to zero. Thus for bounded sequences it suffices to prove the comparison using (1/N)Σ w(n) times the sequence.

If both coefficients are rational, let d be a common denominator. Eventually M contains all prime divisors of d. On complete periods of length lcm(d,M) the weighted residues modulo d are then uniform on the coprime classes by the Chinese remainder theorem. Omitting incomplete periods costs O(dM/N). This gives the prime average in the limit.

For the iterated limit with fixed z the weight has a finite Fourier expansion. Irrational harmonics have zero limiting average after weighting. For linear phases this follows by geometric summation. For irrational quadratic coefficients use the consecutive-shift argument of 305. Rational harmonics have periodic limits that agree with the prime limits once z includes all prime divisors of d. The challenge for a single growing screen is to handle irrational coefficients arbitrarily close to rationals, without choosing the schedule after seeing the observer.

## A screen that grows independently of the observer

### One potentially large Fourier term

For periodic F of period L with mean absolute value one, expand F(n)=Σ bⱼ e(jn/L), j=0,…,L−1. Every |bⱼ|≤1. Multiply by e(αn) and a sequence g(n) of modulus one and total variation V along our interval, meaning the sum of consecutive absolute differences. Keep only the frequency j closest to −α modulo one, choosing either at a tie. After division by N, the kept contribution has magnitude at most |bⱼ|. All others together cost

    O((1+V) L log(2L) / N).

Indeed geometric progression sums at frequency x have magnitude ≤1/(2‖x‖), where ‖x‖ is distance to the nearest integer. Summation by parts costs a factor ≤1+V. Apart from the closest, the ordered distances are bounded below by k/(2L), k=1,…,L−1, by spacing.

For rational β and irrational α, expand the fixed periodic quadratic factor into finitely many linear harmonics first, leaving only irrational linear frequencies. Use F=w, L=M, g=1. The Fourier coefficient at j/M in lowest terms with denominator d has magnitude

    ∏_{p|d} 1/(p−1).

Indeed the uniform measure on coprime classes modulo M splits over its distinct prime divisors. On each prime the nontrivial character sums to −1 over nonzero residues. The coefficient is ≤√(2/d) by p−1≥√p for p≥3. For the nearest frequency, d must tend to infinity since M→∞ and the target is irrational. This proves the linear case.

### Irrational quadratic coefficient

Put H=⌊N^(3/2)⌋. Choose coprime a,q with 1≤q≤H and |β−a/q|≤1/(qH). Two of 0,β,…,Hβ modulo one must lie in the same one of H equal subintervals. Subtract and reduce. The chosen q tends to infinity since β is irrational.

For q≥N^(1/4), expand w first. Each of its M harmonics only changes the linear phase. Uniformly in that phase the squared magnitude of the unweighted **sum** is at most

    N + 2 Σ_{h=1}^{N−1} min(N, 1/(2‖2hβ‖)).

Expand the square and use geometric summation for each difference h. The perturbation of 2ha/q is ≤2N/(qH)<1/(4q) eventually. In any block of q differences each residue of 2ha modulo q occurs at most twice. The zero residue costs at most 2N, all others together O(q log(2q)) by the perturbation bound and harmonic summation. Divide the resulting bound by N². This gives

    O(1/q + log(2q)/N + q log(2q)/N²)

for the squared average, hence O(N^(−1/8) √log N) for its magnitude. Even after multiplying by M≤N^(1/16) this goes to zero.

For q<N^(1/4), instead put

    F(n)=w(n)e(an²/q),    L=lcm(M,q)≤N^(5/16),
    g(n)=e((β−a/q)n²).

The residual phase has V=O(N²/(qH))=O(√N) by summing its changes. The preceding spacing estimate leaves only one possibly significant coefficient of F.

In fact every coefficient of F tends to zero. Put G=gcd(M,q). The part of M outside G is coprime to q, so on a full period its factor in the coefficient is a normalized character average of magnitude ≤1. This leaves the average of e((an²+bn)/q) for some integer b over residues modulo q coprime to G. Write ρ_G=∏_{p|G}(1−1/p). By inclusion and exclusion it is a signed sum divided by qρ_G of terms

    Σ_{k mod q/d} e((ad k²+bk)/(q/d)),      d dividing G.

Each sum has squared magnitude at most (q/d)gcd(2ad,q/d)≤2q. To see this expand the square by residue differences h. The sum in k vanishes unless (q/d) divides 2ad h. Use coprimality of a,q. There are two choices per prime of G in the inclusion and exclusion and each corresponding inverse density factor is ≤2. Their product is O(q^(1/4)), since 4≤p^(1/4) for p≥256 and smaller primes contribute at most a fixed constant. This bounds the normalized coefficient by O(q^(−1/4)). Even very slow growth of q suffices.

This proves equality of the limiting prime and screened composite averages for every fixed harmonic. It gives no uniformity in the chosen irrational phase.

## From harmonic averages to histories

Use exactly the noisy observation rules in [305](../305-movies/PLAN.md#the-class-of-measurements), with a fixed instrument and private seed law independent of N and the input count. The supremum of expected report count over all n is finite. Settings may depend on the seed and previous reports. Keep the independent uniform errors of fixed positive width, the continuity requirements on pre-noise processing and the same measurability assumptions. Allow either movie law there, still pictures, or the fixed profiles of [307](../307-forcing/PLAN.md#what-a-camera-can-use) with each observation supported in a bounded time window. This window can depend on the history. No exact derivative or extra count information enters the reports.

For each fixed seed and history every basic integral, as a sequence in n, is uniformly approximable by

    ∫ e(nα+n²β) dμ(α,β)

with μ a finite complex measure. This is immediate by combining phases for the quadratic movie. For fixed finite radius the linear approximation in 305 leaves a sequence tending to zero. For the nonlinear wave use the uniform finite-time expansion of 307, summing its absolutely convergent fast Fourier series. The same reduction works for the two all-time profiles of 310 with its hypotheses. Finite initial corrections use the indicator at k from the integral of e((n−k)α) over a turn. Sums, conjugation and products preserve this class by linearity, reflection and convolution. Continuous functions of finitely many such bounded inputs are uniformly approximable as well by polynomial approximation on a compact box. For angular reports use continuous functions of the unit arrow as in 305.

To prove total variation we need uniform control over final events, including events chosen separately for each range. Proceed as follows.

1. Cap report count at m. The probability of truncation tends uniformly to zero by the expectation bound divided by m. Pad shorter histories with independent dummy reports. These do not change distances when the history includes the seed, since one can strip or regenerate them using the fixed rule. Replace the box errors by continuous densities of compact support, periodic on angular channels, within arbitrarily small L¹ distance h. The path-law error in L¹ is at most mh by telescoping and integrating the later reports first. This includes discontinuous decisions about settings.
2. At fixed seed and fixed report vector all settings are now fixed. The conditional path density as a function of n is the product of these smoothed densities, centered on their ideal readings, relative to seed law and ordinary report volume. Wrapped reports are represented in [0,1). This product has the uniform approximations just proved. For the measure integrals use dominated convergence in the harmonic comparison. Uniform approximation then gives the same limiting average for the path density under either population. In the iterated version both fixed-z limits exist separately, and their difference tends to zero with increasing z.
3. Integrate the absolute difference of these averaged densities. On finite report boxes dominated convergence applies since the densities are bounded by Cᵐ for a common C. Uniformly small tails follow as in 305. The first ideal answer has finite supremum over n for each seed, so a sufficiently large cutoff loses arbitrarily little probability after allowing for the error support. On the retained box of previous reports the reference measure is finite and the prefix density bounded by the corresponding power of C. At each history the next ideal answer has finite measurable supremum over n. The measure where this exceeds a growing cutoff tends to zero. Continue through m.
4. The seed and padded reports determine the stopped history. Processing cannot increase TV. Let the truncation and smoothing allowances tend to zero. This proves the claim for the entire original history. At fixed z each capped, smoothed population density separately converges in L¹ by the same box and tail argument. Thus even discarding the seed gives converging laws in TV. The original distances at fixed z have limits because they are uniformly approximable by these convergent distances.

This argument concerns fixed observers. It does not allow an N-dependent family of schedules, gains or sensors simply because each one has finite cost. Even a single fixed camera can perform very differently on the finite examples below.

## Attempts to defeat the conclusion

Use N=64,1024,4096,8192,32768 and the stated growing rule, whose cutoffs here are 7,10,10,11,12. Use every label in each range. Compute ideal report distributions with the specified errors, without random draws or fitting a classifier. All errors below are independent uniform angular errors measured in turns, including wrapping. The finite predictions below are guesses except where stated analytically. No numerical pilot.

### A fixed setting that wins every finite test

In `distributions.csv` record population sizes and balanced accuracy of the coprime-to-210 rule using the reading n/210 with error ≤1/1000. Also save TV of that full report against ordinary composites and against screened composites. The 210 error intervals are disjoint. Require screened binary accuracy exactly 1/2. On [64,128) the only surviving composite is 121 by inspection. Predict ordinary accuracy above .98 there and above .90 on every tested block. At N=32768 predict TV below .12 for the screened report.

Separately fix the camera n/65536 with error ≤1/262144. Require TV one against screened composites in **every** tested block, giving a perfect balanced classifier. The report intervals for all counts tested are disjoint. The final decision uses the known labels over this finite range. This is a high-precision count measurement. Its setting stays unchanged as N increases past the tests. A different preassigned finite range can use a different fixed camera, which is why a bound uniform over all observers fails.

### A quadratic movie almost locked to an omitted residue

In `controls.csv` use the [305](../305-movies/) movie at the origin. Measure the phase βn² modulo one with error ≤1/32. This uses time −β modulo one in the quadratic movie. Take three settings

    rational   β=1/11
    near       β=1/11 + √2 / 2⁵⁶
    other      β=√2.

For each record TV against screened composites. Also test an adaptive observer. First read n/210 as above. For a recovered residue equal to one modulo three use the given β, otherwise use twice that β. Save TV for this complete pair of reports. Within each residue the first report has the same conditional uniform distribution in both groups. Sum the absolute density differences for the second report within each residue using the **original** population denominators.

* Require all near and rational distances to differ by less than 10⁻⁵. A shift by d in one phase changes TV by at most 16|d|. Even doubling the perturbation and allowing both populations gives 64·65536²·√2 / 2⁵⁶ <10⁻⁵.
* Predict the single rational reading has TV above .10 at N=4096, before screening 11, and below .10 at 8192. For the other irrational setting at N=32768 predict TV below .10 alone and above .10 with the first report. The adaptive pair always contains the first observation, so require its TV to be at least the first report's TV.

Use standard Python. The driver `screen.py` builds classroom labels by crossing off multiples. Obtain TV by sweeping the interval endpoints with integer weights. In `check.py` independently generate the labels and integrate the piecewise constant densities by counting centers in circular windows. Use exact integer or fractional comparisons for residue statistics. For irrational readings use integer square root bounds on √2 to accuracy at least 2⁻⁸⁰. Even on the largest block the induced TV error in a comparison is below 10⁻¹² by the same shift argument. Require absolute agreement on recorded decimals to 10⁻¹⁰. Keep each miss and flag numerical comparisons within 10⁻¹⁰ of a threshold as unresolved unless settled exactly.

The labels and screens serve only to form the observational populations. No individual results are needed. These examples test finite margins and costs. The proof of convergence relies on the full harmonic and history arguments above.
