# 114 · Can randomly losing marks reveal a distinction?

For [104's general family](../104-detectors/PLAN.md), the population difference after p steps of rule 90 is zero. Try randomly erasing some marks **before** propagation. We predict a positive population difference in expectation, with an especially simple value of 1/2 at half retention. Compare against other error mechanisms, shared randomness and deterministic readouts of the original inputs. A new distinction in a particular statistic need not mean any information was created.

Use odd p = 3, 5, 7, 9, 11, 13, 15, 17, 31, 33, 63, 65, 127, 129, 137, with q = ℓ = 3 in 104. Let r=(p−1)/2, n=9p and M=9r+3, the common mark count. Keep the same uncorrupted masks throughout. All predictions below precede the new measurements.

## How the detector enters

We sum one local output per cyclic window of length 2p+1, and use X minus Y. The eight exceptional words of 104 have two independent endpoint bits. The interior has a fixed set of r marks at odd offsets 1,3,…,p−2. A third switch changes the 2r interior even offsets together. The remaining r+1 interior positions stay empty. The gap is the joint effect of both endpoints with that switch on, minus the joint effect with it off.

Rule 90 outputs the exclusive OR of the left and right neighbors. At update p the output is the parity of the initial bits at the active offsets 2i where C(p,i) is odd. This follows by counting paths modulo two. There are 2^b active taps where b is the number of ones in binary p, by expanding (1+x)^p modulo two. Define e = 2^b − 2. The e active interior taps are all even offsets, so they omit the fixed marks. For odd p ≥ 3, e is positive and even. With no noise the toggled group contributes even parity and hence no change. The ordinary OR of just the active taps gives a gap of +1. The OR of **all** the taps ties because there is always a fixed mark on the exceptional words.

## Which noise helps?

Independently replace each initial site by one with probability f on an empty site and t on a marked site. This happens once before the dynamics. Let λ=t−f. Compare five measurements, using the same local rule at every start.

| Measurement | Predicted population or sum gap in expectation |
|---|---|
| Rule 90 after p updates | 2λ²[(1−2f)^e−(1−2t)^e] |
| OR of rule 90's active inputs | λ²[(1−f)^e−(1−t)^e] |
| OR of all 2p+1 inputs | λ²(1−t)^r(1−f)^(r+1)[(1−f)^(2r)−(1−t)^(2r)] |
| Square of the mark count of the full window | 0 |
| Cube of that count | 12r λ³ |

To derive the first row, the probability of odd parity equals one half of one minus the product of (1−2u) over the taps, where u is each tap's probability of one. The difference of endpoint factors is −2λ at either end. Take the two endpoint differences, then the difference of the two interior products. For OR the probability of zero is the product of (1−u). For the powers, terms using fewer than three switches cancel. Only an ordered triple using both endpoints and a toggled position survives. There are 6·2r such triples, each supplying λ³.

Under independent symmetric flips, t=1−f. This leaves rule 90 tied since e is even. The full OR can now distinguish the patterns **in expectation**. Under erasure, f=0 and t is the probability of retaining a mark. The rule 90 gap becomes

    D(t) = 2 t² [1−(1−2t)^e].

It vanishes at either extreme of retention and equals 1/2 at t=1/2. There is a direct explanation. If any active tap was marked, at least one independent fair bit enters the final exclusive OR, making the result fair. Otherwise the result is zero. Averaging exactly reproduces **half the active-tap OR**. This better deterministic measurement was available from the original input all along.

The gap is increasing up to t=1/2. Above it, put y=2t−1. The derivative changes sign exactly once because

    2 = e y^(e−1) + (e+2)y^e

has a unique solution in (0,1). This gives the maximum **mean gap**, without accounting for variance. In particular every p one above a power of two has e=2 and its maximum is at t=3/4. The peak depends on the binary digit count, with no special case for primes.

### Other ways of losing a bit

* **Fixed count.** Keep exactly T=floor(M/2) of the M marks, uniformly and independently for the two rings. This fixes the number of surviving marks on each. We predict a strictly positive mean gap for rule 90. Define g(l) as the expected parity sign (−1 to the power of the number kept) among l specified marks in a uniform sample of T−2 from M−2. The two-endpoint interaction requires both endpoints to be retained. Conditional on this the other marked positions are sampled from the remaining M−2. The gap is therefore 2T(T−1)[1−g(e)]/[M(M−1)]. An odd count of one among e has positive probability since there are enough other marks to fill T−3 places. Check by averaging over the individual windows without this reduction.
* **One common flip of every input bit** with probability 1/4, or **one common erasure of all marks** with probability 1/2. The rule 90 gap remains zero in every realization. The two inputs must receive the same change here. Complementing all bits leaves the even-sized parity unchanged.
* **Output errors only.** Flip each displayed output bit independently with probability 1/4, preserving the clean inputs and all internal updates. The expected population gap is 1−2/4 times the original, still zero for rule 90. This differs from applying errors once at the input to a nonlinear detector. The [109 comparison error](../109-waits/PLAN.md) uses parity of a whole population and scores first detection across time. Here we score a signed difference of populations at a single update.
* **Frozen noise.** Repeating a read of one damaged input without redrawing the erasures leaves the same number every time. Compare with genuinely independent repeats. No averaging over starts alone is assumed to give the ensemble expectation.

For every independent or fixed-count input channel above, the mean difference before first reach is zero because all shorter word counts agree and the mark totals are fixed. Individual noisy realizations can give spurious earlier differences.

## What repeated measurements cost

Use independent fair thinning of the marks at the start of a trial. For each ring collect the sets A of original marks that occur among the active inputs at each start. For nonempty A let c(A) count its occurrences. The signed parity of the surviving marks in A is equally likely to be ±1. The product of signs for two different sets has expectation zero, since a fair bit in the symmetric difference appears once. The population variance for that ring is therefore Σ_A c(A)²/4 over nonempty sets. For independent input noise on X and Y, **add** their variances.

Next use one random mask on physical sites, shared by X and by a rotation of Y through s slots. The two expected populations are unchanged. Since the same bits are used for shared positions, the variance of the difference becomes

    V_s = Σ_A [c_X(A) − c_{Y+s}(A)]²/4.

This can depend on the relative orientation. Check every rotation, including zero and the rotation by −p that aligns the two periodic backgrounds. All common-mask variances must be no larger than the independent variance, since the subtracted cross term is nonnegative. The multiplicity of any nonempty set is at most e+2, as each particular mark belongs to just e+2 windows of active taps. Thus the independent variance is at most n(e+2)/2.

If N trials redraw the noise independently, the sample mean of the difference has mean 1/2 and variance V/N. The probability of a nonpositive sample mean is at most V/(V+N/4) by the one-sided variance inequality. It follows by applying the second moment bound after shifting the centered variable by an optimized constant. A sufficient count for at most 5% failure is ceil(76V). This bound is conservative. With frozen noise the variance stays V.

As a separate control let the observer access the individually erased input bits with positions registered across trials. A single mark is missed in N draws with probability 2^(−N). The probability that taking a sitewise OR restores **both** masks is (1−2^(−N))^(2M) for independent rings. Compute the smallest N reaching 95%. This observer has more information than an observer seeing two populations. A common unknown rotation, if fixed, is harmless for recovering a ring up to rotation. A new unknown rotation on each draw would require another analysis.

## Frozen checks

1. In `channels.csv` compare all five means on actual windows with the predictions for clean inputs, independent flips of probability 1/4 and independent retention t=1/4, 1/2, 3/4, 7/8 and 15/16. Also include the fixed-count and other one-bit controls for rule 90. Use exact rational arithmetic.
2. In `variance.csv` retain the independent and every common-mask variance in quarter units, together with the sufficient repeat count. Compute an independent check of the alignment dependence. No alignment will be chosen by fitting new held-out measurements.
3. In `controls.csv` record the optimal retention and peak, the aligned and extreme shared-mask results, and the bitwise recovery counts. Check the stationary equation independently. At p=3 enumerate every thinning of each 12-mark mask. Compare the exact independent sign probabilities and moments with a direct update simulation. Also enumerate the shared mask on the union of marks at rotation zero. Check the decay of variance for a two-trial mean versus repeating one frozen draw. Use these small cases to illustrate the difference between a positive mean and a reliable sign.

Keep every failed identity visible. This study compares exact expectations, variances and error bounds for the specified measurements. A larger expected gap is insufficient on its own to establish a better inference method.
