# 109 · One bit, a waiting time and the Riemann hypothesis

**A mark spreading one step at a time reproduced every first detection time from the cubic memory in [107](../107-strides/).** Each slot needs one bit of changing state. At each tick an external observer asks whether the two rings have the same parity of occupied slots. The timing works because of the gaps between marks.

For this family, the [Riemann hypothesis](https://dlmf.nist.gov/25.10) is equivalent to a bound on how far a weighted sum of these waiting times can stray from a quadratic trend. This equivalence follows from the arithmetic of the possible strides. This study does not prove the bound itself. A finite experiment alone cannot settle it.

## Watch one gap close

Take the two 27-slot rings from [102](../102-windows/). Give each marked slot a fixed source bit of one and all others zero.

    X = {0,1,6,10,12,19}
    Y = {0,6,7,12,16,25}

At tick one only the sources light up. Each following tick, light any slot with a source or a lit predecessor. Start with stride one. A gap of g jumps between successive sources contributes min(t,g) lit slots at tick t. The marks light a longer stretch until it meets the next source.

| Gaps shared by X and Y | Other gaps in X | Other gaps in Y |
| --- | --- | --- |
| 1, 2, 4, 5 | 7, 8 | 6, 9 |

Through tick six both pairs of remaining gaps contribute 2t. At tick seven X contributes 7 + 7 and Y contributes 6 + 7. One front in Y has just reached another source. The resulting difference of one flips the parity. This explains the same seven-slot distinction as the extra marked triple using a far simpler measurement.

## Change the stride and the rule

Stretch each position by d on 27d slots. Let stride m vary from 0 to 27d−1. After visiting a possible source position, the next such visit comes h = d/gcd(m,d) jumps later. On the original 27 slots that advances by b = m/gcd(m,d). When b is a multiple of three, the two inputs have identical word counts along those paths and the observer never sees a difference. Otherwise the three possible pairs of unequal gap lists are in the [plan](PLAN.md). They scale by h and give a parity change after 3h, 4h or 6h jumps, exactly as in 107.

Across **17,172 strides at 29 scales**, 13,572 gave a distinction and the others stayed tied. All first times matched the cubic readings. For the first twelve scales, we also tried every update rule that takes the fixed bit x and one arriving bit v, outputs one bit and starts from zero. Rule numbers use bit 2x+v for the output. This differs from the three-input convention of [104](../104-detectors/).

| Rule | First times on the 1,602 visible strides at those scales | Other 504 strides |
| --- | --- | --- |
| 14, OR | Matched every time | Tied |
| 1, NOR | Matched every time | Tied |
| 13, x OR (NOT v) | Always one tick later | Tied |
| Each of the other 13 rules | No distinction | Tied |

The proof for all d uses the four possible actions of a fixed input on the arriving bit. Each either resets it to a constant or permutes its two values. Only rules with one action of each kind can use the arrangement in the global parity. For those rules the observations reduce to gap counts of the resetting symbol. The unmarked gaps agree between the two rings. For marked gaps the three successful rules read the current parity, the accumulated parity, or the accumulation up to the preceding tick, up to common terms.

## How this can fail

* On 12 slots, masks 359 and 467 have matching gap multisets for **both** symbols. All sixteen rules stayed tied through two laps at stride one and the argument gives a tie forever. The cubic at half retention distinguishes these masks at tick four.
* In the eight-block example with spacing nine from [102](../102-windows/), the parity of the reached slots differs at tick four. The cubic first differs at eight. The two measurements can lead each other.
* With two copies of each input tiled consecutively, all 54 strides stayed tied in parity. Each signal occurs twice. With three copies, 54 of 81 strides succeeded. The cubic gave 36 and 54 visible strides respectively. The **way we combine the local outputs** matters.

Here is one measurement cost. Suppose the local memory is perfect but each individual bit reported for the parity comparison flips independently with probability one in a million. The following are deductions under that model. The analog columns give the smallest absolute normalized cubic gap at the first distinction among all visible strides.

| d | Half retention | Equal weights | Chance of reporting the correct first tick at stride one |
| ---: | ---: | ---: | ---: |
| 1 | 2.78 × 10⁻⁵ | 6.48 × 10⁻⁴ | 99.96% |
| 24 | 6.55 × 10⁻⁷⁶ | 3.04 × 10⁻⁹ | 82.88% |
| 137 | 7.87 × 10⁻⁴¹⁷ | 2.91 × 10⁻¹² | 0.23% |

For a correct first detection all earlier comparisons and the first differing one must be correct. The probability of an even number of errors in a tick is [1+(1−2p)^(54d)]/2 at per-bit error probability p. Raise it to the power 6d+1. The analog minimum comes from stride −1. Equal weights maximize that minimum over 0 < r ≤ 1, yet the normalized gap still shrinks as d⁻⁴. For an integer alternative, keeping the equal-weight accumulator and its cubic sum modulo four preserves the first raw difference of ±6. The independent checker tested that alternative on all 2,106 strides at the first twelve scales.

## A statement entirely in waiting times

For each d, average over all 27d strides. Charge the **number of jumps** before the first different parity, or 6d if none was seen by then. Call the result W(d). This requires the fixed source bits, synchronized updates, a choice of stride, a global comparison, an external clock and arithmetic for the average.

For any positive integer N use only sizes up to N. Weight the observations less as d approaches N. Define

    S(N) = Σ_{d=1}^N W(d) (1−d/N)²
    c = 1/8 + 13 ζ(3)/(48 ζ(2)) ≈ 0.32291497088.

The two constants ζ(2) and ζ(3) are sums of reciprocal squares and cubes. The criterion is

    RH holds if and only if for every ε > 0,
    |S(N) − c N²| = O_ε(N^(1/2+ε)).

This means that for each ε there must be a fixed multiplier bounding the error on that scale for **all sufficiently large N**. No particular finite threshold is implied.

### Why both directions work

1. **Assume RH.** The return-period calculation in [107](../107-strides/PLAN.md) expresses the waits as sums over divisors. Under RH, [Littlewood's estimate for the sum of the Möbius function](https://doi.org/10.1112/blms/bdn119) controls their alternating part. The quadratic weight gives a bounded remainder with a sufficiently small derivative. Partial summation then gives the stated error bound.
2. **Assume the bound.** Between integers the weighted sum has a bounded second derivative. Linear interpolation extends the estimate to real cutoff sizes x. Integrating the error against x^(−s−1) rules out poles of the continued waiting-time series between real parts 1/2 and 1. Those poles are exactly the zeta zeros there. Reflection about the critical line rules out the other half.

The [full proof](PLAN.md) derives the coefficient, checks the derivative and convergence estimates, and supplies the related criterion for counting successful strides one jump before the deadline. The return periods and weighting put known number theory into the measurement. The proof does not infer a new property of the zeros from a wave.

## What the finite tests say

We used direct bit updates on the 29 stretched rings above. For the larger sums we generated **every coefficient through 131,072** from the exact return-period formulas, with a separate reconstruction from divisor identities. The table shows residuals after subtraction of each specified quadratic trend. We did no fitting.

| N | Weighted wait | Plain sum of waits | Weighted full count | Count one jump early | Weighted wait with one tick added |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 137 | 6.00 | 323.66 | −7.87 | −11.71 | 51.16 |
| 4,096 | 16.39 | 5,029.89 | −12.45 | −18.88 | 1,381.22 |
| 59,049 | 27.16 | 89,949.26 | −16.69 | −22.08 | 19,709.66 |
| 131,072 | 32.05 | 287,073.61 | −17.48 | −25.68 | 43,722.22 |

Three controls limit the interpretation.

* The **plain sum** cannot satisfy this small-error criterion at all sizes. Subtracting successive sums would force W(N)/N to converge. That ratio approaches 44/9 along primes and 13/4 along powers of three.
* The **full count** has an error bounded by a constant times 1+log N unconditionally. Counting one jump earlier puts the reciprocal zeta factor back. The similar magnitudes in the table cannot distinguish these different mathematical statements.
* Adding a **single tick** to every wait shifts the residual by (N−1)(2N−1)/(6N), which grows linearly. The tiled cubic control also has a linear term. Changing clocks or measurements can overwhelm the effect under study.

## Reproduce

Run `python run.py 109` to regenerate the results. Run `python -B experiments/109-waits/check.py --details` to verify them and print the noise and precision calculations. The [driver](waits.py) uses simultaneous bit updates and a totient sieve. The [checker](check.py) follows stride cycles, classifies the transition maps and reconstructs the large-scale coefficients without that sieve.

[controls.csv](controls.csv) covers 48,929 rule and stride combinations. A delay of −1 means no distinction through the stated jump limit. [means.csv](means.csv) gives 29 sums, the exact numerator of W(N) over 27N and the residuals. Integer and rational bounds control rounding to twelve places. The larger coefficient calculation and the direct detector sweeps are separate tests.
