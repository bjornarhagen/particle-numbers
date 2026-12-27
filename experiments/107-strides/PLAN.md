# 107 · How long does a change of stride hide a signal?

Stretch the seven-slot example from [102](../102-windows/) and let the memory jump m slots per tick. Measure the time to the first unequal cubic reading. Can a statistic of these delays lead to a precise statement about the Riemann zeta function? Could changing how we read or build the same rings remove that connection?

## Observation rule

For each positive integer d put marks at dX and dY on n = 27d slots, where

    X = {0,1,6,10,12,19}
    Y = {0,6,7,12,16,25}.

Keep every stride m from 0 to n−1, even if it visits only a subset of the ring from one starting point. The m = 0 channel stays in place. At tick t compare the sums

    P_t(r,m) = Σ_{i mod n} (Σ_{a=0}^{t−1} r^a x_{i−ma})³.

Use retention r = 1/2 in the waiting time. Count the number of jumps, so delay w means the first difference was at tick w+1. Use a common deadline of 6d jumps on each ring. Record

* C(d), the number of strides with a distinction by the deadline,
* D(d), the sum of their delays, and
* W(d) = [D(d) + 6d (27d − C(d))]/(27d), the mean wait, charging the entire deadline to unseen cases.

The last quantity describes a procedure that stops on the first difference or at the deadline. C still distinguishes a difference exactly at the deadline from none at all.

## Geometric prediction

Set g = gcd(m,d), h = d/g, b = m/g. A tap can see a mark only where its position is divisible by d. In a window ending at any fixed i, these possible taps occupy at most one residue class of delays modulo h, since d divides m(a−a′) exactly when h divides a−a′. At intervals of h jumps the memory moves through the original 27 slots by b. For a fixed residue class the allowed endpoints i run once through all 27 starting positions of that original sequence.

If 3 divides b, the marks at 0, 6 and 12 never mix with the other three. Those other marks shift together by six, within their own class modulo three. Hence all word counts stay equal at every length. A tap with b = 0 is included. Otherwise, renumber the original slots by u = b⁻¹ modulo 27 so that this becomes a one-slot stride. From the relabelings in [102](../102-windows/controls.csv) the predictions are

| u modulo 9 | First delay w₀ on 27 slots | Difference ΔP at that tick |
| ---: | ---: | --- |
| 1 | 6 | +6r⁸ |
| −1 | 6 | +6r¹⁰ |
| 2 | 4 | −6r⁷ |
| −2 | 4 | −6r⁵ |
| 4 | 3 | +6r⁵ |
| −4 | 3 | +6r⁴ |

In the stretched ring the first delay becomes **hw₀**. At that delay only taps at multiples of h can reach the full span. Each other residue still sees shorter words whose counts agree. Thus the polynomial in the last column has r replaced by r^h, with the coefficient unchanged. Every r > 0 keeps this first difference, including r = 1. This proves the deadline is sufficient. Stride one on the original ordering needs the full 6d, so even a one-jump cut can lose a distinction.

At each divisor h of d, strides with this h correspond to b modulo 27h with gcd(b,h) = 1. Keeping the visible ones also requires 3 not dividing b. Thus the number retained is φ(27h), where φ counts residues coprime to the modulus. They occur equally often in the six unit classes modulo nine, by the surjective reduction of the unit group. The mean of w₀ over these classes is 13/3. Predict

    C(d) = Σ_{h|d} φ(27h)
    D(d) = (13/3) Σ_{h|d} h φ(27h).

As an additional check set d = 3^a q with 3 not dividing q. Then C(d) = 27d − 9q, using φ(27·3^j k) = 18·3^j φ(k) for 3 not dividing k and Σ_{k|q} φ(k) = q. Any prime d above three has the same visible fraction as every other d coprime to three.

## Why the delay and the count give different series

For a sequence A(d) write F_A(s) = Σ_{d≥1} A(d) d^(−s), initially where the sum converges absolutely. The [standard totient series](https://dlmf.nist.gov/27.4#E6) and the one changed Euler factor at three give

    G(s) = Σ_{h≥1} φ(27h) h^(−s) = 18 ζ(s−1) / [(1−3^(−s)) ζ(s)].

Indeed the coefficients at powers of three in φ(27h)/18 are 3^j in place of φ(3^j). The factor at three changes from (1−3^(−s))/(1−3^(1−s)) to 1/(1−3^(1−s)). Summing over divisors multiplies a Dirichlet series by ζ(s). Multiplying each coefficient by h shifts s to s−1. Therefore

    F_C(s) = ζ(s)G(s) = 18 ζ(s−1) / (1−3^(−s))
    F_D(s) = (13/3) ζ(s)G(s−1)
           = 78 ζ(s)ζ(s−2) / [(1−3^(1−s)) ζ(s−1)]
    F_W(s) = 6ζ(s−1) − (2/9) F_C(s) + F_D(s+1)/27
           = ζ(s−1) / (1−3^(−s)) · [2−6·3^(−s) + (26/9) ζ(s+1)/ζ(s)].

These identities follow by absolute convergence for Re s > 2 for C and W, and Re s > 3 for D. The formulas give [meromorphic continuations](https://dlmf.nist.gov/25.2). Use them to make a precise statement **outside** the domain of direct summation.

In 0 < Re s < 1, neither ζ(s−1) nor ζ(s+1) has a zero or pole by the [known zero-free regions](https://dlmf.nist.gov/25.10). The factor 1−3^(−s) does not vanish there. The part independent of 1/ζ(s) is analytic. Thus the poles of F_W in this strip are exactly the nontrivial zeros of ζ with their multiplicities. The [Riemann hypothesis](https://dlmf.nist.gov/25.10) is equivalent to all those poles having real part 1/2. The continuation of F_D has the corresponding poles one unit to the right. F_C has no pole in the open critical strip.

The reciprocal zeta factor comes from counting strides with a prescribed period. Summing the count over all allowed periods cancels it. Weighting by time shifts one series and prevents this cancellation. Changing the common deadline to any Kd with K ≥ 6 adds (K−6)(d−C(d)/27) to W, which cannot alter the poles in this strip. This is an algebraic reformulation. A small finite set of rings can test the delay law but cannot locate or constrain all these poles.

## Attempts to break the interpretation

1. **Change the pair.** Stretch the mirror triangles {0,1,3} and {0,2,3} on the same 27-slot base. All strides divisible by three in the reduced coordinates are again blind. They separate the singleton from the common two marks. For a unit stride compute the three cyclic gaps of u{0,1,3}. All are distinct since no mark is the modular midpoint of the other two and u is invertible. The shortest arc containing the three has width 27 minus the largest gap, call this w₀. It is at most 17. At that width each triangle has one occurrence and the inner offsets j and w₀−j differ. The first polynomial gap after stretching is 6(r^((2w₀−j)h)−r^((w₀+j)h)). At half gain predict the same C and replace 13/3 in D by the positive mean of w₀ over all 18 units. With deadline 18d the same reciprocal zeta factor must survive. At **equal weights** all distinctions must vanish by reflection, leaving only the deadline.
2. **Change the embedding.** Tile d consecutive copies of the original X and Y instead of inserting zeros. Then every reading repeats the base calculation d times at stride m modulo 27. Predict C = 18d and D = 78d. At the same 6d deadline W = 2d + 26/9. Its Dirichlet series has no reciprocal zeta factor.
3. **Shorten the deadline.** On the main stretched inputs stop at 6d−1. Predict exactly φ(27d)/3 fewer visible strides. They all have h = d and w₀ = 6.

## Frozen checks

* Test every stride at d = 1 through 24, 27, 37, 54, 81 and 137 for the stretched pair. Use the first twelve scales for both geometric controls. This includes powers of three and primes without preselecting the strides that succeed.
* In `delays.csv` group by geometry, d, first delay and the signed coefficients of the first unequal cubic polynomial at half-gain detection. Use delay zero and an empty coefficient list for unseen cases. These inputs have matched mark counts. In `controls.csv` give the number of strides, the deadline, C, D, the unreduced numerator and denominator of W, and counts for the one-jump cut and equal weights. Require exact agreement with the predicted distribution, including failures.
* The [driver](strides.py) will walk the permutation of slots, count ordered triples and apply the endpoint identity of [102](../102-windows/PLAN.md). Each permutation cycle repeats, so compare one full cycle, or the base period in the tiled control. The [checker](check.py) will independently evolve the cubic signal at half gain and equal weights, and check the predicted coefficients and totals. Use exact integers throughout these comparisons.
* Check Dirichlet coefficient identities through d = 24. In `series.csv` compare the partial sums for C, D and W through d = 24 against the predicted formulas at s = 4, 5, 6, 7. Use rational bounds for ζ(k) by summing through 4096 then bounding its tail by integrals. For A(d) ≤ B d^a the omitted tail beyond N is at most B N^(a+1−s)/(s−a−1). Use (B,a) = (27,1), (162,2), (6,1) respectively. Require the entire formula interval to exceed the partial sum and lie below the partial sum plus the tail bound. These numerical comparisons stay in the domain of absolute convergence.

The 27-slot unit-stride relabelings are prior data. The scale and stride predictions, control geometries and test ranges above precede the new runs.
