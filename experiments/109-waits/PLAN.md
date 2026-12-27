# 109 · Can a one-bit observer measure the waiting times?

In [107](../107-strides/PLAN.md), a change of stride moved the first unequal cubic reading of two rings. Its mean waiting time W(d) gave a Dirichlet series with poles at the nontrivial zeros of the Riemann zeta function. Here we ask two more concrete questions.

1. Can a local observer with a **single bit of changing state per slot** reproduce all those first detection times?
2. Is there an equivalent statement of the Riemann hypothesis involving **finite sums of measured waits at integer sizes**, without putting an analytically continued function in the measurement?

Both proposed answers are yes under the specified idealizations. The arguments below precede the new tests. They build on the relabelings of 102, the delay formulas of 107 and an inspection of the gap multisets at three base strides. No numerical experiment here can resolve the hypothesis.

## One bit moving around a ring

Use the same two stretched inputs as 107. On 27d slots mark d times the positions

    X = {0,1,6,10,12,19}
    Y = {0,6,7,12,16,25}.

At each stride m = 0,…,27d−1 start all v at zero. Keep each input bit x fixed. Update all slots together and compare the parity of the two populations at each tick t starting at one.

    v_i(t) = x_i OR v_{i−m}(t−1)

Stop at the first unequal parity and charge the delay t−1 in jumps. Stop after 6d jumps even if no difference appears and charge 6d then. The clock, the fixed input, the choice of stride, the parity comparison across the whole ring, and the final average over strides are external. This is a test of a particular instrument.

The OR state records whether a mark has reached i. In a stride cycle containing marks, let the positive gaps between successive marks, in jumps, be G. The number reached after tick t is Σ_{g∈G} min(t,g). A cycle without marks contributes zero. This follows by splitting at each mark, including the mark itself and stopping just before the next.

Write h = d/gcd(m,d) and b = m/gcd(m,d). If 3 divides b all word histograms agree by [107](../107-strides/PLAN.md). Otherwise all marks are in one cycle of length 27h. On that cycle the positions of the six marks are h times the residues of uX or uY modulo 27, with ub ≡ 1 modulo 27. The common multiplier h here applies **after** reducing modulo 27. It follows by solving mℓ ≡ di modulo 27d for the jump index ℓ. Here are the gaps left over after cancelling the common ones and dividing by h.

| u modulo 9 | X | Y | First delay | Difference of reached populations |
| --- | --- | --- | ---: | ---: |
| ±1 | 7, 8 | 6, 9 | 6h | +1 |
| ±2 | 4, 8 | 5, 7 | 4h | −1 |
| ±4 | 4, 8 | 3, 9 | 3h | +1 |

Each first difference is odd. This gives exactly 107's times at every stride.

## All sixteen Boolean updates

Let f(x,v) be any rule with output given by bit 2x+v of its number. Keep the same initial state and external parity measurement. For fixed x the map of v is a permutation or a constant. If both maps are permutations, each update adds a function of x modulo two. The aggregate parity then depends only on the mark count and time. If both are constant there is no memory.

In the remaining cases let z be the symbol that resets the state to a constant c. The other symbol adds a modulo two. Let A_j be the indicator of seeing z among the j most recent inputs on the path to a slot. With ⊕ denoting addition modulo two, the state at t is

    c A_t ⊕ a [(1⊕A₁) ⊕ … ⊕ (1⊕A_t)].

The bracket counts the consecutive non-reset inputs since the last reset, or t if there was none. Taking the global parity difference between rings cancels the constants. For z = 0 the histogram of gaps between zeros agrees. Indeed in the visible cases at h = 1 each pattern has one run of two marks and four isolated marks. At larger h all six are isolated. All other cycles are empty of marks. Thus only a reset at z = 1 can give different parity.

Predict that rules **14 (OR)** and **1 (NOR)** reproduce 107's exact detection times. Rule **13** takes one extra tick on every visible stride because for c = a = 1 the term at t cancels. The other thirteen rules always tie. Extend the test horizon by one jump to capture rule 13.

### Controls on the observer

* Tile d copies of X and Y in place of stretching. Parity cancels for even d. For odd d it gives the base times at stride m modulo 27. The cubic readings still differ for 18d strides for both parities of d.
* At stride one take the nonmirror pair of 12-slot masks 359 and 467 from [102](../102-windows/witnesses.csv). Both marked and unmarked gap histograms agree. Predict every rule stays tied even though the half-gain cubic first differed at tick four. In the opposite direction use the eight-block parity example of 102 with B = 9. OR should detect at tick four due to one extra gap of length three in Y, while the cubic waits until tick eight.
* Compare the difficulty of an analog measurement. At retention 0 < r ≤ 1 the smallest absolute first gap of the **normalized** cubic over visible strides is 6r^(10d)/[27d(1+…+r^(6d))³]. Stride −1 attains both the greatest exponent and longest window. The arithmetic–geometric mean inequality gives 1+…+r^(6d) ≥ (6d+1)r^(3d), so r = 1 maximizes the worst gap. This still decays like 1/(972d⁴). At r = 1/2 it decays exponentially. With equal weights, the unnormalized integer difference at first detection is always ±6. Reducing the updates and the cubic sum modulo four also suffices. Modulo two and three the cube equals the input residue and only the common mark count survives.
* As a separate sensitivity calculation let each individual bit sent to the parity comparison flip independently with probability p. Assume the local memories remain exact. The chance of a correct comparison in one tick is q = [1+(1−2p)^(54d)]/2 because the 54d read errors must have even parity. For stride one the probability of reporting the correct first tick is q^(6d+1), counting tick one. This tests the cost of requiring every earlier comparison to be correct. Report p = 10⁻⁶ for d = 1, 24, 137. These are illustrative assumptions.

## An asymptotic statement in measured units

Let W(d) be the mean capped wait over all 27d strides as above. Use the quadratic weight K(u) = max(1−u,0)² for u ≥ 0. Define

    S(N) = Σ_{d=1}^N W(d) K(d/N)
    c = 1/8 + 13 ζ(3)/(48 ζ(2)).

Both zeta constants are ordinary convergent sums of positive terms. The proposed equivalence is

    RH   ⇔   for every ε > 0, S(N) = c N² + O_ε(N^(1/2+ε))
             as positive integer N tends to infinity.

The comparison concerns the order of the error with a constant that may depend on ε. It gives no finite pass threshold. We use the classical [bound on sums of the Möbius function under RH](https://doi.org/10.1112/blms/bdn119), equation (1) of Maier and Montgomery. Related work on smoothing totient sums includes [Das, Lang, Wan and Xu](https://arxiv.org/abs/2207.07722), with different weights and questions. We do not assume simple zeros or any estimate on their derivatives.

### From RH to the wait

Extend S to real x ≥ 1 with the same weight. Let * denote Dirichlet convolution, (f*g)(n) = Σ_{k|n} f(k)g(n/k). Put I(n) = n and let μ be the Möbius function. The [identities of 107](../107-strides/PLAN.md) and the [series for μ](https://dlmf.nist.gov/27.4#E5) give

    W = I*a + (26/9) I*b*μ
    a(1) = 2,    a(3^j) = −4 for j ≥ 1,    a(n) = 0 otherwise
    b(n) = Σ_{3^j m=n, j≥0} 1/m.

These equalities only require multiplication of absolutely convergent series. The sum of I under the chosen quadratic weight has an elementary expansion

    B(x) = Σ_{n≥1} n K(n/x) = x²/12 + R(x).

For 0 < x < 1, R(x) = −x²/12. For x ≥ 1, write v = x−floor(x). Summing the first three powers of n gives

    R(x) = −1/12 − v(v−1/2)(v−1)/(3x) + v²(1−v)²/(4x²).

Thus R is bounded and R′(x) = O(1/x) above one. The derivative through each integer is continuous since the added weight has a double zero.

The main term of each convolution comes from replacing B(x/k) by x²/(12k²). The coefficient is the value at s = 2 of the factor multiplying ζ(s−1) in 107's F_W, divided by twelve, which is c. The remainder from a is O(1+log x) by summing separately up to 3^j ≤ x and in the geometric tail.

Fix 0 < ε < 1/2 and θ = 1/2+ε. Under RH, M(t) = Σ_{k≤t} μ(k) = O_ε(t^θ). Partial summation gives

    Σ_{k≥1} μ(k) R(y/k) = ∫₁^∞ M(t) R′(y/t) y dt/t² = O_ε(y^θ).

For y ≥ 1 the integrand is O_ε(t^(θ−1)) up to y and O_ε(y² t^(θ−3)) thereafter. For 0 < y < 1 the latter bound over the whole range gives O_ε(y²). The endpoint at infinity vanishes. All sums with R are absolutely convergent for fixed y by the quadratic small-argument tail. Finally Σ b(k)/k^θ = ζ(1+θ)/(1−3^(−θ)) is finite. Applying the estimate at y = x/k and summing against b(k) proves the bound. Larger ε follow too.

### From the wait to RH

If the bound holds for integer N, it holds for real x. Between consecutive integers the second derivative of S is uniformly bounded, since W(d) ≤ 6d and each weight contributes at most 4d/x³ + 6d²/x⁴ to the absolute second derivative. Linear interpolation therefore adds at most a constant error, including for the quadratic trend.

For Re s > 2 integrate the weight for each d to obtain

    ∫₁^∞ S(x) x^(−s−1) dx = 2 F_W(s) / [s(s+1)(s+2)].

Subtracting c/(s−2) corresponds to integrating S(x)−cx². The assumed bound for every ε makes that integral analytic on Re s > 1/2 by uniform convergence on compact subsets. It excludes any pole of F_W in 1/2 < Re s < 1. By 107 those poles are precisely the zeta zeros there. Symmetry about the [critical line](https://dlmf.nist.gov/25.10) excludes zeros in the other half too.

## Where this claim breaks

* **No taper.** The ordinary prefix sum cannot have a quadratic main term with an O(N^(1/2+ε)) remainder for all ε. Subtracting consecutive sums would force W(N)/N to converge. It tends to 44/9 on primes above three and to 13/4 along powers of three by the divisor formulas of 107.
* **Full count.** With C(d) the count visible at 6d jumps, its weighted sum is 18 Σ_{j≥0} B(N/3^j). Its trend is 27N²/16 with O(1+log N) error unconditionally. At N = 3^a the error is exactly −3a/2−27/16.
* **One jump early.** The count at 6d−1 is C(d)−φ(27d)/3. Its trend coefficient becomes 27/16−9/(16ζ(2)). Its residual obeys the same RH equivalence. The subtracted sequence has series 6ζ(s−1)/[(1−3^(−s))ζ(s)]. Repeat the proof with b supported on powers of three and equal to one there. This is a change in the **count**, separate from changing the waiting-time ceiling.
* **One tick of bias.** Reporting W(d)+1 instead adds (N−1)(2N−1)/(6N) to S(N), of linear order. The cubic wait on tiled rings is 2d+26/9 and has weighted sum N²/6−1/6 + (26/9)(N−1)(2N−1)/(6N). Both tests illustrate how a linear term can mask smaller effects.

## Frozen tests

* In `controls.csv` record first **delays** by geometry, scale, rule and stride count, with the sum of the stride indices and −1 for no detection in the test. Use all 16 rules for all strides at d = 1 through 12, and OR for every remaining stretched scale of 107 through d = 137. Test through 6d+1 jumps. Also run OR on tiled scales 2 and 3 through 6d+1 jumps and all rules on the two counterexamples at stride one through two laps. Compare with the predicted first delays and the saved counts and waits of 107. A wrong onset in any claimed case rejects its prediction. Check the arithmetic consequences for the alternative readouts separately.
* In `means.csv` give W(N) by its numerator over 27N and the residuals above for N = 2^j through 2^17, 3^j through 3^10 and 137. Use 6cN² as the ordinary prefix reference. Compute all scales up to 2^17 from the exact divisor formulas rather than simulating every ring. Keep the largest size explicit. Use integer or rational enclosures for residuals and round only for output. Trends use the stated constants without fitting any measured waits. No empirical slope or finite numerical threshold will be scored as a test of RH.
* Independently check the geometry and rules, the delay sequence against 107, and the larger coefficients by a second arithmetic method. Bound ζ(2) and ζ(3) with rational arithmetic. One convenient bound uses the alternating sum η(k) = (1−2^(1−k))ζ(k). If Y is the product of k independent uniform variables on [0,1], then E[Y^n] = (n+1)^(−k) and η(k) = E[1/(1+Y)]. Expand 1/(1+Y) around 1 as Σ_{j≥0}(1−Y)^j/2^(j+1). After J terms the error is at most 2^(−J). This gives rapidly converging positive bounds without using any zeta zeros.
