# 113 · Which ring measurements inherit the same zeta factor?

The [waiting time of 107](../107-strides/) survived a change from cubic memory to [one-bit propagation in 109](../109-waits/). The question here is how much of that result comes from the input, how much from the observer and how much from changing the spacing and trying every stride.

The formulas, counterexamples and tests below precede the new runs. We inspected the twelve-slot example at its original size and chose the sixteen-slot example by its structure. During review an independent pilot checked its base strides through 129 ticks. The larger scales, detailed distributions after stretching and gain exceptions beyond the original eighteen-slot witness are new tests.

## First delay after inserting empty slots

Fix two strings of length n on a circle. Their mark counts agree. Choose a function f of a nonnegative integer, with values that can be added and subtracted in a commutative group. For a fixed stride u modulo n and t successive taps, read

    R_u(t) = Σ_i f(Σ_{j=0}^{t−1} x_{i−ju}).

Compare X and Y by their difference Δ_u(t). Set Δ_u(0) = 0. This covers a sum of cubes at equal weights, threshold counts, OR with parity and even the complete histogram of the number of marks. A dependence on the order of the bits or on t itself needs a separate argument.

Let a_u = 1 if a difference ever appears and zero otherwise. Set w_u to the first delay in **jumps** (tick minus one), and to zero if invisible. A visible delay is positive by the equal mark counts. Choose an integer K ≥ 1 at least as large as every w_u. Existence follows since there are only n strides. There is no universal deadline of one lap for arbitrary f. Below we justify a specific K in each test.

Stretch by d, keeping the original marks at multiples of d and setting all other positions to zero. At stride m modulo nd define

    g = gcd(m,d),    h = d/g,    b = m/g,    u = b modulo n.

**Claim.** If t = kh+r with 0 ≤ r < h, then

    Δ_{d,m}(t) = r Δ_u(k+1) + (h−r) Δ_u(k).

Indeed the jth tap can meet a mark only at endpoints i congruent to mj modulo d. For j = 0,…,h−1 these are h distinct classes. The other classes contribute only f(0) and cancel. Within each eligible class the taps are h apart and therefore step by b on the original ring. The n endpoints in a class give all n starting points once each. There are r classes with k+1 taps and h−r with k taps.

It follows that the new first delay is **h w_u** for a visible u. At the first unequal tick h w_u+1 exactly one copy of the first difference survives. For h = 1 this is immediate. For h > 1 the remaining h−1 classes still agree. In particular this works for parity even when h is even. A blind u stays blind.

## Why a coprime set of scales suffices

Count visible strides C(d), sum their delays D(d), and give every other stride the full waiting deadline Kd. The mean is

    W(d) = Kd − (K/n) C(d) + D(d)/(nd).

Write A = Σ_u a_u and B = Σ_u w_u. Initially restrict to d coprime to n, while **retaining every stride** on each such ring. For h dividing d, the strides giving u correspond to b modulo nh with b ≡ u modulo n and gcd(b,h) = 1. By the Chinese remainder theorem there are φ(h) choices for every u. Hence

    C(d) = A d,    D(d) = B Σ_{h|d} h φ(h).

The totient identity Σ_{h|d} φ(h) = d counts residues by period. In particular the survivor fraction alone is constant. If B > 0 all such observers give the same variable part of the mean, up to the factor B/n. No matching of individual delays between two different observers is required.

Put P_n(s) = ∏_{p|n} (1−p^(−s)), with one factor per prime divisor, and Z_n(s) = ζ(s)P_n(s). The [Euler product and totient series](https://dlmf.nist.gov/27.4#E6) restricted to integers coprime to n give, for Re s > 2,

    Σ_{gcd(d,n)=1} W(d)d^(−s)
      = K(1−A/n) Z_n(s−1) + (B/n) Z_n(s+1) Z_n(s−1)/Z_n(s).

The local factors of Z_n vanish only at real part zero. In 0 < Re s < 1 neither shifted Z_n has a zero or a pole, by the [known zero-free regions](https://dlmf.nist.gov/25.10). Thus for B > 0 the continuation has precisely the nontrivial zeta zeros as poles, with the same orders. For B = 0 there is only the deadline.

### Equivalent statement using ordinary sums

For B > 0, RH is equivalent to

    Σ_{d≤N, gcd(d,n)=1} W(d)(1−d/N)² = c N² + O_ε(N^(1/2+ε))
    c = P_n(1)/12 · [ K(1−A/n) + (B/n) Z_n(3)/Z_n(2) ]

for every ε > 0 through all positive integer N. Here is the extension of the [proof in 109](../109-waits/PLAN.md).

The restricted elementary sum of d times the weight is Σ_{k|n} μ(k) k J(x/k), where J(x) = Σ_{j≤x} j(1−j/x)² and μ is the Möbius function. This is inclusion-exclusion on gcd(d,n) = 1. Its quadratic coefficient is P_n(1)/12. The finite combination has the same remainder and derivative bounds as J, allowing constants depending on n. For the restricted Möbius sum use

    1/Z_n(s) = [1/ζ(s)] ∏_{p|n} (1−p^(−s))^(−1).

The series for the finite product converges absolutely for Re s > 0. Thus under RH the [Möbius partial sum estimate](https://doi.org/10.1112/blms/bdn119) from 109 remains valid after restricting to coprime indices, by convolution and the triangle inequality. The factor Z_n(s+1) also converges absolutely there. Apply the same partial summation. For the converse, setting the omitted coefficients to zero keeps the second derivative bound between integers, and the same Mellin integral excludes poles to the right of the critical line inside the strip.

## Including all scales

For h sharing factors with n the number of choices of b in the class u is

    L_u(h) = h ∏_{p|h, p∤n} (1−1/p)    if gcd(h,n,u) = 1,
             0                           otherwise.

Primes common to h and n either exclude the entire class or allow it. Every other prime dividing h removes its usual fraction by the Chinese remainder theorem. These counts give C(d) and D(d) by summing L_u(h)a_u and h L_u(h)w_u over h dividing d and all u.

For weights v_u define the finite sum

    H_v(s) = Σ_u v_u ∏_{p|gcd(n,u)} (1−p^(1−s)).

Changing the Euler factors of the ordinary totient series gives

    Σ_{h≥1} L_u(h)h^(−s)
        = ζ(s−1) ∏_{p|gcd(n,u)} (1−p^(1−s)) / [ζ(s) P_n(s)].

Indeed for p dividing n, the local coefficients of positive powers p^j are all zero when p divides u and are p^j otherwise. The other Euler factors stay unchanged. So over all scales the series of the mean wait is

    K ζ(s−1) − K ζ(s−1) H_a(s)/[n P_n(s)]
      + ζ(s+1)ζ(s−1) H_w(s)/[n ζ(s) P_n(s)].

At a zeta zero of order k in the open strip, suppose H_w has order j, with j = 0 if nonzero there. For k > j a pole of order k−j survives. For k ≤ j the pole disappears. This assumes H_w is not identically zero. If all visible u have the same set of prime divisors in common with n, H_w is B times one product and cannot vanish in that strip. The twelve-slot example below has this property even though no visible stride is a unit. The quadratic-weight argument also works on all scales when H_w is zero-free in the strip, with the quadratic coefficient given by the residue at two divided by twelve. The extra finite sums and 1/P_n(s) converge absolutely on every half-plane Re s ≥ δ > 0.

## Controls and limits

### Reverse two operations on the same pair

Use the twelve-slot masks 359 and 467 from [109](../109-waits/), low bit first. Read the global parity of the OR states. The seed and its complement both have differences at precisely u = 2, 4, 8, 10, each after two jumps. At u = 1 every one-bit rule in 109 stayed tied. Here use K = 2. Neither comparison below changes the equality of the pair counts within each pair.

* **Complement then stretch.** The theorem predicts H_w(s) = 8(1−2^(1−s)), which has no zeros in the open strip. Predict C and D as above, identical to stretching the original marks. Only odd h can contribute.
* **Stretch then complement.** The inserted blanks are now active sources. For strides not divisible by d two successive sites cannot both be original marks. Thus every slot lights by the second tick. At tick one the populations agree. For m divisible by d the four original successful strides remain. Predict C = 4, D = 8 and W(d) = 2d−2/3+2/(3d) at **every** d. Its series is a sum of three shifted zeta functions with no pole inside the strip, also after restricting to scales coprime to twelve. A change of padding therefore matters.

### A finite factor with a zero inside the strip

On sixteen slots mark X at 0, 2, 6, 7, 8 and Y at 0, 2, 4, 7, 10. Use ordinary integer sums and K = 18. Compare f(k) = k² with f(k) = k² + 1_{k≥11}.

On the even slots the reduced positions are {0,1,3,4} and {0,1,2,5} modulo eight. All pair counts there agree. Both have a lone odd mark at seven on the original ring. Thus all even strides give equal sums of squares. The odd stride pair-count differences are +2 at separations ±1 and −2 at ±3, zero otherwise. The first difference of sums of squares is at the first unequal lag. Predict delays 1, 1, 3, 5 respectively at ±1, ±3, ±5, ±7. The new threshold term cannot yet contribute.

For strides 2, 6, 10 and 14, two complete cycles of eight taps give eight marks at each even start. No count reaches eleven before the following three taps. Only Y has a marked triple consecutive along each of these cycles. Predict a first difference at delay **18**. At multiples of four the even marks split into the same two pairs, one opposite and one adjacent on the four-site cycles, up to rotation and interchange of cycles. These strides stay blind for both detectors.

This makes H_w = 20 for the square and H_w(s) = 92−72·2^(1−s) for the threshold modification. The latter vanishes at the real number log₂(36/23) strictly between 1/2 and 1. This disproves universal nonvanishing of the multiplier. **It gives no cancellation of a known zeta zero.** In particular it does not disprove the all-scale RH equivalence for this example.

### A fixed retention can produce exceptions

For the paired eighteen-slot masks 28217 and 28231 from [102](../102-windows/witnesses.csv), compare a directed cube with the inverse golden ratio r = (√5−1)/2 and a full history of cubic polynomials. Weight tap j by r^j before cubing. The same residue decomposition evaluates each original history at **r^h**, with an extra common multiplier r^(3a) for the class starting at tap a. The first surviving class at detection starts at a = 0. Therefore the delay is h times the base delay at r^h.

For inputs matched in all pair counts, the first unequal polynomial of a given stride is 6 times an integer polynomial with each coefficient bounded in absolute value by n after removing the 6. This follows from [102's endpoint formula](../102-windows/PLAN.md). At a positive gain below 1/(n+1) its first nonzero term dominates all later terms by the geometric series bound. Strides tied through the whole base history stay tied through later laps by the argument of 102, applied to cyclic stride taps. Thus for any fixed retention strictly between zero and one only finitely many h can alter the full-polynomial verdict. Use K = 18 here. At h ≥ 7 we have r^h < 1/19. At u = 1 and h = 1 the known golden cancellation hides the pair forever. For the same u and **every h ≥ 2** predict delay 7h from the first polynomial 6r⁸(r²+r−1)(r³−1) evaluated at r^h.

Finite exceptional h change C and D by sums of constants times 1_{h divides d}. The series of W therefore changes by finite Dirichlet polynomials multiplying ζ(s) or ζ(s+1). These have no poles in the open strip. The restricted version uses Z_n instead and drops exceptional h not coprime to n. This pole statement alone does not remove possible linear or logarithmic corrections in the weighted finite sums.

### Blind input

Use {0,1,3} and {0,2,3} on 27 slots, equal weights and f(k) = k³. Reversal preserves every count of marks in a window, so predict no distinctions at any stride. Use K = 18 for comparison with [107](../107-strides/).

## Frozen tests

* At every d = 1 through 12, 15, 16 and 17, test every stride of the original, complemented-first and complemented-last twelve-slot cases, the square and threshold cases, and the blind mirror case. For the eighteen-slot gain test use every stride at d = 1 through 9 and 12. All inputs and gains above are fixed. Keep detection exactly at the deadline distinct from no detection.
* In `delays.csv` group the first delays by case and scale. Record −1 for a blind stride. Verify every individual onset, not just the totals. In `coefficients.csv` record C, D and W with integer numerator and denominator, and the corresponding prediction from the base-scale detector. For the golden test also give the polynomial-history prediction and retain every gain-induced change. Compare separately on scales coprime to n.
* Use direct dynamics on stretched rings in the driver. Check the first times by a separate calculation on the base rings and verify the counts by the divisor formulas. For the inverse golden ratio use integer arithmetic in the basis 1,r. Compare the polynomial and fixed-gain onsets for all base strides at h up to six, accounting for classes with no admissible stride. The test at the real zero of the finite factor uses an exact identity. There is no numerical search for zeta zeros.
