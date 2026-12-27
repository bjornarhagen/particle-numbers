# 113 · What forces the zeta connection?

**The waiting-time result holds for a whole class of sensors.** They may square a local count, use a threshold, or report whether a mark arrived. They only need to add the same function of the count at every starting slot and preserve at least one distinction on the original ring. With empty slots inserted and the stretch restricted to sizes coprime to the original length, they all lead to the same Riemann-hypothesis criterion after changing two constants.

We also found a sharp limit. Inverting a pattern **before** inserting blank slots keeps the connection in a twelve-slot example. Inverting it **after** insertion removes it. The only difference is whether the new slots stay empty or become sources. A deadline can even make those two measurements agree at every prime stretch.

## How to predict all the new delays

Use two n-slot rings with equal mark counts. A measurement at a starting slot sees the number of marks in t taps at stride u. Apply a fixed function f to each number and add the results around the ring. The addition may be ordinary integer addition or parity. Count the jumps before a difference, so the initial tick costs zero jumps.

Stretch by d, multiplying all marked positions by d and filling the rest with zeros. For a stride m on nd slots set

    g = gcd(m,d),   h = d/g,   b = m/g,   u = b modulo n.

Taps that can visit a mark are now h jumps apart. Each visit advances by b on the original ring. If there were t = kh+r taps, 0 ≤ r < h, there are r groups of starts receiving k+1 possible taps and h−r groups receiving k. The completely blank starts cancel in the comparison. Thus for the differences Δ,

    Δ_stretched(t) = r Δ_original(k+1) + (h−r) Δ_original(k).

If stride u first worked after w jumps, stride m first works after **hw**. At that moment exactly one copy of the original difference comes through. A stride blind originally stays blind.

Let A be the number of visible strides on the original ring, B the sum of their delays, and K a deadline that includes the last first detection. Try all nd strides. Stop on a distinction or after Kd jumps and average the waits. When d is coprime to n this gives

    W(d) = Kd (1−A/n) + B/(nd) Σ_{h|d} h φ(h).

For each divisor h there are φ(h) strides for every original u. This counts distinct ways of taking h jumps before the next eligible tap. The detector enters the formula only through A, B and the deadline. It may select very different individual strides from another detector.

## Where primes enter

The [proof](PLAN.md) uses the [Euler totient series](https://dlmf.nist.gov/27.4#E6). Write Z_n(s) = ζ(s) ∏_{p|n}(1−p^(−s)), removing the primes dividing n. Initially for Re s > 2 the mean-wait series on the coprime scales is

    Σ W(d) d^(−s) = K(1−A/n) Z_n(s−1) + (B/n) Z_n(s+1) Z_n(s−1)/Z_n(s).

When B > 0 its continuation has exactly the nontrivial zeta zeros as poles inside 0 < Re s < 1. The plan gives the corresponding criterion entirely in finite weighted sums, extending [109](../109-waits/). A completely blind detector has B = 0. Testing the equal-weight cubic on two mirror triangles gave **zero distinctions in 3,402 strides**, as predicted.

Including noncoprime scales adds a possible complication. The numerator multiplying the reciprocal zeta term now contains

    H_w(s) = Σ_u w_u ∏_{p|gcd(n,u)} (1−p^(1−s)),

with w_u = 0 for a blind stride. If the same primes occur for every visible stride this multiplier cannot vanish inside the strip. Different sets of primes can make the terms cancel. This study uses the [Riemann hypothesis](https://dlmf.nist.gov/25.10) as a conditional premise. These formulas explain why this kind of measurement can reproduce an existing question about the zeros.

## Invert the pattern or invert the whole ring?

Use masks 359 and 467 on twelve slots, marking respectively {0,1,2,5,6,8} and {0,1,4,6,7,8}. These fooled every one-bit rule in [109](../109-waits/) at stride one. Now use OR with population parity. **Only strides 2, 4, 8 and 10 work**, even on the complemented seed. All four take two jumps. None traverses the whole ring from a single start.

| d | Strides | Visible if inverted first | Visible if inverted last | Mean wait, first | Mean wait, last |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 12 | 4 | 4 | 2 | 2 |
| 3 | 36 | 16 | 4 | 5.556 | 5.556 |
| 4 | 48 | 4 | 4 | 7.500 | 7.500 |
| 12 | 144 | 16 | 4 | 21.889 | 23.389 |
| 17 | 204 | 68 | 4 | 33.373 | 33.373 |

Inverting first gave exactly the same detection times as stretching the original pair, with 380 visible strides out of 1,512 in each test. For both, H_w(s) = 8(1−2^(1−s)). Even using all scales the poles survive.

Inverting last gave only 60 visible strides out of 1,512. At a stride not divisible by d, two successive sites cannot both have been original marks. The new sources light every site by tick two. Only the four base detections at multiples of d survive. Now W(d) = 2d−2/3+2/(3d), whose series has no poles in the open strip.

**Why the last two columns sometimes agree.** This was a follow-up question after the run. The additional visible strides in the first arrangement have odd h > 1 dividing d. Each saves 2(d−h) jumps. At h = d it saves nothing, because the first distinction arrives exactly at the deadline. Every odd divisor h occurs for each of the four base strides by the counting formula in the plan. The means therefore differ precisely when d has an odd divisor strictly between 1 and d. They agree at **1, primes and powers of two**. Extend the deadline by even one jump and the extra detections at h = d now save time. The agreement at odd primes disappears.

## A sensor whose multiplier vanishes

On sixteen slots, changing f(k) = k² to k² + 1_{k≥11} added detections at strides 2, 6, 10 and 14. Two full cycles there give eight marks. Only the second input can then collect three consecutive marks. The new first delay is exactly **18 jumps**, longer than the whole original ring. Across fifteen scales the change raised the visible count from 1,352 to 1,684 of 2,016.

For the square the multiplier is the constant 20. With the threshold it becomes 92−72·2^(1−s). It vanishes at log₂(36/23), a real number between 1/2 and 1. This disproves automatic nonvanishing of the all-scale multiplier. It gives no example of canceling an actual zeta zero. The coprime-scale result is unaffected.

## A single missed reading at every size

Fixed retention weights require a separate argument. At each eligible tap the effective retention becomes r^h. On pair-matched rings the exact polynomial's first nonzero term dominates once r^h < 1/(n+1). Only finitely many h can introduce an exception.

Take the inverse golden ratio and the eighteen-slot pair 28217 and 28231 from [102](../102-windows/). At the original stride one, the unequal polynomial at tick eight vanishes at that gain. Every later tick ties too. At stride one on **each stretched ring with d ≥ 2** the effective gain is lower, and detection occurs after 7d jumps. Simply scaling the original fixed-gain verdict would have given only 821 detections in the 1,026 tests. We measured **906**. The polynomial history distinguishes 916.

The checker found only one admissible exception to the polynomial prediction at h ≤ 6, namely h = u = 1. At h ≥ 7 the bound above excludes all others. This means exactly one missed stride on every ring, m = d. With K = 18 this gives the following post-run deduction.

    W_golden(d) − W_polynomial(d) = (18d−7)/(18d) = 1−7/(18d).

The correction to the series is ζ(s)−7ζ(s+1)/18, analytic inside the open critical strip. But the weighted sum in 109 shifts by **N/3−(7/18)log N + O(1)**. This follows by expanding (1−d/N)² and summing the constant and reciprocal terms. The linear contribution alone overwhelms the proposed small error if the reference trend ignores it.

More generally, let ΔC_h and ΔD_h be the changes in the visible count and sum of delays within a class h. That class occurs once at each multiple of h. Its contribution to the weighted correction is

    −K ΔC_h N/(3nh) + ΔD_h log N/(nh) + O(1).

Sum over the finitely many exceptional h. Even when the poles survive unchanged, the trend used with measured data matters.

## Reproduce

Run `python run.py 113`, or check the saved tables with `python -B experiments/113-lifts/check.py --details`. The [driver](lifts.py) updates the full stretched rings. The [checker](check.py) uses the original rings, divisor counts and independent triple calculations. All **12,996 strides** agreed with the specified predictions, including the exceptions.

[delays.csv](delays.csv) groups delays with −1 for no distinction. [coefficients.csv](coefficients.csv) gives the observed count, total delay and exact mean. The `scaled` columns apply the base delay rule mechanically even in the two cases designed to break it. The `curve` columns compare the golden observer with the full cubic polynomials. The other tests use functions of the local count. The results impose no general law on detectors with a different dependence on tap order or on evolving waves.
