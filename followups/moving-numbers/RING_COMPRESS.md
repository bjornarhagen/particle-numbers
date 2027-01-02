# Six copies with unit rates at a large spatial cost

Experimental bound · [Unit-rate protocol](RING_UNIT.md) · [Six-copy decision rule](RING_SIX_COPIES.md) · [Verifier](ring_compress.py) · [Control](ring_compress_check.py)

For at most 2²⁰ unknown lights and a supplied toggle, the same six-copy guarantee holds with all hop and contact rates one on a ring of **10¹² sites**, with a deadline of **22×10¹²**. The worst-case error bound is below 0.95%. These numbers are sufficient settings from a conservative proof. Neither the minimum size nor a practical speedup follows. No trillion-site simulation was run.

The basic unit-rate estimate compared one ancestor to every other after waiting. That charges a separate merging delay for every original light, even though many have already combined early. A stronger estimate is available.

## Count what remains after three time units

Use the auxiliary light-only system until time n/8 as before. Let m count all initial lights including stock, Mⱼ the current number at site j, and uⱼ its expectation. Incoming and outgoing hops contribute the discrete Laplacian divided by two. Each local pair reaction decreases Mⱼ by one. Thus

    u′ⱼ = (uⱼ₋₁+uⱼ₊₁−2uⱼ)/2 − E[Mⱼ(Mⱼ−1)]/2.

At a maximum the first term is nonpositive. Jensen's inequality bounds the second term above by uⱼ(1−uⱼ)/2. The upper right derivative of the maximum obeys the same bound even at a tie. Scalar comparison from finite initial maximum m gives max uⱼ(t) ≤ 1/[1−(1−1/m)exp(−t/2)] ≤ 1/[1−exp(−t/2)].

A tagged ancestor moves at rate one. The chance any descendant lies more than 24 sites from launch at time three is bounded by m Pr(Poisson(3)≥25) ≤ m(9/25)²⁵, by the exponential tail bound and exp(1)<3. This is a bound on positions at time three. It does not assume they stayed inside that region throughout.

## Charge adjacent survivors

On the good event order the remaining K particles within the interval of 49 sites. If every adjacent pair of their tags has a common descendant by n/8, then the whole input has merged. It is immaterial whether paths can cross. Sum the [two-tag bound](RING_MERGE.md) over the K−1 pairs. Their initial distances telescope to at most 48. The numerator before the factor 0.6 is at most 48+2K.

Multiply by the good-event indicator before averaging. Its expected K contribution is at most the **unconditional** expected population of those 49 sites. No assumption about the conditional density is needed. The resulting upper bound on failure to merge in the light-only process is

    m(9/25)²⁵ + 0.6 [48+98/(1−exp(−3/2))] / √(n/8−3).

Use this in place of the first term of d in the unit-rate proof. Retain the separate premature-meeting bounds against every original ancestor. The program evaluates the resulting rational bounds at three track sizes and checks the final six-copy error. In this comparison the two smaller tested sizes do not certify the target.
