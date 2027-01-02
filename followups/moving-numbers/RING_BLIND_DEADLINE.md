# A deadline when the distinction disappears

Experimental certificate · [One-bit setup](RING_ONE_TIME.md) · [Error bounds](RING_AFFINITY.md) · [Verifier](ring_blind_deadline.py) · [Control](ring_blind_deadline_check.py)

There is **exactly one deadline in 0 < t ≤ 32** when the probability of one survivor in the specified experiment agrees under both rules. It lies between 3.3315449989 and 3.3315449990 in units of the mean time for one hop. No amount of independent repetition of that bit at the exact crossing will help. This does not give equality of the weight histories or of the full weight histogram at that time.

[See the timing plot](RING_DEADLINE_PLOT.md) for the probability difference on the first ten time units.

## Sign and uniqueness

Put μ = 10t. Let dₖ be the second minus first probability of absorption after exactly k uniformized ticks. The gap is exp(−μ) times

    f(μ) = Σₖ dₖ μᵏ / k!.

Integer counts give zero through tick four, negative values for ticks 5 through 31, and positive values for 32 through 920. This motivates dividing by μ³¹. Differentiate f(μ)/μ³¹. Every known term is nonnegative since the coefficients now carry a factor k−31. Tick 32 alone contributes d₃₂/32!.

With K = 920 and μ ≤ 320, use |dₖ| ≤ 1 and k−31 ≤ k. The absolute derivative contribution after K, multiplied by 32!, is at most

    32! × 320^(K+1−32) / K! / (1−320/(K+1)).

This is below 5 × 10⁻⁶⁷, while d₃₂ exceeds 7 × 10⁻⁷. Thus the scaled function is strictly increasing. Rational Poisson bounds give opposite signs at the two displayed endpoints, proving existence and uniqueness on the claimed interval. We do not extrapolate the derivative bound past 32.

## How many launches?

Use independent repetitions of the same one-bit test and require each decision error to be at most 1%. Neither column asserts the exact optimum.

| Time | At least this many necessary | This many sufficient |
| ---: | ---: | ---: |
| 1 | 1,352,431,002 | 3,858,463,997 |
| 2 | 2,293,148,669 | 6,542,316,440 |
| 4 | 120,423,037,319 | 343,564,997,303 |
| 8 | 20,640,138,194 | 58,885,983,789 |

The largest absolute probability gap need not give the cheapest decision. The baseline chance of the event matters as well.

At rational t, the verifier sums numerator and denominator of the Poisson mixture with the same integer scale. Bound the omitted weight by the last included weight times μ/(K+1−μ), then allow all omitted trials to fail or all to succeed. In each pair of probability intervals use the farthest endpoints for the necessary affinity bound and the closest endpoints for the sufficient likelihood test. Bernoulli affinity decreases with separation when the two endpoints move apart. The multiplier test is monotone in the number of successes, so its worst errors are at the closest endpoints. See the linked derivation.

If a scheduled observation at 2 can occur anywhere in 2 ± 0.00001 independently of the hidden outcome, use monotonicity of each absorption probability to bound the two intervals. Their separation still exceeds 0.00001366. A common threshold test with 7,533,362,224 trials suffices even with unknown timing error in that range. These are analytical costs. We did not run billions of trials.
