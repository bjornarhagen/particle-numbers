# How expensive is one bit of resolution?

Experimental · [Packet count](FIBONACCI_MEMORY.md) · [Precision bounds](fibonacci_noise.py) · [Optimal small tests](exact_sampling.py)

**Separating the twelve-letter packets with 72 and 73 A particles needs at least 34,054 random looks for 90% accuracy under the detector below.** A full scan needs just 144 nonidentity inspections. The resource gap comes from how the detector works.

Suppose T, the number of nonidentities, is known and we need a, the A count. An exact scan without replacement suffices. A normalized sensor returning a/T with absolute error strictly less than 1/(2T) also suffices by rounding. At equality, adjacent states can report the same midpoint. A finite output alphabet for one zero-error measurement needs at least T+1 symbols if every count occurs.

## A different sensor

Each look independently samples one nonidentity uniformly **with replacement**. We receive only its A or B label. There are no particle identities, positions or repeated-trial tags. Consider two adjacent counts floor(T/2) and floor(T/2)+1 with equal prior probabilities. Call their fractions p and q and put

    ρ=√(pq)+√((1−p)(1−q)).

For s samples the sum of the geometric means of the two sequence probabilities is ρˢ by independence. To compare the distributions P,Q, write |P−Q|=|√P−√Q|(√P+√Q) for each sequence, sum and use Cauchy–Schwarz. The total variation distance, half the sum, is at most √(1−ρ²ˢ). The best average error is half of one minus this distance, by choosing the likelier hypothesis on every sequence. Error ≤0.1 therefore requires (ρ²)ˢ≤0.36.

For odd T, ρ²=1−1/T². For even T it is (1+√(1−4/T²))/2. The resulting necessary number of samples grows quadratically. Conversely the empirical fraction has variance at most 1/(4s). The probability of error after rounding is at most T²/s by Chebyshev. Thus 10T² looks suffice for every count.

| Nonidentities | Lower bound for the central pair | Actual minimum for the pair | Sufficient for any count |
| ---: | ---: | ---: | ---: |
| 5 | 26 | 41 | 250 |
| 8 | 64 | 104 | 640 |
| 13 | 173 | 277 | 1,690 |
| 144 | 21,184 | 34,054 | 207,360 |

The lower bounds in the table are checked with rational enclosures. The minima use binomial overlap and monotonicity since extra samples can be ignored. For T=144, normalize each hypothesis at its most likely count, use successive probability ratios rounded outwards in integer arithmetic, then enclose each normalized mass and sum the smaller masses. At 34,053 looks the lower error bound exceeds 10%. At 34,054 the upper bound is at most 10%. Direct rational sums agree with this method on the smaller cases. Different sensors can avoid the quadratic price. An exact population counter is an extra capability.
