# Certifying a large ring without simulating it

Experimental · [Probability bounds](RING_LATE_LIMIT.md) · [Small-ring comparison](RING_INDEPENDENT_CLOCK.md) · [Verifier](ring_large_certificate.py) · [Control](ring_large_certificate_check.py)

Use 30,000 sites and place three copies of an unknown light 10,000 sites apart. Hops and pair reactions have unit rates. Initial headings are independently fair. Launch **800** independent trials. Observe each once within one time unit of **60,000,000**. Choose A if at least **503** trials end with one particle, otherwise I.

Each error probability is below 1% in the model. This uses 2,400 copies. It trades a much larger ring and a long wait for fewer launches than the 48-site construction. There is no overall efficiency claim.

## What makes this finite

Use b = 240,000 for the contact delay, h = 750,000 for the fast opposite-heading motions and r = 1/150 for the majority displacement bound. Then ε < 0.00004 and g < 10⁻⁹. Over the entire time window the rational bounds give

| Quantity for parallel walkers | Lower | Upper |
| --- | ---: | ---: |
| Pair survival S₁ | 0.57105 | 0.57504 |
| Triple survival Z₁ | 0.11895 | 0.12270 |
| Earlier triple survival Z₁(t−h) | 0 | 0.12672 |

Use the [finite bounds](RING_LATE_LIMIT.md) with equal headings weighted by 1/4. Even at the **latest** time, I has probability below 0.5875 of weight one. Even at the **earliest** time, A has probability above 0.6675. The outcome can only change from false to true on each path. This sandwiches any timing policy, even one using the paths, between the endpoint counts of independent trials. Exact binomial tails give errors below 0.009522 and 0.009480.

## Numerical checks

For a lower survival bound evaluate the immediate-contact sum at the latest time. For an upper bound evaluate it b earlier than the earliest time and add the same-site tail, below 0.00245. Shift by another h for the earlier triple. In each [sine sum](RING_FIRST_MEETING.md) the modes divisible by three vanish. Keep k = 1,5 or k = 2,4. Since 4t/n² ≥ 0.24 for these evaluations, either omitted tail is bounded by

    (4/7) exp(−0.24 × 49) / (1 − exp(−0.24 × 15)).

This uses the first omitted index seven, successive square differences at least fifteen and the larger triple prefactor. The verifier can also use 0.18 for shorter waits. The retained angles satisfy x−x³/6 ≤ sin x ≤ x and (1−x²/2)/x ≤ cot x ≤ 1/x. Machin's arctangent identity encloses π. Squaring encloses √3/2. Rational exponential series and a geometric remainder enclose every decay. A separate floating calculation checks the full finite sums and a second integer calculation checks both binomial tails.
