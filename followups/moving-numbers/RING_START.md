# Starting together reverses part of the signal

Experimental · [Uniform starts](RING_DEADLINE.md) · [Verifier](ring_start.py) · [Control](ring_return.py)

Start both heavy particles **at the same site**. Keep all dynamics unchanged. On a five-site ring at unit rates the probability of a visible drop by time two is now about 6.09 percentage points higher for BB. By time fifteen it is about 1.46 points higher for BC. The sign crosses at least once.

| Deadline | BC minus BB, uniform start | BC minus BB, together |
| ---: | ---: | ---: |
| 2 | +0.01092 | −0.06091 |
| 8 | +0.05280 | −0.00590 |
| 15 | +0.04131 | +0.01458 |

The program advances a discrete chain at rate six, retaining unused proposals as self-loops. It sums up to 240 jumps with Poisson weights. The omitted probability is below 10⁻¹⁶ at these deadlines by a geometric bound on successive terms. These are floating-point examples.

## Why a crossing is necessary for every n≥3

Both hidden reaction times have mean n/κ from a shared site. Both add the same post-reaction delay. But a symmetric gap can return to zero after two hops, whereas a directed gap cannot. For the killed transition probability from zero back to zero the first two Taylor terms agree, then the second derivative differs by 2α² from these two return paths. Multiplication by κ gives the difference of hidden reaction densities. Convolving with the common second reaction density, initially 3κ, and integrating gives

    Pr(T_BB ≤ t) − Pr(T_BC ≤ t) = α²κ² t⁴/4 + O(t⁵).

A continuous difference positive near zero cannot stay nonnegative everywhere when the means agree. This proves a later reversal without relying on the numerical examples. At two sites the walks agree.

These preparations even have identical **one-particle** initial marginals if the shared site is drawn uniformly. The difference is a correlation. Recording only the distribution of single particles misses a condition essential to the ordering.
