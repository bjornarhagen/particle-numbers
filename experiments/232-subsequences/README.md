# 232 · Prime frequencies and their doubles

**Prime frequencies can revisit the full range of costs even though nearly all of them give almost the same cost. Twice the odd primes do it too.** This statement holds for almost every sufficiently small change of one amplitude in the ring model. We do not know whether it holds for the exact original amplitude.

Use the velocity i[(2+c) sin(x/4)+sin(x/2)] in [156's wave](../156-persist/). Here c is a small change to the reference itself. “Almost every” means outside a set of c values of length zero in some neighborhood of zero. The proof gives no usable size for that neighborhood.

Fix c, then a frequency n. As in [226](../226-restricted/), let a further change in vertical velocity use a small RMS budget, with a much smaller positive allowance τ outside frequency n. Its **cost** Lₙ is the limiting least peak change times τ needed for winding to go below −2. First take the small-budget limit for each n. Then compare frequencies. This leaves room for narrow pulses outside the chosen frequency. It is a different question from launching a lone sine wave.

| Indices n | Limits found along subsequences, for almost every c |
|---|---|
| Odd primes 3, 5, 7, 11, … | Every value from 0 to C |
| Twice the odd primes 6, 10, 14, 22, … | Every value from 0 to C |
| Powers of two 2, 4, 8, 16, … | One ordinary value L_g |

Here C is the unrestricted RMS cost for the chosen reference. As c approaches zero, C approaches a number between 1.08654 and 1.08865. The ordinary value approaches one between .33047 and .33196. A subsequential limit of zero does not say any fixed frequency gives a zero cost.

## Why rare frequencies matter

Write T for the crossing time and λ=T/(4π). For most indices, two response coefficients have a common factor sin(πnλ), so their ratio nearly cancels that phase. The next terms matter when nλ comes within order 1/n of an integer. [Study 230](../230-resonance/) gives both terms and their relation to the cost.

For a phase interval of fixed scaled width, the amount of λ giving a hit is proportional to 1/n. The key question is how these hits overlap between indices. The [grid count](PLAN.md#an-overlap-count) shows that two features suffice.

1. **Bounded common divisors between different indices.** These control the covariance of the hit counts. For odd primes the greatest common divisor is 1. For their doubles it is 2.
2. **A divergent sum of reciprocals.** This supplies infinitely many hits in every scaled interval for almost every λ. Doubling every index halves the total but still gives divergence. The reciprocal sum for powers of two converges, so repeated hits in any bounded scaled interval are exceptional.

The crossing time changes smoothly with c, with derivative near −2.21145 at zero by [189](../189-perturb/). This transfers the measure claim from λ to c. It does not require any random motion of the physical wave.

## How often?

For each of the two divergent lists, count costs unusually far from the ordinary value up to N. Divide this count by the **sum of 1/n on the list through N**. For almost every c the ratio has a finite positive limit. The same formula applies to both lists. At corresponding cutoffs N and 2N the doubles therefore give asymptotically half as many hits. On either list the fraction among all entries tends to zero.

The [bounds](rates.csv) below describe the limiting coefficients as c approaches zero. They do not measure actual hits at c=0.

| Cost test | Hits per unit of reciprocal sum |
|---|---:|
| Below .1 | 1.500 to 4.458 |
| Below .2 | 4.227 to 12.616 |
| Above .5 | 4.720 to 14.226 |
| Above 1 | .657 to 1.990 |

Several ratios are better determined than the separate numbers. After canceling one shared factor there are between 2.6 and 3.1 times as many hits below .2 as below .1. There are more hits above .5 than below .2.

## How the pattern can break

Arbitrarily close to every allowed amplitude there are amplitudes giving λ with a power-of-two denominator. The two prime-based lists then settle at the ordinary cost. Powers of two eventually land exactly on phase nodes and give a different limit. There are also exceptional amplitudes for which powers of two alone revisit the whole cost interval. The [construction](PLAN.md#rates-and-counterexamples) chooses successively narrower windows for λ.

Even the certified time interval for the original launch contains a possible dyadic value of λ, namely 426169236889/1099511627776. This arithmetic check illustrates the precision issue. It does not establish that the original wave has this phase, or that this particular rational occurs in the parameter neighborhood of the proof.

## Checks

Two implementations computed [2,211 exact overlap comparisons](covariance.csv) using the odd primes through 97, their doubles, four phase windows, and three pairs deliberately sharing a large divisor. Each list and window had nonzero covariance for some pairs. At (5,10), (11,22) and (23,46) a bound pretending the indices were coprime failed as predicted. All [planned checks](controls.csv) passed. These tests check the arithmetic. The limit and measure claims also require the proof.

After verifying 189, 221, 226 and 230, use `python run.py 232` and `python -B experiments/232-subsequences/check.py --details`. The [driver](subsequences.py) intersects unions of arcs directly. The [checker](check.py) instead counts overlaps on the grid of relative shifts and reconstructs the variance from the second moment.
