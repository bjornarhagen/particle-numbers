# A finite test that does not need the error rate

Experimental · [Unknown placement](RING_MIXTURE.md) · [Sharper comparison](RING_AFFINITY.md) · [Verifier](ring_scores.py) · [Control](ring_scores_check.py)

Use the same five-site mirrored (1,2) launch and terminal weights. For each row below compute the sample mean of the score c for weight 4, zero for 3 and one for 2. Report I only if the mean exceeds t. If two scores are given, require **both** tests to pass on the same data. Neither score needs the actual placement error rate.

| q | Error range | Allowed variation | (c,t) | Sufficient trials |
| ---: | ---: | --- | --- | ---: |
| 1/2 | 0–25% | Mixtures | (0.2335, 0.229153) | 1,737,114 |
| 1 | 0–25% | Mixtures | (0.13094, 0.128364) | 2,462,177 |
| 1/2 | 0–50% | Fixed | (0.244, 0.234873) and (0.35, 0.289460) | 7,544,763 |
| 1 | 0–50% | Fixed | (0.1392, 0.134288) and (0.226, 0.193164) | 13,603,845 |
| 1/2 | 0–50% | Mixtures | (0.25452, 0.240586) | 17,680,983 |

These hand-selected settings have been verified over continuous ranges. They need not be optimal. Both label errors are at most 1%. Independent uniform placement at the corresponding clocks requires at least 20,509,134 and 58,325,807 trials. In the missing mixture case at q=1, [exact ambiguity](RING_THRESHOLD.md) prevents any guarantee at that error target.

## How the certificates work

For true I, orient the score as U=score−t. For true A use U=t−score. In a one-score rule the full range is tested under both hypotheses. In a two-score rule each score must work on the full I range, but the first need reject A only up to 3/8 and the second only from 3/8 to 1/2. This suffices when the rate is constant for the whole batch. A mixture chosen independently for every specimen may cross the boundary, so the two-score guarantees cannot simply be carried over.

Use the cubic coefficients of each expected U and U², on 16 equal subintervals of each specified range. The minimum lower bound d on the first moment is positive. Write v for the upper bound on the second. Since |U|≤1, for 0<s<3 the exponential series gives

    E exp(−sU) ≤ 1−sd + s²v/[2(1−s/3)].

Here j!≥2·3ʲ⁻² for j≥2. Set s=d/(v+d/3) and bound one plus a quantity by its exponential. Multiplication and Markov's inequality bound an erroneous sign after N trials by exp[−Nd²/(2(v+d/3))]. The same calculation holds for conditional moment bounds by iterated expectation. Use a union bound for two scores. The program verifies rational upper bounds on log(100) and log(200) and rounds counts upward.

The comparison buys a saving in specimens by controlling starting positions. It places no price on that control. The score uses a known upper error limit and the specified one-site error law.
