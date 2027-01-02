# Ask whether exactly two remain

Experimental · [What direction correlations hide](RING_ALIGNMENT.md) · [Finite bounds](RING_LARGE_CERTIFICATE.md) · [Verifier](ring_correlation_test.py) · [Control](ring_correlation_test_check.py)

At a single fixed time the chance of **three** remaining is the same for I and A. No reaction has yet used a product rule. That outcome can still help. It tells us something about how the particles started.

Keep the 30,000 sites, equal spacing, unit rates and three copies per launch. Allow the chance c of all headings agreeing to be anywhere from 1/4 to 1, even different across **independent** launches. Observe each launch once within one time unit of **43,200,000**. Count a success if the final weight is **one or three**.

**Choose A at 594 or more successes out of 960 launches.** Both error probabilities are below 1%. This uses 2,880 input copies. Each observation still takes only one bit.

## Why it works

The finite sine bounds give 0.6864 ≤ S₁ ≤ 0.69105 and 0.248 ≤ Z₁ ≤ 0.25348 throughout the window, with Z₁(t−h) ≤ 0.26182. With mixed signs, three remain with probability at most ε by following one opposing pair. Use the [finite formulas](RING_LATE_LIMIT.md) for the chance of one. For any score that gives 1 for one, 0 for two and w ≥ 1 for three, use the two deterministic window endpoints L (early) and R (late).

    lower = 1{W(L)=1} + w 1{W(R)=3}
    upper = max(1{W(R)=1}, w 1{W(L)=3})

Weight only decreases. The lower events are disjoint. The upper expectation is bounded by the sum of the two weighted probabilities. Both envelopes lie in [0,w] and surround the actual score, even with timing chosen after seeing a trajectory. The **sum bound** and the lower expectation are affine in c. At w = 1 the endpoints give

| Chance of agreement | Upper for I | Lower for A |
| --- | ---: | ---: |
| 1/4 | 0.580316 | 0.655649 |
| 1 | 0.350620 | 0.659412 |

Thus the upper and lower envelope counts are bounded in the needed directions by binomials with probabilities 0.581 and 0.655. Couple independent trials with independent uniform draws to allow different c per trial. The exact error bounds are below 0.009468 and 0.008625.

## Can the original deadline be saved?

At 60,000,000 use w = 1.5. The same endpoint check gives upper mean below 0.63314 and lower mean above 0.71244. For 3,400 independent launches, choose A at mean score at least 0.6728. The one-sided Hoeffding bound exp(−2 × 3400 × (0.0395/1.5)²) is below 0.01 for either error. This repair needs a three-valued reading. The earlier deadline avoids that extra requirement. Neither bound claims an optimal experiment or covers c below 1/4.
