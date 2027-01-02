# The trials with no change can calibrate the experiment

Experimental · [Placement errors](RING_JITTER.md) · [Verifier](ring_cubic.py) · [Control](ring_cubic_check.py)

Keep the five-site ring, unit hop and reaction rates, directed heavy and unbiased lights. Start the heavy at zero, the unknown light one step away and a known I two steps away in the same direction. Choose that direction fairly and forget it. Each of the three particles independently moves one extra site either way with equal chances conditional on a placement error. Let the error probability e be unknown but fixed across trials. Stop at an independent exponential time of known rate q. Read only the terminal weight.

**For e between zero and 1/2, the exact histogram identifies both e and whether the unknown light was I or A.** This holds at each of q=1/2 and q=1. A single weight reading is usually ambiguous. The result concerns probabilities across fresh copies.

## Why the unchanged runs matter

The possible weights are 4, 3, 2. Write Z for the probability of 4 and T for the probability of 2. The remaining probability is 1−Z−T. Before the first loss I and A move identically, so Z is independent of the label. At the first contact A can reverse the heavy, which changes T.

For any of these probabilities let cⱼ be the response averaged over exactly j misplaced particles, including all choices of particles and signs. Then the response is

    Σ cⱼ binom(3,j) eʲ (1−e)³⁻ʲ     for j=0,…,3.

These are the Bernstein coefficients of a cubic. The weights are nonnegative and sum to one. The derivative uses three times the successive differences in the quadratic basis. To restrict the interval to [0,r], replace each adjacent pair x,y by (1−r)x+ry repeatedly. The leftmost entry at each step gives the restricted coefficients by the binomial formula. The verifier uses exact rational arithmetic throughout.

At both settings the restricted coefficients of Z decrease strictly on [0,1/2]. Thus Z determines e by monotone inversion. At this same e, T for I exceeds T for A. All the coefficients of their difference on that interval are positive.

| Rate | Z at e=0 | Z at e=1/2 | Lower bound on T difference |
| ---: | ---: | ---: | ---: |
| 1/2 | 0.565444 | 0.510375 | 0.0007276 |
| 1 | 0.739089 | 0.671872 | 0.0003753 |

By contrast T alone at e=0 for I lies strictly between the A values at zero and 1/4. A different error rate can exactly imitate that one frequency. At e=1 the slope of Z is positive, so the monotone argument cannot cover the entire unit interval.

A constant unknown rate and an unobserved rate that changes between trials give different statistical problems. A mixture of these cubics need not lie on the original curve. No claim about finite sample accuracy follows from inversion alone.
