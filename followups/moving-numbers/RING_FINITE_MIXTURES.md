# Two finite tests for hidden differences

Experimental · [Taylor limit](RING_QUADRATIC_VIEW.md) · [Eight readings](RING_EIGHT_READINGS.md) · [Motion bound](RING_NAMED_PROBE.md) · [Verifier](ring_finite_mixtures.py) · [Control](ring_finite_mixtures_check.py)

We looked for one pair of mixtures invisible both to ordinary Taylor readings and to three-particle weight tests, yet distinguishable with four. **That combination fails in this ten-name family.** The map that keeps μ and any one linear h coordinate as its first derivative preserves multiplication in ordinary dual numbers. Three-particle tests already fix everything except X contrasts. The linear h readings detect all four within-sign contrasts. The remaining X direction U is invisible at every size. Instead we test two complementary pairs.

## Measuring how often the unit appears

Use the [reference geometry](RING_NAMED_PROBE.md) with two units E moving left and a test particle R moving right. Keep the original product, with no forced replacement. For each contact R times E equals R. R always donates except when R itself is E and loses the tie. If R has unit probability f, the ideal probability of failing to donate is f/2. The weight at the deadline indicates this failure if it exceeds one. As before its probability differs from f/2 by less than 10⁻⁸ on 24,000 sites at unit rates, full retention and time 1,440,000.

## The pair missed by Taylor readings

For the mixtures A,B in the linked example the failure probabilities are 0 and 1/84 before motion error. Use 384 independent three-particle trials. Choose B after any failure. With no failures choose A with probability 0.9901 and B otherwise. The two errors are bounded above by 0.009904 and 0.009964.

Even ideal bits need 384 draws at this target. To keep the A error below 1%, an ideal rule must choose A with probability above 0.99 on the all-success path. Under B that path has probability (83/84)ⁿ. At 383 draws this alone forces error above 1%. The reference motion only uses the hidden label via that one donation, so its path cannot contain more information in this protocol.

## The pair missed by three particles

Compare a source producing X₊₁ with one producing X₊₂. Premerge the test particle with X₊₁, keep its output unnamed and reset its heading. Now use the two units. The ideal failure probabilities are 7/864 and 5/432 by the unit return law. On 20,000 independent trials choose the second source at 197 or more failures. The binomial error bounds are below 0.004110 and 0.009062.

This last test uses **four prepared inputs and two stages**, including a controlled premerge and reset. The earlier single-stage four-particle calculation used exact derivatives, with no reset. These counts give finite examples for the controlled tests only.
