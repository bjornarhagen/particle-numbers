# Two numbers can share an unknown reference

Experimental · [Anonymous probe](ANONYMOUS_PROBE.md) · [Relational arithmetic](RELATIVE_ARITHMETIC.md) · [Verifier](shared_randomness.py) · [Control](paired_responses.py)

**Two independent instruments can recover a signed relationship without reporting either sign.** In each joint trial, supply a fresh fair heavy reference of the same type to each packet. Keep the motion, exposure clocks and contact randomness independent across instruments given this choice. Pair up the records by trial. The reference type itself remains unobserved.

For each input X let S⁺ and S⁻ be the first-drop survival functions when adding B or C respectively. Write h=b−c for the original heavy difference and g=i+3(b+c+1)−2 for the increment from the [product-counting law](OUTCOME_CLOCK.md). The two survival curvatures differ by gh. The mean of the survival indicators at time t gives the mixture law used in the single-packet test.

## A relationship seen in the joint record

For two packets X,Y take the covariance of the corresponding survival indicators at times t,u. Conditional independence and the shared fair choice give exactly

    C(t,u) = [Sₓ⁺(t)−Sₓ⁻(t)] [Sᵧ⁺(u)−Sᵧ⁻(u)] / 4.

The second derivative in each time at zero therefore gives gₓgᵧ hₓhᵧ / 4. The individual mixture laws supply both g values. Recover every pairwise product, or choose one packet with nonzero difference and use it as the anchor. As shown in the [arithmetic calculation](RELATIVE_ARITHMETIC.md), these relations suffice for predicting the unsigned split after any expression built from sums, ordered products and exchange-invariant constants. Using independent references gives zero covariance. Always using opposite references negates it.

## A finite clock check

Instead of derivatives take a bit indicating a drop before an independent exponential time of rate q. The same covariance identity holds for the two drop probabilities. For L=2I+B and R=2I+C at q=2, L,L gives about +0.0000411 while L,R gives about −0.0000411. Both products have weight 16. The signal is small, and synchronizing other sources of noise could create additional covariance.

For any fixed input with h≠0, the two drop probabilities are rational functions of q. Their large-q difference has leading magnitude |gh|/q² by the first two derivatives. Therefore it vanishes at only finitely many positive rates. Computing the contrast for the canonical orientation from the recovered counts permits calibration without assuming the sign is the same for every q. A simple argument that better-balanced inputs remain better balanced after each hidden step fails. Conditional on one heavy collision, 3B leaves a mixed pair with probability one, whereas 2B+C does so with probability 2/5.

The verifier checks 6,561 products from exact curvatures, and the audit compares 1,024 finite-clock cases. Two same-type reference particles, paired trials and conditional independence are real resources. The reference carries the relationship between the two independently evolving packets.
