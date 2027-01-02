# What two random particles can tell a scale

Experimental · [Ring](RING_WALK.md) · [Arithmetic](RELATIVE_ARITHMETIC.md) · [Verifier](ring_sample.py) · [Control](ring_exclusion.py)

Take one heavy particle uniformly from each of two fresh packets. Launch the two on the ring. A single **kind** of measurement over repeated independent trials can recover the product of the two hidden imbalances. No direction is read. The sampler must be able to isolate a heavy particle, for example by weighing a random single particle and retrying on weight one.

Let H=b+c and h=b−c for each packet. For positive known H₁,H₂, the chance that the two selected particles have like direction is (1+h₁h₂/(H₁H₂))/2 by counting pairs. Calibrate the mean time to first visible weight loss for like and opposite pairs as A,B. Then the measured mixture mean M gives

    h₁h₂ = H₁H₂ (2M−A−B)/(A−B).

The same calculation works with the probability of seeing a drop at one [fixed positive deadline](RING_DEADLINE.md) or one common independent exponential deadline. Use the corresponding probability standards. It even tolerates a common distribution of unknown clock rates across the three groups if starting positions and direction assignments are independent of it. Zero heavy count gives product zero without sampling. At two sites, or without distinct direction laws, the denominator vanishes.

Two independent copies of X give h². Cross terms then place all nonzero h on one relative sign scale. For example (3B+C) and (B+2C) give −2. Reflecting either input alone reverses this sign, while reflecting both preserves it. If i,a also are known, these data suffice for common-reflection arithmetic. For X·Y, h becomes (iₓ−aₓ)hᵧ+hₓ(iᵧ+aᵧ−Hᵧ). Knowing |h| separately in each chamber would lose the cross term.

A pair drawn without replacement from one packet has mean sign product (h²−H)/(H(H−1)). Applying the independent-copy decoder directly creates a bias. The control checks this distinction. The extra sampling operation, access to standards or a calibrated model, and replication are real costs.
