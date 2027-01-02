# The scale can also measure the strength of direction preference

Experimental · [Rate calibration](RING_CALIBRATE.md) · [Fifth-order decoder](RING_PACKET.md) · [Verifier](ring_bias_scale.py) · [Control](ring_scale_check.py)

Let δ be the unknown common magnitude of the opposite hop biases. Keep all the other ring assumptions, including unbiased lights. Let S be the chance of seeing no weight loss by time t. For n≥5, subtract the fourth derivative for **unbiased motion** at the same counts and rates. That reference can be computed without knowing either split. Then

    S₄(δ)−S₄(0) = α²κ²δ² H(H−1−L)/(2n).

This is a different subtraction from the fifth-order label test. It measures an aspect of the law before any dependence on the two hidden counts appears. One pair of identical heavies alone suffices as a standard. In a general packet with H>0 the test cancels when H=L+1. Adding one I to such a packet restores the signal. A common reversal of directions is invisible.

## Derivation

Odd signed hops vanish by reflection. To have two signed hops at order four the only surviving chronological sequence is contact, signed hop, signed hop, contact. Initial motion averages to zero. The last contact contributes −κ times the number of co-located visible pairs. Each light-heavy pair initially together contributes +κα²δ²/2 after the two signed hops. Indeed the signed second difference of the coincidence indicator is −1/2 there, since moving two steps does not return. Independent uniform offsets give zero on average.

The negative contact diagonal therefore contributes −LH times this quantity times κ/n. Only a heavy-heavy reaction survives positively before a visible loss. Each creates two co-located light-heavy pairs and contributes twice the same quantity times κ/n, for binom(H,2) possible pairs. Other offsets are uniform. Adding the terms gives the formula. Tests include 195 direct comparisons with unbiased motion and a zero contrast at H=L+1. The sign of δ itself cannot be read.

## One preparation even without separate standards

Prepare **4X+2I+Y**, with one fixed heavy stock type Y. Now H′=4H+1, L′=4L+2. The difference H′−L′ is 3 modulo four, so it equals neither zero nor one. The other fifth-order coefficient L′−6n−19(H′−2) is odd. The prepared packet always contains at least three particles.

The [first three orders](RING_CALIBRATE.md) determine n,κ,α and the prepared light and heavy totals in calibrated time units. Order four determines δ². For δ²>0, [order five](RING_PACKET.md) gives a′ and b′c′. The heavy count congruent to one modulo four belongs to the stock type. Remove that one heavy and the two supplied I, then divide the counts by four. This fixes one shared orientation for all the inputs. The construction covers every finite packet and needs no random thinning. The observations are exact distributions as a function of time.

If δ=0 the decoder diagnoses the absence of a signal, and direction ceases to distinguish the labels. A shared launch site can violate the first slope itself. A common drift for all four types removes label dependence, since the light/heavy dynamics then close without the labels. The proof assumes the specified symmetry and independent starts. It does not identify an arbitrary motion model.
