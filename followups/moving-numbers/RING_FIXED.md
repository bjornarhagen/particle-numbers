# One clock, one shared reference, any finite packet

Experimental synthesis · [Three frequencies](RING_THIN.md) · [Common orientation](RING_PREPARE.md) · [Verifier](ring_fixed.py) · [Control](ring_fixed_check.py)

**Use 2X+Y, where the heavy Y has the same type across the entire calculation.** The three-frequency experiment at the ordinary rational setting 1/5 still works. Call the stock type B. The odd heavy count must be the B count. Remove one and halve both counts. There is no need to see which way a single particle moved.

Use the prepared weight W to set the retention probability 1/W, then record the empty fraction and the two unnormalized frequencies from retained weight four. Keep the five-site unit-rate model. The light count is even. If it is positive it is at least two, so the light coefficient never vanishes when needed. The prepared heavy count is odd and positive. At one heavy the heavy product is known to be zero. Empty original packets cause no difficulty. The same [finite inverse](RING_THIN.md) therefore applies at every size.

This is one fixed clock and a **weight-dependent sampler**. The required frequency precision grows with input size. The rate 1/5 is an explicit witness selected from a small grid. The two nonzero gaps vary continuously, so nearby rates also work. The five sites and rate ratio are chosen examples. These numbers have no demonstrated physical privilege. The arithmetic check covers 6,561 pairs using both orders and a common relabelling. The static weight reader remains the same for addition and multiplication. This second experiment reconstructs the richer packet using replicates.

## Can we also avoid subsampling?

For a fixed known nonzero bias and the same common preparation, the whole packet's weight histogram over all times distinguishes every input by the [fifth-order result](RING_PACKET.md). At a single exponential rate q that histogram is a vector of rational functions of q. Even though hopping can cycle, at bounded weight there are only finitely many configurations. With generator G the stopped law is obtained from q(qI−G)⁻¹, whose expansion at infinity has successive coefficients given by the corresponding time derivatives. The support contains the launch weight as its maximum because the stop can precede any reaction.

Any two different classes therefore coincide at only finitely many positive q. Almost every common positive rate works simultaneously by countability. For algebraic parameters, an explicit [transcendental rate](ONE_EXPOSURE.md) avoids all the exceptions. This argument even separates different algebraic n,α,κ at fixed known algebraic bias when there are at least two particles, by [self-calibration](RING_CALIBRATE.md). A singleton cannot calibrate its dynamics. This is an exact-real argument about full histograms. It gives neither a universal rational setting for unsampled packets nor a guarantee that a single mean separates them.
