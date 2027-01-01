# A changing bath can still expose one number

Experimental · [Fixed bath](MIXING_READER.md) · [Contraction argument](READER_GAP.md) · [Changing example](switching_bath.py) · [Controls](switching_controls.py)

**Two populations can follow a changing collision rule and still reveal their original value ratio.** They must experience matched amplification. We do not need to identify the rule at each step to read the ratio. Certifying its accuracy takes more information.

Take column packets. At step s both populations undergo the same nonnegative matrix Lₛ. For instance use a new left bath and a new multiplication table each time. Suppose there is one strictly positive row w with w(I)=1 and wLₛ=λₛw for positive λₛ. A common arithmetic view has this property for every nonempty bath. Take a strictly positive terminal detector c and start the two populations at x and I.

## What the common detector can guarantee

Put D=diag(w) and Pₛ=D⁻¹ Lₛᵀ D/λₛ. Its rows sum to one. Let δₛ be the least pairwise overlap of these rows, as in [the spread argument](READER_GAP.md). With componentwise division put z=c/w and a=P₁⋯Pₖz. The effective detector weight on species j is wⱼ aⱼ times the common product of gains. Hence

    R = count from x / count from I = Σⱼ xⱼ wⱼ aⱼ / a[I]
    |R − w(x)| ≤ w(x) · (max(z)/min(z) − 1) · ∏ₛ (1−δₛ).

Indeed every average remains above min(z) and the final spread contracts by the product. The factors act backwards on the detector. No commutativity between the Lₛ is needed. A varying terminal detector is allowed if its relative spread stays bounded as the product goes to zero. The estimate uses w. Reading R only uses the two counts.

## Test and failure

Use the [two laws reading B as two](MIXING_READER.md) in alternation. Change the bath and final counter periodically. The error starts at zero, then grows to about 0.054, then falls below 0.00000002 at step twelve. The certificate there is below 0.000000121. A good reading once need not persist. A second test checks all 256 four-step sequences of two laws and two baths.

Now keep BB=2I+2A. Supply twice the full bath to the test population at every step and the full bath to the reference. Starting from B and I gives a ratio 2·2ᵏ for k≥1. Both lanes still use exactly the right arithmetic. They have different gains. Switching is allowed, but sharing the preparation or accounting for that gain remains part of the apparatus.
