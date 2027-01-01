# One moving multiplier for a sequence of inputs

Experimental · [Energy law](RETURN_ENERGY.md) · [Crossings](return_stream.py) · [Neighboring cycles](stream_bands.py) · [Zero or missing?](STREAM_MARK.md)

**One oscillating packet can multiply a different pair of incoming values on every cycle.** Both inputs leave with their internal states restored. The receiver returns to its starting state. A fourth packet leaves with the product. All four lanes have fixed roles. This is a prepared stream with synchronized launches, finite length and no replacement of the working packet.

## Where the contacts happen

Write θ=t/H−2πj for the phase relative to use j, and take H=40. The following positions are in units of H.

| Lane | Center | Interaction |
| --- | --- | --- |
| Work | cos θ | centered unit blank |
| A | 0.45+0.21θ | move work across |
| B | 0.75+0.21θ | shear work |
| Out | 1+2θ | copy work up onto a centered blank |

Use the [fixed energy](RETURN_ENERGY.md) with a single harmonic well for work and straight free motion on the other lanes. Use work minus input position for both incoming separations and output minus work for the copy. Each kernel has radius 1/2 in **unscaled** distance. Allow a longitudinal offset of at most 1/2 on each element, constant on straight lines and a sinusoid of amplitude at most 1/2 for work. These offsets have no effect on internal weights.

Two extra meetings can occur on the preceding oscillation. For each input contact multiply its contribution G dΦ to the momentum offsets by a smooth function of work position divided by H. This function is zero below 0.025 and one above 0.075. Leave the output coupling alone. In general this change introduces a force from the spatial derivative. Here the kernel is zero wherever the mask changes along these paths.

## Check all times, including neighboring cycles

Contact requires a center gap of at most (1/2+1/2+1/2)/40=0.0375. At θ≤−3π/2 even the higher input is below −0.23, where any meeting has the mask off. At θ≥3π/2 the lower input is above 1.43. In between, a nonpositive cosine also puts every work element below the mask. On the remaining half wave both input centers exceed 0.12, so any meeting puts the work element above 0.12−0.0125−0.0125=0.095.

On that half wave cos θ−0.21θ increases and then decreases, reaching its maximum at −asin(0.21). At the endpoints it lies below both contact bands around 0.45 and 0.75. At θ=0 it lies above both. The bands are disjoint. The output separation 1+2θ−cos θ has derivative at least one, so contact requires |θ|≤0.0375. There cos θ−0.21θ exceeds 0.99. No incoming contact is possible during the copy. Thus every use has the order

    across a → shear b → copy → undo shear b → undo across a.

Within each band the active generators commute. Integrating through each full band gives the signed unit action even for spread packets. The receiver reads ab at the copy. Its copy recoil is minus the horizontal mean of the outgoing blank, hence zero. The last two contacts undo the first two, including the input recoil. Work position and momentum repeat at the same phase. This proves the result for finitely many weighted canonical elements and any finite train satisfying these preparation conditions.

## Controls and price

The verifier processes 121 signed rational pairs consecutively. Without the mask even an isolated 2 × 3 reads zero. Checking just the final vertical mean of work misses a failure of restoration. The independent check encloses possible contacts on the central cycle including nearby uses.

The decimal constants provide room for the bands. None is selected by the arithmetic. Longer trains require a longer initial arrangement of free packets. Rate error accumulates as in the [clock control](RETURN_CLOCK.md). This model still supplies the two interaction laws, typed lanes, unit masses and fresh outgoing blanks.
