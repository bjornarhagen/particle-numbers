# What if the receiver blurs every result?

Experimental · [Grouping theorem](GROUPING.md) · [Signed measure check](spread.py) · [Frequency test](blind_spot.py)

**A fixed blur can make an extra reading pass the grouping test by erasing its signal. Requiring genuine multiplication closes that loophole for a nonzero continuous scalar reading.** Assume a fixed probability kernel K, possibly a density or a sum of point masses. Replace each interaction by

    B(f,g) = K * Dₐ f * Dᵦ g.

Here a,b>0 with at least one different from 1. The same kernel and the same calibration are used each time. Positive and negative profiles are allowed. The kernel preserves signed total. Noise after the midpoint operation also appears in [Bartoszek, Domsta and Pułka, Definition 3](https://link.springer.com/article/10.1007/s40840-017-0575-8).

## What grouping alone forces

Let P be a continuous reading on L¹, with values in a metric space. Suppose the two bracketings give identical readings for every triple. Their outputs are the two unblurred expressions from the [proof](GROUPING.md) convolved respectively with

    J = K * Dₐ K,    H = K * Dᵦ K.

Dilation of a measure pushes the mass at x to the position sx. Let the first and last inputs tend to unit point masses by narrowing ordinary unit-area boxes. Both unsmoothed triples approach the same arbitrary middle profile D_(ab)g in L¹. Convolution by a probability measure is a contraction there. Hence P(J*F)=P(H*F) for every integrable F.

Call this common reading Q(F). The original grouping equality now states exactly that Q satisfies the unblurred grouping test. Therefore Q(F) depends only on the integral. **This conclusion applies after the two blurs.** It need not apply to P on general inputs.

## A blind frequency

Let K be the uniform probability density on [−1,1] and take a=b=2. Read the complex Fourier coefficient at angular frequency π/2. Convolution with K multiplies this coefficient by sin(π/2)/(π/2), which is nonzero. The second blur also includes D₂K and contributes sin(π)/π=0. Both triple readings always vanish. Individual inputs and the first interaction can have nonzero readings.

## A stronger test

If P(B(f,g))=P(f)P(g) for every pair and P is a nonzero continuous real or complex scalar reading, then P(f)P(g)P(h) depends only on the product of the three totals. Choose g and h with nonzero readings and hold them fixed. Cancelling their product shows P(f) depends only on its total. Ordinary additivity plus continuity fixes the scale as in the [original proof](GROUPING.md).

This argument assumes a fixed translation-invariant blur and exact scalar multiplication. A finite receiver that discards the part outside its aperture can even fail to preserve total. Changing the kernel according to the inputs is outside this result.
