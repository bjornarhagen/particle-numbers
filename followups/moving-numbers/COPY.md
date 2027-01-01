# What if the next input is just the output?

Experimental · [Reader](TRIPLES.md) · [Endpoints](handoff_shape.py) · [Sign test](copy_check.py) · [Error estimate](MARGIN.md)

**The measured negative velocity cannot simply become another launch in the same family.** Two tests show why. We allow a gain and reversal of the selected unit interval. We require the whole profile to match the intended multiplier displacement, without decoding, reshaping or inserting new lobes.

## The identity already fails

Every admissible multiplier vanishes at both endpoints. Multiply (1,0,0) by itself at capacity one and ε=1/16. At the endpoint s=1 the first term in the output vanishes. Its fourth-order coefficient is −27971/4560806250. The uniform error bound leaves the actual endpoint strictly between −9.39 × 10⁻¹¹ and −9.33 × 10⁻¹¹. No nonzero gain fixes the discrepancy, even with the endpoints exchanged.

## The square of a moving zero has the wrong signs

Send (0,1,0) twice at capacity one and ε=1/32. The target is (0,0,1). At s=1/2 and s=3/4 the measured wave is positive. The fourth-order coefficients exceed the absolute remainder after division by ε⁴. At the same locations the required launch is negative at the center and positive at the other point. This launch is symmetric, so reversing the profile cannot fix the signs.

These calculations concern copying a velocity snapshot into a specific displacement convention. They do not exclude using different observables, a change of representation or a physical interface. A receiver has to account for the missing displacement, velocity, timing, gain and shape. Reading a correct integer at one end and providing a compatible input at the other are separate tests.
