# Can a population contain its own scale?

Experimental · [Repeated bath](MIXING_READER.md) · [Tagged population](shape_control.py) · [Reuse test](ratio_reuse.py)

**Relative composition alone cannot distinguish a packet from twice that packet in a homogeneous device.** A persistent extra tag carrying a reference changes the result. We can then reuse ratios without taking a numerical quotient between gates.

Suppose a packet x is the only variable-sized source. If every output count is homogeneous of the same degree in x, scaling x by a factor scales all outputs equally. Every normalized composition is identical. This includes any fixed sequence of left baths. The all-zero packet needs a separate rule if the apparatus divides by the output total.

## An explicit reference

Take AA=I, AB=BA=B, BB=2I+2A. The left bath U=I+A+B maps any x to h U with h=x[I]+x[A]+2x[B]. It also sends I to U. Combine a red copy of x with one blue I and let every child inherit its right parent's color. The red fraction after this gate is h/(h+1). Even zero has a valid reading since the blue population is present. Distinguishing no run from zero also requires detecting that blue population.

Successive integer fractions differ by 1/((h+1)(h+2)). An absolute error reaching half the gap permits a midpoint ambiguity. An unbounded value has moved into an increasingly demanding resolution requirement. The input preparation, inherited tag and all cross-pair interactions are costs.

## Keep the ratio inside

Use two nonnegative counts (r,s) with s>0 and read r/s. Introduce two explicitly designed collision rules for colored packets.

    add((r,s),(u,v))       = (rv+su, sv)
    multiply((r,s),(u,v))  = (ru, sv).

Each cross-color pair or same-color pair can be routed to a chosen output or discarded. Direct substitution proves that the two rules implement nonnegative rational arithmetic under one fixed reading. The fractions are homogeneous coordinates, and the formulas implement ordinary fraction arithmetic. They were supplied deliberately. These rules differ from pooling and the original three-species table.

The verifier checks 512 inputs through the first tagged gate. The second program reuses 1,296 pairs of positive-denominator packets. Six repeated squarings from (3,3) still read one but grow to (3⁶⁴,3⁶⁴). Reading the final answer still needs ratio measurement. Reducing the population size requires an additional mechanism. No speed advantage or spontaneous production of the reference follows.
