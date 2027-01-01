# One position ratio for every step

Experimental · [Reversible program](ratio.py) · [Exact live coordinates](ratio_check.py) · [Optimal one-step scale](SHEAR.md)

**The same ratio reads each intermediate sum and product.** Start with active coordinates (u,d)=(x,1). Read u/d. Every instruction is a fixed sequence of rotations chosen from that instruction alone. Components that have received earlier motion stay in the vector but are left alone by later instructions.

For a known bound C≥1 on the absolute values of all supplied operands, define k=1/(4C). A multiplication by b should send the active pair to (kbu,kd). An addition of b should send it to (k(u+bd),kd). Either way, the denominator after j instructions is kʲ. This gives a uniform observation convention without consulting the clock. It comes with a shrinking denominator.

## Only rotations

A fresh zero coordinate lets us shrink a component x to hx for any |h|≤1. Rotate in their plane with cosine h. The unused direction receives the remaining amplitude. A multiplication needs two such rotations.

For addition use c=3/5 and s=4/5.

1. Split d into cd and a new component y=sd.
2. Shrink u and cd separately by k/c. Shrink y by kb/s². Each shrink uses a fresh axis. These cosines all have magnitude at most one.
3. Rotate the resulting y and u with cosine c and sine s so that the new u is c times the shrunken u plus s times the shrunken y.

The result is k(u+bd) on the numerator axis, kd on the denominator axis. Four extra coordinates suffice for this version of addition. Each rotation can be realized by an independently specified packet as in [the transport model](POLARIZATION.md). The checker works with the exact integrated actions of those packets. It supplies neither a material device nor the process of encoding an unknown operand as an angle.

## Two readings and a reset

Represent the operand 1 by either the constant polynomial 1 or the polynomial 3+x. In one block of directions encode its value at −2. In a second block encode its value at 1. The two blocks can coexist by using block-diagonal rotations. Start at 2, multiply by the operand, add x, and multiply by 3. The first view gives 0 for either spelling. The other gives 9 or 27. Both readings are deliberately encoded in the rotation angles. This is weaker evidence for their emergence than [retaining a full coefficient list](REUSE.md).

Starting instead at −3 or 1, multiply by 0, add 2 and multiply by −2. Both final readings are −4. The first discarded coordinate still differs by four. Reversing all rotations recovers the old value if those extra coordinates have been kept.

The numerical replay checks every prefix, squared norm and reversal of 3,888 programs. A rational implementation independently tracks the live coordinates and the squared length passed to discarded components in 2,000 cases. The nonzero denominator relies on exact arithmetic. [Changing units](UNITS.md) shows how much that matters to a measurement.
