# The shortest reciprocal contact on a discrete line

Experimental · [Local circuit](local_signal.py) · [Independent search](line_depth.py) · [Contact rules](DRIVER_RECOIL.md)

**A single reciprocal interaction across L edges needs L ticks at odd distance and L+1 at even distance.** This is exact for a line of canonical pairs with a fixed data-independent schedule of disjoint neighbor operations per tick. It includes restoration of every intermediate pair, even when their initial states are unknown.

## Move the arguments to the same edge

Use unit canonical weights. Each neighbor operation can swap two complete pairs or perform a [reciprocal gate](DRIVER_RECOIL.md). Both preserve the sum of the canonical area forms. Swap the end pairs towards the center in parallel until they are adjacent. If just one swap is needed, advance only the left argument. Apply the gate, then undo every swap in reverse order. The two modified arguments reach their own endpoints and every displaced pair returns unchanged. No spare initialized buffer is needed.

The depth is twice floor(L/2) plus one. Both endpoints must be able to depend on the opposite input. In the shear, for example, a target's vertical coordinate gains the driver's strength times its own horizontal coordinate, and the driver changes according to the square of that horizontal coordinate. Information moves at most one edge per tick. At even L=2k, achieving depth L would force both signals to move in every tick. At tick k both would enter the middle cell through different edges. A matching forbids this. The lower bound holds even for arbitrary local updates with copying and no reset requirement, provided the schedule itself carries no data.

## Scope

The independent search allows an interacting pair to keep both sets of input dependencies. It obtains depths 1,3,3,5,5,… through distance 12. The gate test reuses nonzero relays across 2,187 five-gate products. It connects the selected endpoints for each gate explicitly. This cost does not include a fixed layout for switching between the different endpoint pairs. Omitting the inverse swaps can leave the right answer in the middle while the requested endpoint holds the wrong value.

This discrete model supplies the schedule and performs complete pair operations. It isolates a communication cost and gives a baseline for a continuous medium. It gives no propagation speed for the instantaneous coupling in the [moving energy model](RETURN_ENERGY.md).
