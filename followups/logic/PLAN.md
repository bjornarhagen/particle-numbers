# Wave logic test plan

The earlier pair, receiver and proposed XOR result motivated these trials. This is
a replication and a new transfer test. It is not blind discovery.

## Locked interfaces and predictions

* For the source experiment give each port its own prepared
  factor from the eleven-mode class. Plus means 0. Multiply the
  two waveforms. Evolve the product, sample its direction after
  π/2 on N=256 equispaced positions, and multiply along y by
  a two-turn direction. Use the signed-cut sensor, zero memory,
  M=16384, B=32, D=1/1024, first tick 524288 and the local
  receiver. Multiply the ring by the minus-one carrier.
  Expect final windings 0,1,1,0 in ++,+−,−+,−− order.
* A wire is an ordered 256-sample circular complex array.
  All samples must be nonzero. Its polygon winding x is 0
  or 1 and every shortest step has size at most .49 turn.
  A source for this port can be prepared independently of its
  partner. Use a fixed orientation, no integer decoding or
  choice of schedule from the data. Normalize per site, use a
  fixed integer phase ramp per port, form the outer product,
  then use the same receiver. For the wire to the next gate,
  take every 64th sample starting at zero, with any prescribed
  output ramp applied before transfer. No fit or smoothing.
* Predict NAND from input ramps (−1,−1), no output ramp.
  The ideal currents should be x−1,y−1. An exact zero pair
  must give zero. For NOT use (−1,0) with a flat second input.
  For AND try (+1,+1) followed by a minus-one output ramp.
  Also test OR with no ramps. For ordinary wire XOR try a
  product of the two directions on one axis and two turns
  on the other, then the same output ramp as source XOR.
* Test NAND(NAND(x,y),z) and NAND(source XOR(s,h),z) on
  every triple, transporting actual samples. For an extra
  challenge try the four-NAND circuit for XOR with fanout.
  Require exact integers and a valid wire at every interface,
  inspecting these only after downstream computation. A fresh
  gate at each stage is allowed. No resetting from a label.
  Aim for closure on arbitrary contract wires by proof.
* The source product already carries a cross term. Expect the
  coherent real-part sign at the marked origin to solve XOR
  without evolution. Check a phase-blind baseline as well.
  Compare the receiver to a much simpler signed-edge test.

## Challenges and evidence

Verify input powers and autocorrelations, compare independent
propagators, signed cuts and angular steps, a literal stencil
and spectral evolution, and two final winding methods where
practical. Check equality to 1e−10 for floating source fields,
1e−7 for settled contact samples in literal double precision
and exact final integers. Reject a half-turn sensor tie within
1e−11 turn or a final zero within 1e−12 in field units.
A numerical match does not prove continuous winding.

Vary grid size, grid origin, phase, free wait, clock start,
amplitudes and shapes within a bit. Compare mismatched factor
alignment, omitted evolution or ramp, a wrong partner, early
read, coarse transfer, bias, stale memory and ambiguous edges.
Expect failures outside the contract. Test independent signs
and deterministic variations, not independent statistical trials.
Keep exploratory choices and empirical margins separate from
proofs and from any claim of a physical device. Charge for
local processing, contact, fanout, timing, references and reset.
Use the [earlier launch](../waves/) and [clocked receiver](../loops/) as the baseline.
