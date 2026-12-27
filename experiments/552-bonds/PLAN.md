# 552 · Does entanglement force the list to grow?

[546](../546-density/) compared four
static states. Now apply actual two-qubit
gates one at a time. Keep the ordering of
the two registers for the particle modes.
Allow a different ordering when storing
a chain of local tensors.

## Interaction

Use two registers A,B of m bits each with
m=4,6,8. Put d=2^m, N=d². Begin at all
zeros. For j=0,…,k−1 starting with the
least significant bit, apply

    Uⱼ=√(1−p) I − i√p X(Aⱼ) X(Bⱼ),

where X flips the indicated bit. Use
k=0,…,m and p=1/2,1/16. Use the identity
on all remaining bits. Finally apply a
Hadamard to **every A bit** in all cases.
The interactions are prescribed quantum
gates simulated on a classical computer.
At each terminal state the launch recipe
of 546 assigns the coefficient cₐᵦ to
winding ad+b. The gates are not assumed
to emerge from the damped ring.

## Predictions about storage

Across A versus B predict rank R=2^k and
K=dR nonzero mode coefficients after the
local rotations. Seek the following numbers
of complex slots before writing the answer.
Use complex128 values in the numerical run.

* N for the full vector. For particle modes
  allow K complex values plus K int64 labels
  in the working list. Also count the
  bit-packed layout of 546 at 64 bits per
  component including its length header.
* 2dR for dense left and right factors
  across the register boundary, absorbing
  singular values on one side. This may
  exceed N. A specialized pair product
  uses 4m.
* For an open chain of 2m tensors of sizes
  2 rⱼ₋₁ rⱼ, sum their dense sizes. Use
  the least exact rank rⱼ across each cut
  including endpoints of rank one. Compare
  increasing A bits then increasing B bits
  with interleaved A₀,B₀,A₁,B₁,… . Predict
  peak rank R for the first ordering and
  at most two for the second.

These are representations. Separately
charge preparation, label operations,
workspace and writing N outputs. The
circuit description itself may be far
shorter than any of the arrays.

## Approximation challenge

Use squared overlap at least .99 after
renormalization. Find the fewest left-right
terms and, separately, the fewest occupied
modes that meet this target. Try to prove
optimality, including cases where the best
mode list need not consist of full columns.

Predict the squared Schmidt values are

    p^w (1−p)^(k−w),   multiplicity choose(k,w).

Predict equal subdivision into d modes per
value. With p=1/2 expect ceil(.99R) and
ceil(.99K). With p=1/16 at k=m=8 predict
strictly fewer than 64 left-right terms
and fewer than a quarter of the modes.
Reconstruct both approximations and measure
the resulting overlaps. Show the next
smaller budgets fail.

In tests.csv write 42 rows in order m,
k then denominator b=2,16 for p=1/b.

    m,k,b,dense,modes,wave_bits,rank,factors,pairs,blocks,interleaved,r99,K99,F_rank,F_modes

Give the sizes above and squared overlaps
rounded to integer millionths, nearest with
ties up. Seek agreement of three exact
routes in norm to 10⁻¹¹, and agreement of
both measured overlaps with their exact
values to 10⁻¹¹.

## Work and elapsed time

All methods start with m,k,b and return
**every amplitude** in the same order.
Include loading zeros, applying the
interactions, local rotations and decoding.
Time these NumPy implementations on the
same Python process. Use no prebuilt
state, phase or permutation tables.

| Method | Representation and logical work |
| ---: | --- |
| 0 | Dense gates. Count N outputs per gate. |
| 1 | Winding indices and values. Exploit the absence of merges in this circuit. Count each output of each gate. |
| 2 | Local pair tensors. Count four outputs per local gate plus the entries in each growing Kronecker product starting from a scalar. |

These counts exclude setup, data movement,
final rescaling and decoding writes outside
the gate or tensor products. They are a
reproducible work metric, not FLOPs. Report
these additional costs separately.

For b=16 and each m above, take k=0,m/2,m.
Warm up each method once, then do nine
rounds starting with methods 0,1,2 in
turn and wrapping cyclically. Time one
complete call with perf_counter_ns. Consume
and compare each output outside the timer.
In controls.csv save 243 rows ordered by
m,k,round and position within round.

    m,k,round,position,method,writes,ns

Use zero-based rounds and positions.
Report medians and variation, with machine
and timing caveats. No ordering of elapsed
times is predicted or required. Values
will vary on replay.

## Verification

Build all three numerical routes in the
driver. Use closed formulas and exact
integer weights in the independent checker,
including cut sizes and both thresholds.
Independently recover selected coefficients
or whole states to test the structure.
Check the timing rows for structure, work
counts and positive times only. Replay all
rows by default with --details for more.
Retain missed forecasts. Separate analytic
identities from numerical and timing checks.
