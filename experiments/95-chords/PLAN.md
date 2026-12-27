# 95 · Can a short chord give a false warning?

[89](../89-homometry/) had 19 comparisons that failed only the minimum late chord test. A synthetic pair of almost equal complex numbers reproduced one suspicious reading. The original full-field runs did not retain the endpoints of the chords that set those minima. Keep the original results intact. Recompute all 3,840 full launches to distinguish a measurement failure from a different path through the dynamics.

## The proposed change

Let a,b be the field at two ends of an edge. The [72 solver](../72-slips/ring.cpp) first compares a·b with min(|a|², |b|²). In exact arithmetic this decides whether the closest point lies at an endpoint. Otherwise the squared distance is det(a,b)²/|b−a|². Near equality can corrupt both the branch and the determinant.

Use d = b−a. If a·d ≥ 0 choose a. If b·d ≤ 0 choose b. Otherwise evaluate a + t d at t = −(a·d)/|d|². The first branch covers identical endpoints. Both sign tests follow by differentiating the squared distance along the chord. Use this rule for the minimum distance over spatial bonds and for all six segments of candidate spacetime patches, including diagonals. Leave force, stepping, boundary conditions, angles, winding and triangle signs unchanged. Keep an ordinary callable with the same interface as 72. Also build a diagnostic variant that records both distance methods in one pass through each field.

## Try to break the new distance

Test the actual compiled distance functions outside the field solver. Include the synthetic example from 89, coincident points, zero endpoints, exact opposites, and opposites translated across distances 10⁻⁸ and .7. Include the neighboring representable numbers on both sides of each threshold. Generate a fixed collection of near-coincident unit vectors with components displaced by at most eight floating-point steps, nearly opposite points and general directions over scales 2⁻⁴⁰ to 2⁴⁰. Reverse each chord to challenge orientation bias. Use seed 9501 with PCG64.

Independently reconstruct the minimum using the exact binary inputs converted to high-precision decimal numbers. Require corrected absolute error ≤ 10⁻¹⁴ times the larger endpoint radius, with exact zero for the all-zero pair. Require the right classification at both thresholds when the reference is farther from that threshold than this error tolerance. Report near-threshold cases and actual disagreements separately. A failure remains a failure. This probes the field's working range, with no claim about arbitrary floating-point extremes.

## Replays and acceptance

Use the original [89 driver](../89-homometry/homometry.py) for all full launch profiles. The inputs, mesh and time choices and output checks are those of [its plan](../89-homometry/PLAN.md). Record both late minima at every step from time 120 through 640, including the first minimizing tick, spatial bond and exact field endpoints for each. Independently verify both witnesses by the decimal calculation. Also count all late threshold disagreements anywhere on the ring.

Compare the historical and replayed launch metadata, energy and charge summaries, original distance minimum, both signed event histories, winding at 320 and 640, final angular count, sparse angle samples and half-plane margins. Record exact floating-point agreement and separately report differences above 10⁻¹⁰ absolute or 10⁻¹¹ relative tolerance for scalar summaries. The discrete counts, packed changes and rounded angular samples must match exactly. Leave any divergence in these checks unresolved for reclassification. The stored diagnostics cannot compare the entire earlier field history.

An earlier low minimum is explained as a false warning only if the original formula reproduces it, its replayed minimizing segment has independently verified distance ≥ .7, and the corrected full-run minimum is also ≥ .7. A rise above threshold on just that segment is insufficient. Retain all unexplained cases. A new low minimum must be reported even if the original check passed.

Rescore the same 384 comparisons and both subset forecasts from the saved subset outcomes. Require both sign-corrected windings to agree across all grids, the shorter time step and the reflected inputs, all ten records resolved, no slips after 120 and corrected late distance ≥ .7. Keep historical and revised results separate. Any altered winding, newly ambiguous event or loss of a previously decisive example, including group 274, is a challenge to the measurement-only interpretation.

## Earlier work and future use

Review the saved minimum decisions in 72, 81, 83 and 86. Recompute the six distances on every saved event patch in those experiments and in 92 when its data are available. Study 92 uses the event check only. This retrospective check cannot recover omitted patches or locate old late minima without new replays. Do not edit earlier drivers, measurements or verdicts. Later experiments can explicitly select the shared corrected helper.
