# 86 · Did a distant slip erase a turn?

Freeze these choices before the new runs. The only disagreement across the two main grids of [83](../83-thresholds/) came from its split rise at γ = 0.08 and A = 3.95. Three early negative slips agreed. At time 64 the coarser grid recorded a positive slip near x = 128. The finer grid retained −3. We predict that **−3 survives refinement** and the first remote positive net change occurs above 3.95. Test these claims separately.

## Reproduce and refine

Use the [same equation and split profile](../83-thresholds/PLAN.md), damping, length 256, initial field 1, RMS matching, and [unchanged kernel](../72-slips/ring.cpp). Use h = 1/8, 1/16, 1/32, 1/64, 1/128 and 1/256. For each spacing use d/h = 0.4 and 0.8. On each mesh sample at x = (j + δ)h − 32 with δ = 0.375 and 0.875. Both shifts select the same site indices within |x| ≤ 12. The larger time step reduces the stencil's maximum propagation speed and changes truncation error. The previously tested cases have δ = 0.375 and d/h = 0.4.

At A = 3.95 run all 24 combinations through time 640. Check the original h = 1/8 and 1/16 against [83's table](../83-thresholds/trials.csv). Require every run at the three smallest h values to resolve, agree on W at time 120, and show no later slips or chords below magnitude 0.7 through 640. Report all disagreements. Separately check the sufficient energy condition for persistence on a piecewise-linear continuum restart from the final displacement and velocity as in [72](../72-slips/PLAN.md#can-the-field-ever-erase-the-record).

## Where does the remote change occur?

1. Class a bond as local when both ends lie inside |x| ≤ 12. Sum the signed changes of **all other** bonds through 120. Let a positive net sum be the event. Track its onset separately from the last and first slip times. Later changes can spoil this result.
2. For each h and d/h on the original shift test A = 3.85, 3.90, 3.95, 4.00, 4.05. Keep the full scan. If the first point is already positive, no point is positive, or a reading is unresolved, mark the bracket unavailable. Otherwise take the first sampled transition from nonpositive to positive. Flag any later downward reversal. Bisect that bracket 14 times, moving the positive endpoint down on a positive reading and the other endpoint up otherwise. The final width should be 0.05/2¹⁴ ≈ 0.00000305. This samples a transition and cannot rule out hidden windows.
3. Re-evolve the two final endpoints through 640 on **both** shifts. Require the first endpoint to stay nonpositive and the second to stay positive on each. Test at 120, 240 and 640 and report any later slips in addition to changes of net sign. A late or shift failure rules out that bracket as a stable prediction at this precision.
4. For the original-shift 120-time brackets on the two finest meshes and both time steps, report the smallest interval enclosing all four brackets. Require it to lie entirely on one side of 3.95, separated from 3.95 by more than its own width, for a clear side prediction. Require all four brackets present and no observed reversals in those scans. Compare successive bracket drifts and changes under time refinement. No extrapolated continuum threshold or uniqueness is assumed.

For all runs save the signed events on both space–time triangulations. Test winding against every solver reading. A resolved trajectory needs no edge or diagonal within 10⁻⁸ of zero, consistent winding and terminal half-plane checks as in 83, and maximum absolute half-step energy accounting error below 10⁻⁶. Check charge against the initial adjacent-layer charge, allowing 10⁻⁶ for numerical error. The modified controls below may have small nonzero mean velocities. Damping should decrease absolute adjacent-layer charge at each step.

## Can one edge know about the other?

Vary the near rise and the far return independently. Write H(c,w) for the seventh-degree ramp of 83 with center c and width w. The starting speed is

```text
s = B (R − F − mean(R₀ − F₀)),
R₀ = 0.55 H(−7,4) + 0.45 H(7,4),   F₀ = H(128,136),
R₁ = H(−0.7,6),                    F₁ = H(128,48).
```

Compute B by the original split profile's RMS match. For each variant **keep B and the subtracted mean fixed**, adding only the compact differences to the original speed. The common mean of the rise locations is −0.7, so both modified shapes preserve area in the continuum. They can change the launch energy. Check that the velocities outside the intended changes agree exactly.

Run all four combinations at A = 3.85, 3.95, 4.05, 4.55 on h = 1/16, 1/32, 1/64 with both time steps, original shift, through 640. Test the following two neighborhoods.

* Measure local events on bonds with both endpoints inside |x| ≤ 12 through time 30. The altered return starts at x = 60. At d/h = 0.8 the numerical backward cone extends to at most 12 + 30/0.8 = 49.5 from zero.
* Measure remote events on bonds inside |x − 128| ≤ 12 through time 80. The altered rise lies within nine units of zero. The backward reach from 128 is at most 12 + 80/0.8 = 112, short of the 119 units required to reach the modified support.

These bounds follow by induction. Initial displacements are equal and the old layer uses only the local speed. Each later stencil update reaches one new site per step. The test at d/h = 0.8 therefore has an exact finite-difference domain of dependence. At 0.4 the corresponding cones are too wide for these guarantees.

For each fixed rise compare the two returns in the local window. For each fixed return compare the two rises in the remote window. Compare every step's minimum site magnitude and every detected patch, including its corner values. To measure the remote minimum, rerun with the same launch samples shifted cyclically by half a ring through time 80. Compare the translated events back to the original run. At 0.8 require exact equality of protected observations. At 0.4 report literal equality, differences above 10⁻¹⁰ and any change in event counts or locations. Require at least one change of the local net when varying the rise, and one of the remote net when varying the return, for a discriminating control.

Finally, predict the (R₁,F₁) winding by adding the local net from (R₁,F₀) to the remote net from (R₀,F₁). Count a strict success only if all relevant runs resolve, both parts match, no other slips occur in the target through 640, and the final sum is correct. Also report errors of the sum alone. This uses two other launches and a hypothesis about omitted regions. The finite propagation argument protects the two windows only. It gives no guarantee about later slips or continuum convergence.
