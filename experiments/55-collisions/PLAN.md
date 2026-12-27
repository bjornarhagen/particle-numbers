# 55 · Can opposite turns disappear and then return?

We will test two questions about colliding vortices. No trajectories from this experiment were available when we chose the following tests.

## Claims to challenge

* A pair with zero total winding must disappear when the cores meet. Challenge this with fast head-on approaches. Require a resolved opposite pair approaching the center, an interval clear of zeros throughout the observation square, then a resolved opposite pair moving apart. A near miss, a single frame without detected cores or a return of just one component does not qualify.
* A pair with winding +2 must make a single double core. Look for repulsion, continued separation or scattering off the launch axis. Test whether two disjoint local loops still read +1 each when a larger loop reads +2. A +2 reading alone cannot establish a double zero. If the cores become indistinguishable, record that limit.
* Zero net winding means nothing remains. Compare the energy and field velocity in a zero-free collision region with vacuum. Check whether energy leaves the region as the fields evolve.

## Preparation and controls

Use the undamped planar restriction of the preferred-circle model of [02](../02-box/). Start from the product of two moving unit vortex profiles with windings (+1,−1) or (+1,+1). In launch coordinates their centers are (−6,b/2) and (6,−b/2), with velocities (+v,0) and (−v,0). Solve for the static radial profile and apply a Lorentz contraction to each factor and the corresponding initial time derivative. The product prescribes the launch. Subsequent evolution uses the full nonlinear two-component equation. Equal speed and geometry across signs do not imply equal energy, especially in the outer field.

* Main grid spacing h = 1/8, time step h/2, box half-width L = 68, end time T = 24. Test b = 0 and v = 0, 0.25, 0.50, 0.75, 0.90, 0.97 for both signs. Include separating launches at v = −0.75, an offset b = 6 at v = 0.75, and a vacuum control.
* For both signs at v = 0.75 and 0.97 with b = 0, repeat at h = 1/4 and 1/16. Also rotate the approach by 45° on the main grid, and separately enlarge to L = 84 and T = 32. Test v = 0.97 for both signs again at h = 1/32 with L = 44 and T = 12.
* Use fixed walls carrying the initial boundary field. Keep all detectors within the central square of half-width 16. Require L > 16 + 2T with room for the interpolation and velocity stencil. A nearest-neighbor update with step h/2 can transmit a wall change by at most 2 units of distance along an axis per unit of time.

## Measurements and decisions

* Search the full observation square for simultaneous zeros of both components using both diagonal subdivisions of each grid cell. Compare the two lists of core positions and orientations. Confirm isolated cores with disjoint loops. Read the winding of both components on enclosing and smaller central loops independently. Use a clearance check and reject ambiguous phase jumps. Mark disagreements or insufficient resolution explicitly.
* For a head-on encounter require each measured core to enter radius 1 of the center before losing resolution. Retain the measured nearest approach when that test fails. Record unresolved frames between close approaches and subsequent outcomes. A certified empty interval requires a lower bound on the bilinearly interpolated magnitude above 0.03 in the whole observation square for at least 0.25 consecutive sampled time units. For a return, require a new resolved opposite pair in the interior, then separation at least 4 for at least 0.25 sampled time units. Distinguish detector exits from annihilation. Do not assign an identity to cores across a gap in detection.
* For same-sign pairs compare the outgoing line of centers with the launch direction. A direction within 15° of perpendicular at separation 4 is evidence for transverse scattering, subject to the rotation and refinement checks. A coherent path around a near miss is a different observation from a head-on loss of resolution.
* Measure kinetic, gradient and potential energy, energy in the inner and enclosing regions, and time-integrated outward energy flux. Compare the balance and numerical drift under grid refinement. Check that any central energy without cores is distinguishable from the empty control.
* Keep all failures and the last observation time. Outcomes that change under refinement, especially for fast contracted cores, must be labeled sensitive. A finite record cannot exclude later events or prove an exact multiple zero.
