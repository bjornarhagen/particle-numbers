# 50 · Can distributed rotation develop a persistent turn?

We set the following tests before generating the new trajectories. [05](../05-coupled/) saw a short-lived loop. [08](../08-disturbances/) began with a turn. Here we look for **spatial winding of v** in a localized part of a rotating field. This test does not require a vortex of u.

## Starts and controls

Use the equations of [15](../15-escape/) with g = 4.5 in a fixed 3D cube. Use spacing 1, step 1/4, half-width 32 and damping outside 24. Start with the mixed rotating medium of [25](../25-speeds/) at w = 0.85. Supply no ring, no hole, no selected integer and no localized steady profile. Taper the medium to vacuum outside a rectangular plateau. This choice supplies a finite reservoir, preferred axes and an edge that can induce collapse. It is not an infinite homogeneous medium.

* Add smooth random amplitude and phase variations (12 waves per field with wave numbers between 0.18 and 0.42). Pair seeds 1 through 4 with shear phase 0 and ±0.017xy. Require a single real phase with neighbor steps below π/2 wherever both amplitudes are nonzero. Check that the detector finds no turn at launch. Record the net orbital angular momentum per charge.
* Repeat seed 1 for all three shears on a finer grid (spacing 2/3 and step 1/6), and separately with width 40 and damping outside 32. Repeat seed 1 without the later disturbance and with the free equation for v, for each shear on the main grid. Include a flat, noise-free start with the same taper and no shear.
* Use a deliberately prepared one-turn Q = 500 state based on [07](../07-binding/) as a positive control on the main grid. Its survival cannot count toward spontaneous formation.

## What would change our minds?

A transient phase singularity can occur in a dispersing wave. A large total charge can occur in a uniform field. Demand evidence of both a strong turn and concentration, and require continuity over time.

1. Sample every two time units from 0 to 240. After the time-120 sample give both time layers the same smooth, uneven phase change of v. This preserves the adjacent-layer charge point by point. Use the same disturbance for all disturbed cases. Sample immediately after it too.
2. Search pierced grid faces in the undamped interior with six units of clearance. Estimate the local direction from the gradients of the two components. Require one signed turn on **all three** transverse circles of radii 4, 5 and 6 with 64 and 128 points, closing each circle, phase steps below π/2 and amplitude at least 0.10. Orient the normal so the turn is positive. Keep a separate count at radii 1.5 and 2.5 with amplitude at least 0.08. Faces are samples, not independent objects.
3. For a primary candidate require 12 units of clearance from the damping region. Within radius 8 require a peak power |v|² of at least 0.16, charge at least 100, and mean power at least twice the mean in the shell from 8 to 12. Also report the same concentration test at the brightest interior site without requiring winding.
4. Require a chain of qualifying faces at every sample from 100 through 240, including both sides of the disturbance. Consecutive centers must be within 3 units and oriented normals within 60°. Any gap breaks the chain. Report shorter chains, and flag possible switches between nearby strands. A chain is evidence to investigate. A claim that the *same* object survived would still need finer time sampling and inspection of its trajectory.
5. Predict that the prepared control passes. If it fails, treat absence of spontaneous survivors as inconclusive. For a reproducible signal require two distinct noisy seeds on the main grid and repetition for seed 1 at the same shear on both changed grids. A matching survivor in the free control would challenge binding as the explanation. Keep the full table including negative results. Failure applies only to this ensemble, these probes and this time horizon.
