# 72 · Can a ring write its own tally?

We set these tests before the trajectories. Use the autonomous complex wave of [26](../26-harmonics/) on a periodic line of length 256,

```text
u_tt + γ u_t = u_xx + (1 − |u|²)u.
```

Can repeated local collapses in amplitude leave a signed record that a later observer can read without the history? An oscillator can keep moving without storing how often it moved. Winding records **signed** phase slips by a boundary identity. It need not count the separate **unsigned** amplitude events. We test those claims separately.

## Launch once

Start with u = 1 everywhere. The initial winding and spatial gradients are zero. Give the field a smooth angular velocity with zero mean. Write S(t) = 6t⁵ − 15t⁴ + 10t³ on [0,1], extended by 0 and 1 on the respective sides. Wrap x into [−32,224). Use

```text
g(x) = S((x+2)/4) − S((x−66)/144)
u_t = i A (g − mean(g)).
```

This supplies one sharp change and a broad return. No phase turn, event times, frequency or repeated input enter the launch. The amplitude, profile and damping supply a scale and direction. In a crude model with frozen radius and independent points, the initial velocity contrast A decays as A exp(−γt), giving a total relative angle A/γ. Compare the final absolute winding with the nearest integer to A/(2πγ). A sharp positive gradient can shed positive local turns, leaving negative winding. Test this sign prediction and its reversal.

* For γ = 0.08 and 0.16 take A = 0.6, 1.2, 1.8, 2.4, 3.0, 3.6, 4.2, 4.8, 5.4, 6.0, 7.2 and 8.4. Use centered spatial differences and centered damped time stepping as in 26. Test h = 0.25 and 0.125, d = 0.4 h. Shift the sampling grid by 0.375 h. Stop at 640 with no subsequent intervention.
* For A = 2.4, 4.8 and 7.2 at both damping values repeat at h = 0.0625. On the h = 0.125 grid test halving d alone, reversing the velocity, reflecting the profile g(−x), and using a symmetric pulse S((x+2)/4) − S((x−136)/4). Center and rescale this last velocity to the original RMS. These give 78 runs including controls. Require the reversed and reflected launches to reverse a retained signed count and the symmetric one to finish at zero for a robust directed effect where tested.

## Three readings

1. Use only the smallest **site magnitude** inside |x| ≤ 12 to count local events. Start armed. Count on reaching 0.25 or lower and rearm on reaching 0.55 or higher. Compare with (0.15, 0.40) and (0.35, 0.65). Save this signal every solver step to time 120. Require no further dips to 0.35 after 120 for an early tally.
2. Use the whole ring for signed winding and every adjacent space–time patch for oriented zeros, with both diagonals as in [54](../54-transport/). Flag any edge or diagonal approaching zero within 10⁻⁸. Require the net signed events to equal the change of winding on every resolved step. Oppositely directed slips, simultaneous events, or ambiguous readings prevent a strict one-to-one result. Report the total number of each sign even in failed trials.
3. Measure winding independently from the last snapshot. A retained **finite tally** requires at least three primary dips, each rearmed by 120, each containing one unit slip at the sharp edge with the predicted sign, and no other slips through 640. Include the time step straddling each threshold. Require at least 0.5 time units fully rearmed between dips. Both alternate dip counts must agree. Require constant winding and minimum chord magnitude at least 0.7 from 120 through 640. Require the same successful count on both main grids and on the finer and shorter-step checks where available. Report whether any adjacent launch strengths give the same retained tally. Do not infer an unlimited counter from a finite sequence.

A separate **regular clock** test needs at least nine primary dips. Use the first four intervals to predict the next four event times by a constant interval, anchored at event five. Require each error below 10% of that interval on both main grids. A successful clock can fail the tally test. The clock test alone cannot establish persistence.

## Can the field ever erase the record?

Use the last displacement and centered velocity as piecewise-linear initial data for a continuum restart. Compute the energy by integrating the polynomials on every edge,

```text
E = ∫ [|u_t|²/2 + |u_x|²/2 + (1−|u|²)²/4] dx.
```

If a field with a zero never exceeds radius 0.9, its potential alone costs at least 256(1−0.9²)²/4. Otherwise it has to travel from radius 0 to 0.9 and back around the closed path. The gradient and potential cost at least √2 (0.9 − 0.9³/3) by the arithmetic–geometric mean inequality and |∂ₓ|u|| ≤ |u_x|. Below the smaller bound, with a margin of 10⁻⁶, damping precludes any future zero for a continuous energy-dissipating restart. Check the bound for **every** run and report which retained counts meet this stronger condition. Failure of this sufficient condition does not prove erasure. The statement concerns the specified restart, separately from the finite-time lattice test.
