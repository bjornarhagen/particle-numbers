# What goes wrong with two slightly different windows?

Experimental · [Finite-strip proof](FRONT_STRIP.md) · [Field calculation](strip_field.py) · [Clock control](strip_clock.py)

**The common window matters even for one input.** On the smooth rising carrier each channel can be sampled inside the guaranteed interval, with no instrument noise, and still yield a wrong integer when the windows differ.

## A failure with no discretization

Take L=1, N=2, m₁=1, G=1 and smooth-carrier width w=1/51200 as in the [strip estimate](FRONT_STRIP.md). The ideal angle is π/4. Read the initial component at s=w and the second at s=w/2. The ratio of carrier heights is

    f(w/2)/f(w) = ((1−w)/(1−2w))² / 4 < 0.251.

Each velocity divided by H has absolute deviation at most 400w=1/128 from its own ideal scaled value. Thus the absolute observed ratio of second to first is below

    (0.251/√2 + 1/128)/(1/√2 − 1/128) < 0.27 < tan(π/8).

The hemisphere decoder multiplies the angle by 4/π to give the integer estimate. The result has magnitude below 1/2 and rounds to zero. By continuity sufficiently narrow positive averages just inside those endpoints also fail. A measurement entirely ahead of the front gives no carrier signal at all.

## Numerical test with the common window restored

Use the full nonlinear characteristic equations in the [strip](FRONT_STRIP.md). Divide R,S,u by H to resolve the small smooth signal. The sender forcing then has an H² factor. Solve the known skew part of rightward transport by its exact ordered rotations. In this moving frame integrate the remaining terms by repeated substitution with cumulative trapezoidal quadrature in s and z. Transform back and retain the change in the senders. The calculation checks a bound on the last change of the iteration. That is a numerical stopping rule, independent of the continuum error proof.

Five words of length two through four include positive, negative and zero factors. For the second spelling, change each pulse with |x|<1 by adding φ(t)(2t−1)/8 in its own slot. The perturbation integrates to zero. The magnitude and slope bounds follow from |x|≤1/2 on the changed slots and |φ′|≤4. Use a common uniform window with fixed time observation and interpolate only in the final gap beyond the free slots.

The 40 runs include both carriers and two resolutions. Maximum observed integer errors before rounding were below 0.000193 on the jump and 0.0000175 on the C¹ carrier, without added noise. For a wider jump strip w=1/2000 the input (1/2,−1/2) with asymmetric pulses gave the following results.

| z steps per unit | Computed product | Maximum change in senders |
|---:|---:|---:|
| 24 | −0.2498447791 | 5.81×10⁻⁷ |
| 48 | −0.2498442810 | 5.81×10⁻⁷ |
| 96 | −0.2498441564 | 5.81×10⁻⁷ |
| 192 | −0.2498441252 | 5.81×10⁻⁷ |

The target front product is −0.25. Refinement at fixed aperture leaves a finite bias. These simulations already use the analytic leading rotation, so they mainly check the size of the corrections. The [separate space-time solver](EDGE_PAIR.md) treats the lower-coupling jump without that transformation.
