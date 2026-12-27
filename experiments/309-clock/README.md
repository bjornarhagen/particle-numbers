# 309 · Any count halfway between two reliable readings

Pick a sufficiently late pair of neighboring ticks. The
winding at both ticks is −1. At their **exact midpoint**
the winding can be **any integer**. For example the three
readings can be −1, +3, −1, or −1, −5, −1.

This is the same damped ring as [293](../293-forecast/).
The first arrows all point right. Their initial velocities
point up or down. You can measure any fixed finite number
of low frequencies of the launch exactly and impose an
arbitrarily small positive error bound on the integrated
velocity difference, as specified in the [proof](PLAN.md).
The changes can be tall and narrow. Each target and time
can use its own launch. Each individual wave still
eventually keeps the winding −1.

## Why the midpoint needed a new argument

Imagine the arrow tips tracing a curve as you walk around
the ring. It normally crosses the vertical axis twice,
once above zero and once below. [Study 299](../299-transient/)
can add extra loops near one crossing by sending two
pulses from opposite directions. Each pulse also makes
another image. At the midpoint the copies meet exactly
half a ring away. They can land right on the other crossing.

If the crossings are even slightly off that spacing, we
can make the pulses narrow enough to miss the second one.
[Study 316](../316-boundary/) later proved that this is
what happens at every sufficiently late midpoint.

When we ran this test we still had to cover the case of
**exactly opposite** crossings. Here is how the argument
works under that assumption.

1. Add a small cosine to the vertical launch speed. Put
   its frequency above every frequency held fixed.
   If the crossings stay opposite, their distances from
   zero now differ.
2. Aim at the closer crossing. To make a loop its height
   must pass through zero. At the other crossing the
   displacement has the opposite sign. Keep it small
   enough that the more distant tip stays on its side.
3. Alternate which pulse does the work. Their horizontal
   effects have opposite signs. This gives both directions
   around a loop even when the height difference is tiny.

For example, suppose the heights are +1 and −17/16.
Move the first to −1/64. The other reaches −3/64,
still below zero. Move the first to +1/64 and the other
is at −5/64. With equal starting distances the other
would cross zero too.

## What makes the cosine work?

For an undriven ordinary wave with speed one, a launch
speed cos(Nx) gives a field proportional to sin(Nt). It
vanishes at precisely the times of interest for integer N.
The interaction in this equation leaves a small correction.
If the real crossings are exactly at ±2π at a late midpoint
T, the first change of the signed height sum per unit cosine
amplitude is approximately

    exp(−T/4) · 13T/(16N²).

Take T large first, then N large enough for that T. At
other crossing positions the leading term also depends
on the phase of the cosine at the crossings. The
[derivation](PLAN.md#a-small-change-invisible-on-the-free-clock)
includes the shift of the crossings themselves. Its key
conclusion is a strict sign. There is no practical lower
bound here on the size of the effect.

## Checks and limits

The [54 examples](controls.csv) test either crossing as
the closer one, gaps down to 2⁻⁸⁰ and up to four added
loops in either direction. All passed. The equal-distance
control lost the protection of the partner as expected.
Twelve constant-coefficient checks of the height response
and both possible arrival patterns passed too.

Use `python run.py 309` from the project root or
`python check.py --details` in this directory. The code
uses the saved sign bounds in 299 and exact model arcs.
The late-time conclusion relies on the proof. There is
no numerical starting tick or simulation of the narrow
launches. For times away from the midpoint and ticks,
[306](../306-pair/) gives examples with fewer possible answers.
