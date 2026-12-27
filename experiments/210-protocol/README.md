# 210 · Coordinating the obstacle with its speed protects more cases

**For one obstacle pulse on the 8π ring, changing speed throughout the rise and fall raises the guaranteed peak height from .1435 to .6794.** Speed starts at zero and finishes at one circulation unit. Both heights are rounded down for the width-one profile of [205](../205-obstacle/), in units of the model interaction energy.

This is a factor of 4.73 in a sufficient bound. It does not measure how often an atomic gas slips, or establish that another schedule would change its winding. The [experimental comparison](../207-ringdata/) used a barrier moving at fixed speed with a different width and different physical assumptions.

## The shortest schedule for this test

Start with a uniform field at rest in the lab. Write Φ for the rotation speed divided by ℏ/(MR²), and a for the fraction of maximum obstacle height. As in 205 let C=√(2π²/L) and B be the square root of the integral of the squared deviation of the full obstacle potential from its spatial mean.

Plot the controls as the point (CΦ,Ba/2). The [joint energy estimate](PLAN.md#use-the-common-energy-once) bounds the square root of the wave's energy in the moving frame, excluding the obstacle term, by the distance traveled along this path plus Ba/2. This bound never decreases, even on the falling part of a pulse. Ending at a=0 leaves only the path length. A length at most √.939 protects winding zero throughout and indefinitely at the final controls.

For N full pulses from 0 to 1 and back while speed goes from 0 to F, the shortest possible length is

    √[(CF)²+(NB)²].

Increase speed in proportion to the absolute change of height, by F/(2N) on **each half-pulse**, to achieve it. Extra holds with both controls fixed cost nothing. For positive B and F the proportionality and minimum total variations are necessary for equality. Raising speed separately from changing height costs CF+NB.

## What if the obstacle moves at fixed speed from the start?

At fixed F the Fourier frequencies on a periodic ring force at least C² dist(F,ℤ)² of kinetic energy. Subtracting that amount [improves the estimate](PLAN.md#a-barrier-already-in-motion) even without changing speed during a pulse. For 0≤F≤1/2 the resulting guarantee matches the shortest path from rest. At integer F the kinetic lower bound vanishes.

These are [peak height limits](ceilings.csv) for a single pulse on the 8π ring. Values are rounded down to three decimals.

| F | Estimate from 205 | Coordinated ramp | Fixed speed |
| ---: | ---: | ---: | ---: |
| 1/4 | 1.295 | 1.635 | 1.635 |
| 1/2 | .911 | 1.494 | 1.494 |
| 3/4 | .527 | 1.222 | .549 |
| 1 | .143 | .679 | .143 |

## Timing and repetition

Across 288 [schedules](schedules.csv), putting half the speed gain on each rise gave the unique minimum among nine fractions. At L=8π, F=1 and height .50, five of the nine fractions passed the one-pulse guarantee. Spending the whole speed gain on either the rise or the fall failed. At height .15 every fraction passed for one pulse.

At height .10, synchronization extended the guarantee from one pulse to six for the same total gain of one. On the length-216 ring with width 10, height .03 and speed gain three, the guarantee also extended from one to six.

Failure leaves the outcome open. At F=4 even zero height exceeds these work budgets for both lengths. With no obstacle the uniform lab field remains uniform at every frame speed.

Run `python run.py 210` and `python -B experiments/210-protocol/check.py --details`. Both implementations use outward bounds. Columns ending in 10 give lower endpoints in units of 10⁻¹⁰. Add one for the upper endpoint. All [controls](controls.csv) passed.
