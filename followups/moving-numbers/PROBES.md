# Can a reciprocal detector retain the answer?

Experimental · [Packet convention](POLYNOMIAL.md) · [Simulation](probes.py) · [Independent reversal](recoil.py)

**A row of initially stationary masses can remember the product in their velocities.** Each new mass connects to one moving site by an identical rounded spring. The springs stay connected from the start, with equal and opposite impulses. The original site trajectories change. For a specified finite time we can keep every original force exactly the same. A fixed spatial difference of the new velocities then gives each coefficient.

For (2+x)(1+2x), the probe velocities, after taking one difference and multiplying by the scale below, give 6, 10, 16, 10. Subtract the first value from the rest and halve them. This gives 2, 5, 2. No probe sees the inputs, the product formula or a clock.

## One extra mass at each observed site

Use the calibrated zero-background path. At integer time t, velocity means current position minus previous position. First add the forces to the velocities. Then add the new velocities to the positions. Let M=8080. Path position x and detector position y use the original units. Extend the rounded, capped cubic to rational distances by rounding its output just as before.

Choose maximum degree d and capacity K per input. Use the independent [packet preparations](POLYNOMIAL.md) including distance 2d+4. Attach one unit mass at each site −1 through 2d+1, all at y=0 with zero velocity. Every tick apply the additional impulses

    qᵢ = nearest((xᵢ−yᵢ)/M)
    detector   +qᵢ/B
    path       −qᵢ/B.

Ties go away from zero. B is a positive integer. All positions and velocities can be stored as integers in units of 1/B. The detector interaction is the slope of a convex piecewise linear potential away from ties. Its threshold is an added design choice. Both translation symmetry and total momentum survive. At a tie the rule selects one of the two slopes. The kick and drift are individually invertible. Exact reversal is possible from the full state.

## Why the measurement works with recoil

Let W be the requested number of extra waiting ticks. Put

    E = 4d+2K+7,   T = E+W+1,   B = 1+K T(T+1).

Prove the claim on the infinite path. A free path of half-width T+2d+4 gives identical tapped readings by finite propagation. It contains every launch and the complete backward cone of every tap. No agreement near the endpoints is needed. Write x* for the unprobed solution. Its gaps are nonnegative, its stationary outer plateaus are −M times the left count and M times the right count on the infinite path, and |x*|≤MK.

Through T updates the probed path satisfies xᵢ=x*ᵢ−yᵢ, with y taken as zero at untapped sites. To prove it, assume the identities have held up to the current tick. The prescribed forces on the probes give

    |yᵢ(t)| ≤ K t(t+1)/(2B) < 1/2.

Hence a formerly zero distance has magnitude below 1 and the rounded force there is still zero. A nonzero distance was at least M in magnitude, so its saturated force is also unchanged. The detector sees x*ᵢ−2yᵢ, which rounds to the intended integer in units of M. This proves qᵢ=x*ᵢ/M. Equal and opposite impulses preserve xᵢ+yᵢ=x*ᵢ and give the bound for the next tick. All statements start from the unperturbed initial rows. For K=0 all probe motions vanish.

With m the detector velocities after any update indexed E through E+W, define Lⱼ=B(mⱼ₊₁−mⱼ). The argument identifies Lⱼ with the sum of the original normalized gaps at j since launch. The [packet identity](POLYNOMIAL.md) gives

    L₋₁ = total number of pulses
    (Lⱼ−L₋₁)/2 = coefficient j of the product,   0 ≤ j ≤ 2d.

The bound is sufficient. It can overestimate the required B considerably. Individual velocities may keep changing when the two counts differ. Their differences are the stored record.

## Where it fails

* At B=1, a single right-moving pulse and an empty other side give an incorrect value after 81 additional ticks. The record has a finite guarantee. A persistent external copy and an unlimited time to read it would be extra resources.
* Delaying the left-moving packet by one tick in the example gives 2, 1, 1. Replacing the path force with the linear force of unit slope gives 0, 0, 0 with the original launch. The same probe design is used in each check.
* The stored quantity is local up to one shared reference. Subtraction, halving and launching a new packet still require an implementation. Momentum balance does not establish energy conservation or a faithful continuous mechanical realization.

This adds 2d+3 masses and a precision requirement that grows with the waiting time. The general mechanism is that a weak measurement can change a trajectory without changing any of the rounded decisions along it. The exactness here depends on the threshold margins. A real detector would need a separate noise and timing analysis.
