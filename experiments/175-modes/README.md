# 175 · Hearing the size of a turn and measuring its sign

**The two orientations of a settled twist have identical small-oscillation spectra.** A known phase perturbation breaks that ambiguity. Three preparations and a radius measurement at one site can read both the sign and magnitude of a uniform twist. A nonuniform profile can defeat the same test.

## What oscillates?

[170](../170-settle/) describes low-energy waves settling to circles of radius ρ=√(1−κ²) with phase gradient κ=2πm/L. The integer m counts the turns. For a small perturbation with spatial frequency q, motion along the radius and motion around the circle can mix. Their two restoring coefficients are

    λ± = q²+ρ² ± √(ρ⁴+4κ²q²).

Their sum reveals |m| at known L and q. Reversing m or q changes neither value. Even away from the linear regime, complex conjugation reverses winding and leaves all passive radius data unchanged.

Damping matters when interpreting these coefficients. For L=8π, γ=1/2 and one spatial cycle, the lower mode is critically damped at m=0, overdamped at m=±1 and unstable at m=±3. All three predictions passed. The first two cases give decay without a ringing tone. The third lies outside 170's protected low-energy regime. See the [108 branch comparisons](branches.csv).

## What carries over from physics?

[Altman et al., equations 3–5](https://arxiv.org/pdf/cond-mat/0411047#page=2) give an effective equation for lattice bosons near a transition between superfluid and insulating behavior. In one space dimension, after scaling by their correlation length, their equation 3 is our wave equation at zero damping. At commensurate filling their long-wave sound speed squared matches (1−3κ²)/(1−κ²), the limit of λ₋/q². This match follows from the shared equation.

Their equation 5 also gives a way to break the match. With their ξ=1, p=1/4, μ=1/2, the two directions have slopes about .955 and .659. The directional term vanishes in the μ=0 comparison above. Further, our positive damping changes the long-wave mode to slow decay, and a finite ring restricts q to discrete values. The authors [describe current decay by quantum tunneling](https://arxiv.org/pdf/cond-mat/0411047#page=3) below the mean-field threshold, with a stronger effect in low dimensions. Our classical permanence proof says nothing about the lifetime of such a current in a gas of atoms.

## A signed reading from three copies

Take an unmodified twist and two copies with equal and opposite sinusoidal phase shifts. Observe all three at the same site where the shifts vanish but their slopes are opposite. In the continuum the difference in the initial radial accelerations is proportional to κ. On a sampled uniform twist one grid tick suffices. The [exact formulas](PLAN.md#one-tick-on-a-sampled-twist) extract the sine and cosine of the original angle step from the three radii. They require nonzero sin δ, where δ is the imposed phase change at the neighboring site.

All 144 [sampled twists](observations.csv) gave the correct integer. Before rounding the maximum error was below 3.5 × 10⁻⁹. Swapping the labels of the two preparations reversed the answer. Removing the nonlinear force preserved it, and removing the spatial coupling erased the contrast. A continuous 35-turn input sampled at 32 sites read as three turns. The sampled polygon itself has three turns.

A useful probe frequency is about one cycle per four grid sites. At fixed amplitude its effect on the neighbors stays large as the grid grows. A one-cycle probe makes very small changes there. With absolute radius errors of 10⁻⁸ at 1,152 sites, the low frequency gave 24 wrong answers among the tested error corners. At the higher frequency the [bound](robustness.csv) protected all tested pure twists even at 10⁻⁵. At 10⁻³ both frequencies had misreads.

## How local is this test?

On the [160](../160-binary/) checkpoints with 72 blocks at time 24, all sixteen readings rounded correctly. With one slot per block the estimates ranged from −.126 to .064 around zero. With two slots they ranged from −1.250 to −.766 around −1. These differences reflect local variations in angle. For example at site 576 of the second profile the adjacent steps corresponded to −1.233 and −1.267 turns if repeated uniformly. The local estimate was about −1.250.

A [control](controls.csv) on 32 sites gave identical readings at site zero for a constant polygon and a polygon winding once. Their three central sites agree exactly and a single tick cannot see farther. [177](../177-ramps/) addresses this by measuring all sites.

Run `python run.py 175` to regenerate the tables. Run `python experiments/175-modes/check.py --details --replay` to verify the results and reconstruct both 160 profiles. Omitting `--replay` leaves those profiles conditional on the saved readings.
