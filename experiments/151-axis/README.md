# 151 · How a perpendicular kick can fail

**A turn from a purely imaginary kick requires an earlier amplitude overshoot.** With field u initially 1, velocity i v for real v, and damping γ > 0, the continuum solution must first exceed

    |u|² = 1 + γ²/4

somewhere on the ring before the real part can vanish anywhere. Until then the field lies in an open half-plane, so the winding is zero. This necessary condition has an analogue for the centered discrete wave in [115](../115-protect/). The arguments also give a regime of strong damping where no turn is possible at any time.

## Why the bound appears

Remove damping from the real component by writing r = exp(γt/2) Re u. Then

    r_tt − r_xx = (1+γ²/4−|u|²) r.

The initial displacement is 1 and the initial derivative is γ/2. A free wave would have r = 1+γt/2. Before a first zero, the source on the right is nonnegative as long as the amplitude bound holds. Integrating over the backwards cone only increases this positive free value. This rules out that first zero. A real component in the original velocity changes the free wave. This is why [147](../147-continuum/) can make permanent turns at high damping.

## An angular calculation for the sampled wave

With spacing h and step d set g = γd/2, p = √(1−g²), b = (d/h)²/p. For g < 1 and b ≤ 1 the corresponding protected region is

    |u|² ≤ 1 + γ² / (2(1+p)).

To get this result one must recover positivity on the grid. The recurrence subtracts the older layer, so checking its signs directly would fail. Instead consider an impulse at one time and one site. In the scaled recurrence its effect k+1 steps later has Fourier multiplier Uₖ(1−b+b cos θ), with Uₖ the Chebyshev polynomial of the second kind.

The [derivation](PLAN.md#2-a-grid-version-using-angular-modes) uses a [character of SU(2)](https://www.math.columbia.edu/~woit/notes10.pdf#page=3), the same type of trace used for angular momentum. The matrix product there has half-trace 1−b+b cos θ. The trace on its kth symmetric power gives Uₖ. Expanding the matrix entries instead expresses every spatial shift coefficient as a sum of squared absolute values. Folding shifts onto a finite ring preserves their signs. This use of angular mathematics concerns the propagation kernel. It assigns no spin or atomic structure to the particles.

Every nonnegative impulse therefore propagates with a nonnegative response. Induction gives a strictly positive real part at all sites while the bound holds. Bilinear interpolation between such layers stays in the same open half-plane.

## When this lasts forever

On length 216, write the initial velocity as iγs for a real C² function s. Assume |s| ≤ 2.01, |s′| ≤ .144 and |s″| ≤ .25. This covers the imaginary projection of the launch in [147](../147-continuum/) and, for γ ≥ 32, the fixed velocities in [138](../138-refine/). The latter comparison changes damping and holds the launch fixed.

* In the continuum at γ ≥ 32 the solution stays in the right half-plane forever. The initial comparison to 1+i(1−exp(−γt))s keeps |u| below 2.5 up to 12/γ. The total energy then lies below 1.7γ². Thereafter energy decreases. A profile entirely above γ/8 in radius would cost too much potential energy. Reaching γ/2 from below γ/8 and returning would cost too much gradient and potential energy. Thus the amplitude needed for a turn is inaccessible.
* On the exact grid take 64 ≤ γ ≤ 160, h ≤ 1/8 dividing 216, d ≤ 1/2560 and d/h ≤ .8. A similar comparison up to step ceil(12/(γd))+1 gives a half-step energy below 2900. The [115 induction](../115-protect/PLAN.md#why-the-small-energy-defects-cannot-add-up-indefinitely) keeps later magnitudes below 21.2. This suffices since γ/2 ≥ 32.

These conservative ranges come from [explicit inequalities](PLAN.md#3-an-all-time-regime). Neither 32 nor 64 is a measured transition. The continuum first-zero argument itself holds on any periodic length.

## What the controls found

All 133 kernels in the specified range agreed exactly between the recurrence and the symmetric-power calculation. They stayed nonnegative when folded onto 5, 9 or 27 sites. At b = 9/8, the first nonconstant kernel already has central coefficient 2(1−b) = −1/4. This sign survives each fold and breaks the positivity argument. It does not ensure that a wave crosses zero.

Projecting the two positive packets of 147 onto the imaginary axis kept the real part above .997 through the checkpoint at both γ = 64 and 160. Restoring the real velocity component produced two turns at both damping values without any amplitude overshoot. With opposite packet signs the winding at the checkpoint was zero for both kinds of launch. The theorem in 147 on permanence of two turns uses γ = 160.

For the original imaginary launches A and P from 138, the two masks first exceeded the amplitude threshold and left the open right half-plane on the same layers whenever they did so. Here h = 1/16 and d = 1/40. Times are observed grid times, with a dash for no such layer through 120.

| γ | First overshoot | First real part ≤ 0 | First nonzero winding A | First nonzero winding P | Winding at 120 on both |
|---:|---:|---:|---:|---:|---:|
| .061 | .025 | .825 | 20.75 | 44.30 | −1 |
| .5 | .05 | .925 | — | — | 0 |
| 2 | .175 | — | — | — | 0 |
| 8 | — | — | — | — | 0 |
| 32 | — | — | — | — | 0 |

At γ = 2 there was an overshoot but no loss of positivity. At γ = .5 both overshoot and loss of positivity occurred without any nonzero winding on sampled layers. These controls separate the three tests. They cannot exclude a turn between two readings. The exact kernel argument does protect every intervening segment for as long as its amplitude hypothesis holds.

Run `python run.py 151` from the repository root for the [inequalities](bounds.csv), [kernel coefficients](controls.csv) and [sampled histories](trials.csv). Run `python experiments/151-axis/check.py --details` for the independent arithmetic, symmetric-power expansion and all 18 velocity-update replays.
