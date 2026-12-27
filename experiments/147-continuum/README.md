# 147 · Two zero windings can produce a permanent nonzero winding

**A continuum ring can start with zero winding in both the field and the velocity, pass through zero and end with two permanent turns.** Reflecting the velocity within one of two intervals changes the result to zero. Reflecting both gives −2. None of these flips changes the initial speed at any point.

This is an engineered example. We still use the damped nonlinear wave equation on a ring of length 216. We changed the damping to 160 and supplied complex velocities. The earlier binary launches such as [133](../133-mesh/) used much weaker damping and a velocity entirely along the imaginary axis. Their continuum winding remains open.

## Where the orientation came from

Place two intervals of width 96 anywhere on the ring, with disjoint interiors. On either interval let s run from 0 to 1, set σ to −1, 0 or +1 and define

    F(s) = 35s⁴−84s⁵+70s⁶−20s⁷,
    T = exp(2πi σ F(s)).

Outside the intervals put T = 1. T traces a unit circle once in each active interval. Give the ring the initial data

    field       u(0)   = 1,
    velocity    u_t(0) = 160 (T−1.01).

The velocity lives entirely in the left half-plane, so it makes zero turns around the origin. **It winds around a different point, −161.6.** Subtracting that center and dividing by 160 recovers T. The initial winding about zero discards that information.

Changing σ to −σ reverses the order of values on the interval because F(1−s) = 1−F(s). It also conjugates the velocity there. Thus the initial speed at each point, the whole distribution of complex velocity values, the total energy and the zero total charge survive the change. The distribution statement on sampled grids uses reflection-aligned samples. The winding guarantee below works at any uniform sampling offset.

| Interval orientations | Initial field winding | Initial velocity winding | Permanent winding |
|---|---:|---:|---:|
| + and + | 0 | 0 | +2 |
| + and − | 0 | 0 | 0 |
| − and − | 0 | 0 | −2 |
| + and inactive | 0 | 0 | +1 |

## Why the wave reaches the target

The theorem covers **every** such placement and choice of orientations. Write γ = 160, a = 1.01 and τ = 12/γ = .075. The [plan and derivation](PLAN.md) gives the inequalities in detail. Start by suppressing spatial differences and the nonlinear force. The remaining damped motion is

    w(t) = 1 + (1−exp(−γt))(T−a).

At τ it is close to T because the initial value 1 almost cancels a. To check that this survives the actual dynamics, let e = u−w and G = (‖e_t‖²+‖e_x‖²)/2. The error starts at zero. Pair its equation with e_t, integrate over space and complete the square against damping. This gives

    G′ ≤ ‖(1−|u|²)u + w_xx‖² / (4γ).

The force and curvature together stay below .43 as long as |u| ≤ 1.1. Until τ this bounds G by .0048 and the pointwise error by .066. Since |w| ≤ 1.01, the field cannot reach the assumed boundary of 1.1. At τ the field is within .078 of T everywhere. Straight interpolation between the two curves avoids zero, so they have the same winding. In particular a nonzero result requires at least one zero between the start and τ.

To protect that result, the gradient energy of T is below .672 by direct integration of F′². The free kinetic cost at τ is below .0012. Adding the error in the combined velocity and derivative norm and allowing for the potential gives

    E(τ) < (.821+.07)² + (2.1 × .19/2)² < .84.

The energy can only decrease. A spatial profile with a zero costs more than .88 by the [radial bound](../138-refine/README.md#why-the-winding-can-survive-for-all-future-times). This proves permanence. The argument uses the initial data rather than assuming a numerical trajectory reaches a valid late checkpoint.

## Which grids must agree?

For the original centered update take h ≤ 1/8 dividing 216, 0 < d ≤ 1/2560 and d/h ≤ .8. Use exact arithmetic and the initial layers in the [plan](PLAN.md#an-explicit-family-of-grids). From step n = ceil(τ/d)+1 onward the winding is σ₁+σ₂. This is a sufficient grid range. No lower bound on d is needed.

Here the free displacement factor is (1−g²)(1−ρⁿ) with g = γd/2 and ρ = (1−g)/(1+g). The discrete error ledger D controls both the time difference v and the spatial gradient of the midpoint. To recover the current gradient, put c = d/h. Its norm is at most A+cB where A is the midpoint gradient norm and B the velocity error norm. Then

    A+cB ≤ √(A²+(1−c²)B²) / √(1−c²) ≤ √(2D/.36).

The first inequality is Cauchy–Schwarz. Since D vanishes on a common constant shift of both layers, √D is a seminorm there. The bound on displacement also uses the known initial data and the sum of velocity increments. These estimates give the same .84 upper bound on the actual half-step energy at n. The [115 induction](../115-protect/PLAN.md#why-the-small-energy-defects-cannot-add-up-indefinitely) keeps each subsequent midpoint polygon below .88 in spatial energy and each time segment within .02 of its midpoint. Reaching radius .02 already costs over .88, so the interpolated evolution cannot vanish.

The step restriction matters. For γd = 2 the coefficient of the old layer vanishes, the field stays exactly at 1 and even two positive intervals give zero turns. The formula for the prescribed older layer still gives the intended centered velocity at time zero.

## Numerical audit

The first numerical check stopped on an invalid division in the chord diagnostic. A nonzero edge in an almost constant region can have a squared length that rounds to zero. The earlier code divided by that square even when the numerator also rounded to zero. The revised calculation projects onto the unit tangent and clips the distance to the edge length. The checker computes perpendicular distances using the edge vector directly. Synthetic edges of lengths 10⁻²⁰⁰ and the smallest positive binary64 value reproduced the underflow in the square and passed the revised test. No score from the failed run was retained. The 10⁻⁸ comparison tolerance, forecasts and wave updates are unchanged.

After this repair all 72 launches in the guaranteed range gave the predicted integer. The smallest chord radius was .9900175, the largest half-step energy was .684816 and the maximum discrepancy from the free motion was below .000026. The five outcomes −2, −1, 0, +1, +2 occurred 8, 16, 24, 16, 8 times respectively. The largest absolute residual of the theoretically zero input charge was below 4.3 × 10⁻¹².

The separate forecast outside the guaranteed range also passed all 14 cases. With two positive packets, dropping the decaying term in the free motion places the reference circle through zero at γd = 2√(1.01/2.01), about 1.4177. On both meshes the computed winding at the checkpoint was +2 for 1.417 and zero for 1.418. At the latter value the minimum chord radius was only about .00041 to .00043. The energy was about 8.99 at both values, far above the protection threshold. These checks locate a numerical change in the integer at the specified step. They provide no all-time forecast there.

Run `python run.py 147` from the repository root to regenerate the [continuum inequalities](bounds.csv), [grid inequalities](grid.csv) and [finite comparisons](trials.csv). Run `python experiments/147-continuum/check.py --details` to check all 32 rational inequalities and independently replay the 86 launches.
