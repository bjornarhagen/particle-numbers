# 323 · Which side gets the instant of change?

**At the exact instant when the set of possible windings
changes, the larger set is still possible.** This holds
at all six changes near the four boundaries of the
[fixed timing map](../316-boundary/) in every sufficiently
late cycle. Two of the boundaries each have **two** changes.
The short interval between them allows every integer from
−1 up, with one endpoint included and the other excluded.

## Read the changes in time order

At time T put θ=(2π+T)/4 modulo 2π. The two roots in
[320](../320-moving/) are a≈1.365125 and b≈2.496645
radians. The first column identifies which boundary we
are near. The changes occur a little before or after the
exact boundary time, and get closer in each cycle.

| Nearby boundary | When the change occurs | Just before | At the change | Just after |
| --- | --- | --- | --- | --- |
| a | Before, first change | All | All | ≥−1 |
| a | Before, second change | ≥−1 | ≥−1 | −1, 0, +1 |
| b | Before, first change | −1, 0, +1 | ≥−1 | ≥−1 |
| b | Before, second change | ≥−1 | All | All |
| a+π | After | All | All | ≤−1 |
| b+π | After | ≤−1 | All | All |

“All” means every integer. Each answer can use a different
launch. At any of these times a launch can also put an arrow
tip exactly at zero, leaving winding undefined.

Use the damped ring of length 8π from [293](../293-forecast/).
Start with all arrows pointing right and vertical speed

    2 sin(x/4) + sin(x/2) + P_x(x).

Keep all launch coefficients through any fixed finite
index d≥2 unchanged. Choose the time first. Then allow
smooth real periodic P under any sufficiently small positive
ceiling on the cube root of the mean of |P|³, at most 2⁻⁴².
That ceiling can depend on the time. There is no peak limit.
Each launch eventually keeps −1.

## Why does the larger set win?

Follow the arrow tips around the ring. Two incoming pulses
can make an extra loop if they can move the tip one way
below zero and back the other way above zero. The original
wave determines the horizontal slope for each choice of
the two pulse heights.

At a change the slope test can just touch zero. For example,
when the three-count restriction begins near a, the smallest
predicted slope at the upper crossing is exactly zero. To
make an extra counterclockwise loop we want a negative slope
above zero.

First add a very small sine wave to P. Its frequency can
exceed every launch frequency we have decided to keep.
The largest direct changes to the slope test cancel at
contact. A smaller effect survives because the sine wave
changes the original field along the incoming path. Two
independent calculations bounded the signed integral W
that determines this effect.

| Root | Lower bound for W | Upper bound for W |
| --- | ---: | ---: |
| a | 0.811970 | 0.812076 |
| b | 0.384707 | 0.384809 |

Both values are strictly positive. We can choose the sign
of the sine to move the slope in the needed direction.
Then we can use the pulses in [299](../299-transient/) to
add any finite number of loops. The [proof](PLAN.md)
also gives the exclusions for arbitrarily sharp peaks.

## How close is the limiting prediction?

Let q measure the contribution of one pulse's squared
height to horizontal slope, as defined in the proof.
Near a or b the extra interval is exactly 0<q≤P₀(T).
At the opposite boundaries all integers are possible
for q≥P₁(T), and only negative integers below that.

| Root | Limiting value of P₀ | Limiting value of P₁ |
| --- | --- | --- |
| a | 11.892788 to 11.908965 | −3.765267 to −3.762884 |
| b | 4.683780 to 4.693922 | −2.459985 to −2.457605 |

Both thresholds approach their limits **from above**
near the changes. At the exact limiting value of P₁
only negative integers occur. At the actual P₁ every
integer occurs. In time the difference between those two
readings shrinks roughly like exp(−0.409T). The interval
of windings ≥−1 shrinks more slowly, like exp(−0.25T).
Neither rounded angles nor these rates locate the changes
exactly. The proof gives no numerical first cycle.

## Replay

Run `python run.py 323` and
`python -B experiments/323-transition/check.py --details`.
The two programs independently integrate the weighted
product using the [trajectory checks of 320](../320-moving/#check-the-calculation).
The [threshold table](thresholds.csv) gives outward bounds
in millionths, including the two positive shift coefficients
in the proof. All predictions passed.

The [30 controls](regimes.csv) check the algebra and the
choice of rule using artificial coefficients. They do not
simulate the fine pulses or measure a change in a new wave.
The equalities require the first-variation argument in the
proof as well as the bounds on W.
