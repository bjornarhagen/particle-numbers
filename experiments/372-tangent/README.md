# 372 · A kick with zero linear projection

**Reversing an entire kick can leave the
outcome unchanged. Reversing just its
translation can cost the wave its turn.**

Start at the stationary [one-turn dip Q](../355-dip/)
on the ring of length 8π. Give it a small
velocity ε times one of the directions below,
with ε positive and any fixed damping γ>0.

| Direction, with either overall sign | Outcome for sufficiently small ε |
| --- | --- |
| iQ+Q′ | One turn forever, no zero |
| iQ−Q′ | A zero, then eventually no turns |

The same answers hold if we change the shape
to Q plus that velocity field and start at
rest. The shape change here goes along a
straight line. An exact rotation and shift
of Q at rest stays stationary.

## Why does the direction matter?

The field iQ turns every arrow in place. The
field Q′ moves the profile along the ring.
Both are tangent to changes that leave a dip
stationary. Neither puts any initial motion
into the [growing direction of 366](../366-escape/).
The linear test there gives zero.

The wave equation also contains products of
the changes. They feed the growing motion
at order ε². The [first surviving term](PLAN.md#the-first-surviving-term)
is a quadratic in the relative translation
s of the kick iQ+sQ′. Reversing the whole
velocity leaves the products unchanged.

For an inward result the time τ to the first
zero anywhere on the ring satisfies

    τ = (2/λ) log(1/ε) + O(1).

Here log is natural and λ is the same growth
rate as in [369](../369-mode/). Starting at
order ε² doubles the leading delay coefficient.
The [proof](PLAN.md#wait-until-the-quadratic-effect-is-visible)
tracks the wave until this contribution is large
enough to apply 366. We have no numerical bound
on the remaining error in τ or on how small ε
must be.

## Which mixtures lose the turn?

Two numbers z₁,z₂ mark the transitions. For a
fixed slope s, a sufficiently small pure kick
loses the turn if −z₂<s<−z₁. It keeps the
turn for slopes strictly outside this interval
and away from the endpoints. We leave equality
open.

| Transition | Lower bound | Upper bound |
| --- | ---: | ---: |
| z₁ | .071681 | .071751 |
| z₂ | 11.373552 | 11.384579 |

The [bounds](thresholds.csv) use the line
profile from 369, with an error estimate
across the join of the ring. A pure phase
kick or a pure translation keeps its turn.

For a known mixture v=r iQ+t Q′ we can
[recover the coefficients](PLAN.md#which-velocity-was-given)
from two signed measurements. Integrate
the dot product of the velocity with iQ
and then with Q′. The known inner products
of those directions give a two-by-two linear
system for r and t. Take s=t/r when r≠0.
An extra kick in the growing direction can
escape both measurements. The guarantee
requires control of any such extra motion.

## What if the slope is uncertain?

We tested all 513 slopes m/16 from −16 to 16.
For the second test use damping 1/2. Allow an
error up to .01 in the leading slope and an
arbitrary extra change in the initial shape
and velocity of [state norm](../366-escape/PLAN.md#predictions)
at most ε²/32. Use either overall sign and
either pure shape or pure velocity change.

| Test | Keep | Lose | Undecided |
| --- | ---: | ---: | ---: |
| Exact launch | 332 | 180 | 1 |
| With errors | 323 | 172 | 18 |

For example, m=−182 gives s=−11.375. The
[exact-launch test](directions.csv) leaves
it undecided because 11.375 lies inside our
bracket for z₂. **Undecided means the bound
lacks enough information.** It gives no
evidence of two outcomes for that one kick.
At s=0 the exact test gives survival, while
the [error allowance](PLAN.md#how-much-error-can-we-allow)
leaves it undecided.

## The checks

Run `python run.py 372` or
`python -B experiments/372-tangent/check.py --details`.
The [driver](tangent.py) brackets square
roots and splits the slope range at zero.
The [checker](check.py) uses quadratic signs
at adjacent millionths for the transitions
and all eight corners of the coefficient
box for the slopes. In the direction table
1 means survival, −1 loss and 0 undecided.
All predictions passed. These checks test
the estimates used in the [proof](PLAN.md).
