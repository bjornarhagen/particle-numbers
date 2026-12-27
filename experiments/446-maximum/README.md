# 446 · A single early maximum

**The second arrow turns around
only once through time 7.** At
equal weights its length reaches
a maximum near time 3.80014. It
returns to its original positive
length about 2.144 time units
later. The later loss of a turn
in [443](../443-equal/) is a
separate event.

## How well do the two rates predict it?

Here are outward bounds from
[windows.csv](windows.csv).
Time zero is the cut in [440](../440-midpoint/).
The linear column uses the two
growing motions alone. The last
column bounds the absolute error
of that forecast for the complete
nonlinear wave.

| Event or duration | Nonlinear interval | Linear estimate, rounded | Error below |
| --- | --- | ---: | ---: |
| Maximum | 3.800126 to 3.800145 | 3.80013552 | .00000946 |
| Return | 5.943954 to 5.943983 | 5.94396864 | .00001374 |
| Delay | 2.143810 to 2.143857 | 2.14383312 | .00002319 |

The maximum gain over the original
length is between 6.78518·10⁻⁸
and 6.78522·10⁻⁸. This is a tiny
movement even while the arrow
at the opposite site grows visibly.

**Two sharper forecasts missed.**
All three timing bounds passed
the planned .0002 tolerance for
each event and .0004 for their
difference. At the additional
.00001 tolerance only the maximum
time passed. For the return we
accumulated velocity errors over
nearly six time units. For the
delay we added the two time
uncertainties. Those bounds still
allow errors above .00001. The
linear estimates also lie inside
all three nonlinear intervals,
so the actual errors could be
smaller.

## Why the maximum is unique

[443's velocity check](../443-equal/PLAN.md#first-seven-time-units)
gave growth through 3.75 and
decrease from 4 through 7. A
small velocity error alone leaves
room for several rapid reversals
in between. Here we bound the
acceleration throughout that gap.
The arrow is real and positive at
the second dip, so its signed
reading is its length.

The earlier velocity comparison
bounded the **sum of absolute
coefficient errors** on each
step. Its polynomial has degree
at most 17 in a time variable
running eight times as fast as
the physical clock. Differentiating
the comparison therefore costs at
most 136 times that error. We also
[track a spatial derivative](PLAN.md#start-one-more-derivative-in-the-remote-past)
of the wave error from the remote
past and use the equation to pass
from the polynomial acceleration
to the real one.

On steps 31 and 32 of [curvature.csv](curvature.csv)
the combined error is below
1.82·10⁻¹¹. Throughout the gap
the acceleration lies strictly
between −2·10⁻⁸ and −1.3·10⁻⁸.
Thus the velocity decreases
through zero exactly once.

This result concerns the complete
wave of 440 through time 7. We
leave later extrema and the effect
of finite launch errors on their
number open.

## Check the calculations

Both routes use [427's rates](../427-drift/coefficients.csv)
and [443's steps](../443-equal/steps.csv).
The proof requires 440's checks
and the full replay of 443. The
[driver](maximum.py) and [checker](check.py)
agree on all 56 steps and four
intervals, including the two
misses. From the repository root

    python3 -B experiments/446-maximum/check.py --details

shows the acceleration and timing
allowances. The default check also
verifies every entry.
