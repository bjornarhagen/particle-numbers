# 434 · A finite preparation time that works

**Every preparation time T≥94 works**
for the two settings and error bounds
below. At .45 both turns survive.
At .55 one survives. This gives a
finite way to bracket a switch in
the [two-dip wave of 430](../430-bracket/).

The guarantee needs extreme accuracy.
It assumes exact evolution after
launch. The allowed error in preparing
the field and velocity is far smaller
than the ordinary rounding scale of
a double-precision number near one.

## What to prepare

Use [equation (1)](PLAN.md#launch-and-claims)
on the 16π ring. Start T−log(16)/λ
time units before [429's observation](../429-weights/).
Add the shared growing motion with
amplitude (1−a) exp(−λT) and the
alternating one with amplitude
a exp(−ΛT). Here λ and Λ are the
exact growth rates, both about .46645,
with Λ slightly larger.

Two errors can be present together.

* **Setting.** Choose a within 2⁻⁵⁷
  of .45 or .55. This changes the
  amplitudes of both specified motions.
* **Field and velocity.** After setting
  those amplitudes, allow any additional
  launch error of norm at most
  2⁻⁵⁰ exp(−ΛT) in [the norm Y](PLAN.md#launch-and-claims).
  This includes any error constructing
  the stationary wave and its modes.
  At T=94 the allowed radius lies
  between 2⁻¹¹⁴ and 2⁻¹¹³. The
  tolerance shrinks as T grows.

From the launch to the observation
the wave keeps both turns. By 20
time units after the observation
the count is permanent at either
setting. The .55 wave has passed
through zero at least once by then.
These conclusions work even for
errors that break reflection symmetry.

To count actual switches, keep the
reflection of the original wave
and let the additional error depend
analytically on a, within the stated
bound throughout [.45,.55]. For
each fixed T the [bracket argument](PLAN.md#why-the-bracket-holds-on-each-perturbed-curve)
then applies. In particular there
is a switch strictly between the
two protected neighborhoods.
Uniqueness and its exact position
remain open.

## Where 94 comes from

[430](../430-bracket/) proved both
outcomes for a whole ball of states
around each saved wave at observation
time. We bound the difference from
those states. The [comparison norm](PLAN.md#a-norm-with-the-exact-linear-growth-rate)
keeps the exact fastest linear rate.
Following a change of weight separately
prevents charging the slower mode the
faster rate all the way from launch.

The main test used T=96. The
[additional budget test](PLAN.md#check-the-costs-separately)
in (9) applies the same inequalities
to other times. Here are its bounds
for the pair of tolerances above.
The target is 2⁻⁴⁵, about
2.8422·10⁻¹⁴.

| T | Upper error bound at the observation, rounded up | Fits the target |
| ---: | ---: | --- |
| 93 | 2.9238·10⁻¹⁴ | No |
| 94 | 2.7849·10⁻¹⁴ | Yes |
| 96 | 2.6430·10⁻¹⁴ | Yes |

The bound decreases continuously
with T. This proves sufficiency
starting at 94. At 93 the estimate
leaves the question open. We have
no minimality result.

## Why the faster rate matters

Allow instead a radius of 13 exp(−ΛT).
By changing only the alternating
coefficient we can [erase all the
switches](PLAN.md#why-the-faster-rate-is-unavoidable-for-field-errors)
in [.45,.55]. Each corrected launch
is exactly a .45 launch with a
slightly longer or equal preparation.
All keep two turns. Thus the rate
in the error radius matters, even
though the constants in the sufficient
and failing bounds are far apart.

The two exponential scales themselves
differ by a factor of two only after
about four million time units. The
[radii table](radii.csv) compares
their negative base-two logarithms.
These are measures of size in a
state norm. They do not count the
bits needed by a particular solver.

The [generator](finite.py) and
[checker](check.py) agreed on all 936 [budgets](budgets.csv)
and 28 scale rows. The sufficient
test passed on 522 budgets. Every
forecast passed. Use
`python3 -B experiments/434-finite/check.py --details`
from the project root for the
independent arithmetic checks.
The dynamical conclusions use the
verified [starting data](../429-weights/)
and [full replay](../430-bracket/)
of both continuations.
