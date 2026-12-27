# 301 · Can another wave bring back the remainder?

**Yes for odd or even, with one setting.** A second wave visits arrows around the ring. Each arrow sets a filter. When the wave comes back, compare it with a copy that stayed home. The sign gives parity if every true step around the ring changes direction by less than half a turn. The amount of signal left can be tiny.

The filters are extra equipment. A wave merely winding around the ring has no built-in lamp for odd or even. The model draws on [successive projections and geometric phase](https://arxiv.org/pdf/quant-ph/9903102#page=3), with the same distinction between a scalar wave and an extra two-component system as in [164](../164-spin/).

## Why the sign works

Each filter keeps a single direction in a space of two complex amplitudes. For the parity setting, the first component is a fixed reference and the second follows the local arrow. Give them equal power. Between two filters the surviving amplitude picks up half the change of angle, with a sign set by the direction of travel. It also shrinks by the cosine of half the change.

For three turns, the half angles add up to one and a half turns. The returning wave points backward. Four turns give two full turns, so it points forward. The cosine factors stay positive under the half-turn condition. Brightness alone cannot see the sign. Compare the powers after adding and subtracting the reference.

A large jump can destroy this rule. Even a resolved jump near half a turn can nearly erase the wave. Among all allowed steps with a fixed winding and number of sites, even turns from site to site retain the most amplitude.

## Why more filters can hurt

Suppose the original arrows all point the same way. Set each filter slightly wrong, alternately high and low by 1/16 radian, about 3.6°. Each transfer retains cos(1/16), about 99.8% of the amplitude. Multiply that small loss over 3,072 transfers and less than 0.25% of the original amplitude remains.

We also tried ten winding patterns at each size. The table counts parity readings that tolerate any final complex error up to .01. The initial wave has unit length.

| Filters | Exact angles | Alternating errors |
| ---: | ---: | ---: |
| 12 | 4/10 | 4/10 |
| 48 | 6/10 | 6/10 |
| 192 | 10/10 | 8/10 |
| 768 | 10/10 | 10/10 |
| 3,072 | 10/10 | 0/10 |

With 3,072 imperfect filters all ten signs were correct before the final error. Even the largest returning amplitude was below .0025. At twelve sites two of the exact-angle signals were too small for our numerical sign cutoff. With the alternating errors those two settings gave wrong signs. A step had crossed half a turn.

## What about the remainder after division by three?

Give the second component one third of the power. Compare the returned complex amplitude, conjugated to fix the sign convention, with three equally spaced directions. With enough accurately placed filters and a bound on how fast the original arrows turn, the nearest direction tells the remainder. The [error bound](PLAN.md#one-setting) works for any divisor q≥2 by assigning the second component a fraction 1/q.

**One third can fail even when every step is resolved.** On twelve sites take four turns in either direction. The steps are ±120°. Both readings equal 1/729 exactly. The remainders are one and two. The detector picks zero for both. Even a more elaborate decoder using that one complex number must fail on one of them.

## How many settings recover the answer exactly?

Suppose every step stays strictly below half a turn. Use only full complex readings at different fixed power fractions strictly between zero and one half. With N≥3 sites the exact minimum is **⌊N/2⌋ settings**, even for just one remainder. The special equal-power parity setting is excluded here. With one or two sites only zero winding fits the step condition.

The [proof](PLAN.md#how-many-exact-settings-suffice) packages the readings into one polynomial. Each complex measurement gives two values. Enough values recover all the individual steps, although their order is lost. With fewer settings, two rings with zero and one turn can agree exactly. We [checked examples](controls.csv) at every size from three to twelve. At twelve sites five complex readings agreed. A sixth separated that pair by less than 10⁻¹⁴. There is no uniform positive error allowance as steps approach half a turn.

Each setting requires a lap of N filters and a coherent reference. Reconstructing the polynomial and finding its roots requires more work. If all individual arrows are already available, a single pass adding the shorter signed steps gives the full winding under the same assumption. The instrument is interesting when only its final signal is retained.

## Reproduce

Run `python run.py 301` or `python -B experiments/301-projections/check.py --details`. The [driver](projections.py) applies two-component projections and reads four interference powers. The [checker](check.py) computes one scalar factor per step and verifies the polynomial pairs with exact fractions. The [planned predictions](PLAN.md#tests-and-rejection) passed.

In [contrast.csv](contrast.csv) each code string covers turns −4, 1, 4, 7, 13 with uniform turning, then the same counts with sin(3θ) added to the angle. S tolerates .01 and C only confirms the original decision. X is wrong. U and B flag numerical uncertainty at zero and at .01 respectively. The column `sufficient` counts guarantees from the prior bound alone. The column `short` counts trials with every actual step below half a turn in magnitude. In [controls.csv](controls.csv) j specifies perturbations ±2⁻ʲ and the last column gives the gap at the additional setting.
