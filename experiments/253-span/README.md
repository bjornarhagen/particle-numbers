# 253 · A whole interval of one and three crossings

**The continuous wave has exactly one crossing on the lower side
of the transition and exactly three on the upper side.** This count
covers the entire ring for all time, for every b in the closed interval

    164969131086693 / 2⁴⁷ ≤ b ≤ 165003759260517 / 2⁴⁷.

It includes [1.17218,1.17242]. Use x modulo 8π, θ=x/4 and

    u_tt+u_t/2=u_xx+(1−|u|²)u,
    u(0,x)=1,      u_t(0,x)=i[2 sin θ+b sin(2θ)].

The critical value satisfies 1.17229920116<b★<1.17229920118
by [246](../246-critical/). The count at equality is one.

| Launch | Zeros in time order | Winding |
|---|---|---|
| b<b★ | One at x=0 | 0 → −1 |
| b=b★ | One at x=0 with cubic contact in position | 0 → −1 |
| b>b★ | Two at opposite positions together, then one at x=0 | 0 → −2 → −1 |

Winding is undefined at each crossing time. The last value persists.
The new interval is more than 15 million times as wide as the b★
enclosure used for the [endpoint argument in 248](../248-global/README.md#a-further-deduction-after-the-plan-was-fixed).

## A finite gap between the events

Both b★−2⁻¹³ and b★+2⁻¹³ are inside the interval, each more than
9.53·10⁻⁷ from its nearer endpoint even allowing the full uncertainty
in b★. The first launch has only the central crossing. At the second,
write y=tan(x/8) near the center. The [sign tests](tests.csv) give

    .0075 < y of the positive crossing < .009,
    4.3885 < time of the pair < 4.3898,
    4.39184 < time of the center < 4.39185.

Thus the time from the pair to the center lies strictly between
51/25000 and 67/20000, or **.00204 and .00335**. The numerical
measurements of [244](../244-cusp/) guided these tests. There was
no additional pilot.

Write u=A+iB. On the interval of positive y above, A decreases
with time and position. Each position reaches A=0 once in the
tested patch. On the left edge, B is already below −6.5·10⁻⁷
while A is positive. On the right edge, B is still above
7.7·10⁻⁷ when A is negative. Since B decreases with time there,
its value at A=0 has opposite signs at the two edges. This locates
the positive crossing between them.

## Why three trajectories suffice

Compute polynomial waves at the two endpoints and midpoint. At each
time and position use a quadratic in b through the three waves.
The initial data are exact for every b. The equation has a cubic
term, so interpolating the residuals alone would miss powers through
degree six in b. The [calculation](PLAN.md#interpolate-the-launch-then-test-its-full-residual)
bounds each missing term, then propagates the errors to the field
and its derivatives. A control using just the two endpoint waves and
linear interpolation first exceeded the error limit 1/4096 on step
133. The quadratic bounds passed through step 208.

The [partition](boxes.csv) verified derivative signs on 52 rectangles
and excluded zeros on 1,758 others, with none unresolved. At time 13
the energy is below .90448, below the .939 barrier for any later zero.
These checks repeat the argument of 248 with new bounds throughout.

Inside the patch A_t, B_xt and A_xx are negative, and B_xxx is positive.
Reflection keeps B zero on the axis. The [slope estimate](PLAN.md#the-patch-and-its-complement)
and the local result of 246 give B_x positive at the central crossing
below b★ and negative above. At equality the slope vanishes. Any
off-axis event at equality would have to occur earlier, when B_x on
the axis is positive. Since B_xx starts at zero there and increases
with x, this rules out such a zero at b★.

The single critical crossing has signed count −1 by 246. Continuity in
b keeps the winding at time 13 equal to −1. For b≠b★ the central
crossing has sign given by A_t B_x. At any off-axis crossing on the
positive side, B is strictly convex from the axis to that position.
Thus B_x>0 there. Also A_x<0 and B_t<0, so A_t B_x−A_x B_t<0.
Reflection gives the same sign at its partner. The total signed count
of −1 now forces the table above.

## Scope and checks

This interval requires zero cosine amplitude. The [nearby result
for a cosine](../248-global/) gives no explicit range. The finite
gap test leaves open the more precise error predictions and the
finite launches beside the fold in 244.

Run `python run.py 253` to regenerate. Require the full 246 replay
and `python -B experiments/253-span/check.py --replay --details`.
Without `--replay` the check accepts the stored polynomial, point
and rectangle summaries.

In [steps](steps.csv) divide upper and lower by 2¹⁶⁰ and the three
I columns by 256·2²⁴⁰·lcm(1,…,49). Other bounds are exact fractions.
In [boxes](boxes.csv) part −1 is the patch. Divide margin80 by 2⁸⁰.
In [tests](tests.csv) divide J_scaled by 16·2³²⁰ and root80 by 2⁸⁰.
Blank pass flags mark intermediate quantities.
