# 269 · Two approximations miss the count on opposite sides

**At a fixed launch from [244](../244-cusp/), two crossings
disappear when the cosine magnitude crosses a threshold between
.0000323518 and .0000323522.** The leading cubic puts that threshold
too high. Its first correction puts it slightly too low.

Use x modulo 8π, θ=x/4 and the continuous wave

    u_tt+u_t/2 = u_xx+(1−|u|²)u,
    u(0,x)=1,    u_t(0,x)=i[2 sin θ+b sin(2θ)+c cos θ].

Take **b=1.1724212688859552** as an exact decimal. Vary |c| from
0 through .0000325. The following counts concern all positions
on the ring and all times from launch onward. Winding is undefined
at a zero. Arrows compare the values between successive event times.

| Cosine magnitude | Spacetime zeros | Winding |
|---|---:|---|
| Zero | 3 | 0 → −2 → −1 |
| Positive and below the threshold | 3 | 0 → −1 → −2 → −1 |
| Exactly at the threshold | 2 | 0 → −1 → −1 |
| Above it, through .0000325 | 1 | 0 → −1 |

At the threshold the last two crossings coalesce into a double
zero with no net change in winding. This is the **fold**.

## Compare the predictions

Let μ=b−b★, with b★ the exact [critical amplitude](../246-critical/).
Take C and κ from [257](../257-correction/). In units of 10⁻⁶
for the cosine magnitude, the [bounds](bounds.csv) give

| Fold calculation | Strict bounds in these units |
|---|---:|
| Leading, C μ³ᐟ² | 32.465067 to 32.465075 |
| First correction, C μ³ᐟ²(1+κ μ) | 32.350798 to 32.350806 |
| Continuous wave | 32.3518 to 32.3522 |

At **32.3510** the first correction already predicts just one
crossing. The wave still has three. At **32.354** the leading
rule still predicts three. The wave has one. The corrected estimate
is much closer, but the remaining shift can still change an integer
answer.

The two flanking launches from 244 at 32.3289776174654 and
32.37468751146187 gave three and one respectively as observed
numerically. The launch at 32.46610729945481 gave one.

Write ρ=|c|/(C μ³ᐟ²). The two [257 predictions](../257-correction/)
also hold at this finite b. There are three crossings at ρ=1−30μ
and only one throughout 1−28μ≤ρ<1. At the actual fold

    28.4808 < (1−ρ)/μ < 28.5834.

This includes the estimate 28.53 in the original coordinates
of 244. Inserting the interpolated cosine from 244 directly into
the newer scale instead gave about 28.27. The critical b in that
numerical calculation differed from the true b★ by about 2.6·10⁻⁹.
This matters when looking at a small correction. The actual μ here
lies between .00012206770 and .00012206773, slightly below the
nominal 1/8192. The result supports accounting for the location of
the numerical transition. It gives no general bound on the error
of the asymptotic law as b varies.

## How to find the fold without resolving two nearby roots

Write u=R+iI. All possible zeros lie in a small patch near x=0
between t=4.375 and 4.40625. At every position there the real
part crosses zero exactly once, at t=τ. Plot the height q=I at
that time against x. Its third derivative is positive. Tests on
its slope give one maximum and one minimum. The minimum stays
negative for c≥0. The maximum decreases strictly as c grows.
Reflection supplies the result for c<0.

Near the maximum, q″<−.001. At the single position
tan(x/8)=−.0048093 we have a lower bound q and an upper bound
q+500q′² on the peak by the tangent parabola in physical x.
At the tighter lower test c=.0000323518, q>1.45·10⁻¹¹. At the
upper test c=.0000323522 the upper bound is below −6.76·10⁻¹².
Thus the peak crosses zero just once between them.

The signed determinant at a root is R_t q′ with R_t negative.
The two outer roots are negative events, the middle one positive.
The [event-time proof](PLAN.md#from-these-tests-to-the-full-counts)
uses the derivative in c at the outer events. They start together
and then move in opposite directions in time. Strict concavity
of R in position keeps the middle event last, even close to c=0.

## Computation and checks

The calculation keeps cubic dependence on c through step 71.
The [estimated error](steps.csv) in the field there is at most
5Y<2.63·10⁻¹⁴. After the event it keeps linear dependence and
adds the discarded terms to the error at the join. The
[rectangle tests](boxes.csv) gave 1,756 exclusions and 38
patch rectangles with no unresolved region through t=13. The
terminal energy bound was below .90438. The [156 energy
barrier](../156-persist/) excludes all later zeros.

Earlier 244 data guided the test positions and all four threshold
intervals. Cost estimates used older coefficient sums as proxies.
No new wave was computed to set the targets. The first run was
stopped after step 32, before recording results. Review caught a
factor of two in the norm conversion adapted from 253. Here the
coefficients have units 1/S instead of 1/(2S). We corrected the
squared-norm denominator from 64S² to 16S² and added a known
single-mode check. The independent norm calculation uses physical
units directly. We also corrected the checker's file lookup for
running from the repository. The corrected driver met every target.

Run `python run.py 269` and
`python -B experiments/269-asymmetric/check.py --replay --details`.
The full replay checks complete polynomial residuals, joins,
errors, rectangle decisions and probe values. Without `--replay`
it accepts the polynomial, rectangle and probe summaries. The
comparisons in scaled coordinates additionally require the full
checks of 246 and 257.

In the steps table divide upper and lower by 2¹⁶⁰ and the I
columns by 256·2²⁴⁰·lcm(1,…,49). The other bounds are exact
fractions. Rectangle margins are rounded down in units of 2⁻⁸⁰.
The bounds table uses the bracket endpoints in the order of
[the plan](PLAN.md#forecasts), labelled test0 through test7.
Test8 is the additional 244 launch. A blank pass field indicates
an intermediate quantity.
