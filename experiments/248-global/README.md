# 248 · One zero at the transition, for all time

**No other crossing accompanies the transition in [246](../246-critical/).**
At b=b★ and c=0 the continuous wave reaches zero exactly once, at x=0
near time 4.39213548. The winding changes from 0 to −1 and stays there.
This settles which crossings count for the entire ring, even for
sufficiently small departures from that launch.

Use x modulo 8π, θ=x/4 and the same wave

    u_tt + u_t/2 = u_xx + (1−|u|²)u,
    u(0,x)=1,       u_t(0,x)=i [2 sin θ + b sin(2θ) + c cos θ].

For b just above b★, increasing the cosine magnitude brings two
crossings together. Call the value of |c| at their merger the fold.
The [local result](../246-critical/README.md#when-the-cosine-removes-the-pair)
puts it at C(b−b★)³ᐟ²+O((b−b★)⁵ᐟ²) with 23.76<C<24.38.

| Nearby launch | Spacetime zeros | Windings in order |
|---|---|---|
| b≤b★ | One | 0 → −1 |
| b>b★, c=0 | A simultaneous pair, then the center | 0 → −2 → −1 |
| b>b★, nonzero cosine below the fold | Three at distinct times | 0 → −1 → −2 → −1 |
| b>b★, exactly at the fold | One simple, then one double | 0 → −1, unchanged across the double zero |
| b>b★, beyond the fold | One | 0 → −1 |

The table holds on some open neighborhood of (b★,0). The proof gives
no numerical size for this two-parameter neighborhood. Winding is
undefined at an instant with a zero. Each listed final winding persists.

## How to exclude a second crossing when the slope vanishes

Write u=R+iI. At the critical point I_x=0. Inside
4.375≤t≤4.40625 and 0≤x≤8 atan(1/64), the calculation proves
R_t<0, R_xx<0, I_xt<0 and I_xxx>0. Suppose R vanishes at x>0
there. The negative curvature and reflection about zero imply R(t,0)>0,
so this happens before the central event. Then I_x(t,0)>0 because
it decreases to zero at that event. The imaginary part starts from
zero at x=0, with I_xx(t,0)=0 and positive third derivative. Hence
I(t,x)>0, ruling out a common zero. Reflection covers negative x.

At the critical point the determinant is zero. A slight decrease of b
leaves the boundary of a small disk around the event free of zeros and
gives just one negative crossing inside. The signed count on this disk
therefore equals −1 also at the critical point. Likewise a double
zero at the fold has count zero, by shifting |c| slightly upward.

The [partition](boxes.csv) verified the patch signs on 49 rectangles
and excluded zero on 1,750 others. It left none unresolved. At time
13 the [energy upper bound](terminal.csv) was below .91355, passing
the .925 forecast and the .939 barrier for future zeros. Through
that time the region outside any small open neighborhood of the
critical event is compact. The field there stays a positive distance
from zero. This separation and the strict terminal energy bound persist
under sufficiently small changes in both launch parameters. Thus the
local count from 246 accounts for every event.

## A further deduction after the plan was fixed

For c=0 the calculation gives two explicit launches with different
complete histories, closer than 1.56·10⁻¹¹ in b. Use the endpoints
of the [246 interval](../246-critical/bounds.csv) exactly,

    b₋=1417222772598483450466776 / 2⁸⁰,
    b₊=1417222772617235794528420 / 2⁸⁰.

The first gives 0 → −1. The second gives 0 → −2 → −1.
To check that neither equals b★, use the rows s0 and A of 246
and its b₀, with subscripts lo and hi denoting the two stored bounds.
Direct division gives

    2⁸⁰ (b₀+s0_lo/A_hi−b₋) = 11741431851545418048440 / 338558366081045829617931,
    2⁸⁰ (b₊−b₀−s0_hi/A_lo) = 128200731701596339497436 / 167059955111662685834143.

Both are positive. The mean value enclosure in 246 therefore puts
b★ strictly between the endpoints.

Why can we go all the way to both endpoints? All the patch signs,
outside exclusions and energy comparisons above hold on this entire
closed interval at c=0. At positive x inside the patch, integration
from the axis gives R_x<0, I_t<0 and I_xx>0. At any off-axis zero,
strict convexity and I(t,0)=I(t,x)=0 force I_x(t,x)>0. Thus the signed
determinant R_t I_x−R_x I_t is negative. Any such event has a reflected
partner and the pair occurs earlier than the central one.

At time 13 the winding is constant over the closed interval by
continuity, hence −1. For b≠b★ every zero is simple and there can
only be finitely many by compactness. The central event in 246 is
negative below b★ and positive above it. The total signed count
forces respectively no extra zeros or exactly one pair.

## Checks

The exploratory [corner and energy measurements](PLAN.md#selection-and-pilot)
guided the patch and final time. The proof uses separate integer
residual checks and exact bounds between samples. As predicted, using
the broader 2⁻²⁶ initial error budget failed the energy error test on
step 157. The narrower budget from 246 passed through step 208.
The failure only concerns that estimate.

Run `python run.py 248` to regenerate. The result requires the
[246 replay](../246-critical/) and
`python -B experiments/248-global/check.py --replay --details`.
Omitting `--replay` accepts the stored polynomial and rectangle
summaries.

In [steps](steps.csv), divide upper and lower by 2¹⁶⁰, the integral
by 256·2²⁴⁰·lcm(1,…,49), and both energy error columns by 2¹²⁸.
Derivative estimates are exact fractions. In [boxes](boxes.csv)
part −1 is the patch. Parts 1 through 6 are its neighbors and 7 is
the later half-step. Part 0 is a full chart and step. Divide margin80
by 2⁸⁰ for a lower bound on the smallest certified margin in that row.
