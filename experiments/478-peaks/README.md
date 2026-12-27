# 478 · A tiny peak tells us how far to count

**One fixed camera can narrow an unknown count to two
consecutive integers.** Three further brightness
readings give the exact count. This works from a
million turns upward, with smooth errors in the initial
angle and independent errors in each clock setting.

It takes repeated launches of the same wave. The
[original search](PLAN.md) can require almost a trillion
readings at a trillion turns. A [later argument](#post-plan-a-faster-search)
reduces that upper bound to **87 readings** with
tighter clock tolerances.

## Why look a little early?

The wave starts at unit length with an inward push.
As it oscillates, damping reduces the brightness.
Undo that damping by multiplying the measured squared
length by exp(t/2). The very first return can then
rise slightly **above one**. The push brings that
peak forward in time.

Try candidate counts b starting at one million. For
each, set K=b/R with ring radius R=5/2. Look at

    t = π/K − 1/K².

Write Ĵ for the corrected reading. Stop when
**b²(Ĵ−1) exceeds two**. A much higher count n can
also complete a whole number of cycles by this time.
But its peak is too small to pass the test. The
[proof](PLAN.md#rule-out-all-large-multiples-first)
first rules out n/b≥1.9 by the peak height alone,
then rules out every b≤n−2 by the timing.

For b=n−1 or n the score is within .08 of

    R² [1 − π² ((n−b)/R + d)²],

where d is the local slope of the extra angle, in
physical distance. We have |d|≤1/4. So b=n always
works, and a negative slope can bring the first
success forward to n−1. Either way b≤n≤b+1.
Use [471](../471-early/) with upper count N=2b.
Its three evenly spaced cameras average away enough
of the unknown slope for exact rounding.

We use the [launch and smoothness assumptions of
457](../457-nodes/PLAN.md#what-to-look-for) and exact
processing. During the search allow absolute errors
of .01/b² in **both** raw brightness and time.
Correct for damping at the requested time, even
when the actual time differs. For the final three
readings allow .004/N in raw brightness, .004/N² in
time and .005 in physical position.

## What the checks show

Both calculations agreed on all [75 cases](tests.csv)
and [25 controls](controls.csv). All forecasts passed.
These are rigorous bounds from the wave expansion.
The tables check the last two candidates directly.
The proof excludes earlier candidates.

* Twenty cases definitely stop at n−1 and 54 at n.
  In the remaining case our bound straddles two.
  The count is still recoverable whichever trial
  passes first.
* At 1,000,001 turns and slope −.1375 the first
  score lies between 1.998916721 and 2.000166719
  with exact timing and readings. Moving the clock
  early and brightness up by their full allowances
  pushes the score above 2.03. Reversing both errors
  puts it below 1.97.
* Omitting the −1/K² adjustment yields only 15
  successes in 25 controls at b=n. Every perfectly
  uniform launch misses. At 1,000,001 turns the
  unadjusted score is within .001 of zero. Adjusting
  the time brings it within .001 of 6.25.

At n=10¹² the original bound is 999,999,000,004
readings. An absolute time error at most 2⁻⁹⁰
suffices at every stage of that search.

## Post-plan, a faster search

The following proof came after the forecasts. It
combines the peak test with the angle estimate
in [476](../476-triangle/). The times can go backward
or forward, so keep the same reproducible launch.
Use one exact position for the search, for example
angle zero. Keep the final three cameras as above.

1. At step j=0,1,… try t=2^(−20−j). Allow absolute
   time error 10⁻⁵t² and raw brightness error 10⁻⁵t.
   Normalize at nominal t, clip to [0,1] and take
   a=arccos√Ĵ.
2. If .19≤a≤.41, round R(a/t−1/a) to an integer q.
   Try the peak test above at **q−1, q, q+1** in
   order, skipping any candidate below one million.
   Use the peak test's own allowances at each b.
   Stop at the first success and finish with 471.
3. Otherwise, or if all tried candidates fail,
   halve t and continue.

Why can a misleading angle never send us past n?
Write k=n/R. If kt>.5, then any accepted angle
gives q≤.82n+.5<n, even if the reading is entirely
misleading. All candidates are at most n.

For kt≤.5 the angle estimate works. Use
[469's shifted phase](../469-movie/PLAN.md#why-these-ratios)

    Z(t) = kt + [ψ(x+t)−ψ(x−t)]/2 − c(t)/k,
    c(t) = −1+17t/32−3(1−exp(−t/2))/4.

At actual time τ, true normalized brightness differs
from cos²Z(τ) by at most 2/k². The clock changes Z by
at most (k+.25+17/(32k))10⁻⁵t² < .000006t.
Using nominal time to undo damping costs less than
.000001t since true normalized brightness is below
two and t<10⁻⁶. The raw reading error costs at most
1.001·10⁻⁵t. Since cos² has derivative bounded by
one, the clipped report differs from cos²Z(t) by
at most 2/k²+.0001t.

Here 0<Z(t)<.501. If a is in the window, or
.2≤kt≤.4, the inverse cosine-squared estimate of
[476](../476-triangle/PLAN.md#why-doubling-the-angle-can-fail)
gives

    |a−Z(t)| ≤ e = 3(2/k²+.0001t),
    |a−kt| ≤ e+t/4+1/k < .000003.

Indeed |Z(t)−kt|≤t/4+1/k, and either angle being
in [.185,.41] puts both in [.18,.42], where the
derivative magnitude exceeds 1/3. In particular
.2≤kt≤.4 always gets accepted.

For every accepted angle here kt>.18. The half
difference of ψ differs from td by at most t²/8.
Use |1+c(t)|≤17t/32 to obtain

    |a/t−1/a−k−d|
       ≤ e/t+t/8+17/(32k)+.000003/.18² < .0005.

Thus even before rounding the estimate is within
R(.25+.0005)<1 of n. The list contains n, and that
candidate will succeed before any larger one can be
tried. This proves in both regimes that the first
success is at n−1 or n.

At t₀=2⁻²⁰ we have kt₀>.38. Halving therefore reaches
the guaranteed interval by step

    L = max(0, ⌈log₂(n t₀)⌉).

There are at most 4(L+1)+3 readings. Every halving
step used has t≥.2/k=.5/n, so an absolute clock
error at most 1/(400000 n²) suffices throughout.
At n=10¹² this gives L=20, hence 87 readings and a
sufficient clock bound of 2⁻⁹⁹. These are bounds
on the cost for a given input. Each request sets
its own tolerance without knowing n. Neither the
number of readings nor the needed precision is
bounded uniformly over all inputs, consistent with
[474](../474-aliases/).

## Replay the original checks

    python run.py 478
    python -B experiments/478-peaks/check.py --details
