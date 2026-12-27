# 327 · Can one clock give any answer you choose?

**At tick 1,937 the arrow says yes for 2, 3, 5 and 7.
At tick 2,272 it reverses all six answers for 2 through 7.**
The same wave can show any of the 64 possible patterns.
Choosing the answers tells us which time to use.

| Hidden count | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | --- | --- | --- | --- | --- | --- |
| Tick 1,937 | Yes | Yes | No | Yes | No | Yes |
| Tick 2,272 | No | No | Yes | No | Yes | No |

Launch a pure wave with the hidden number of turns. Look at
the starting point at one shared time, whichever count was
chosen. The arrow starts pointing right. Read the right half
of the circle as yes and the left half as no. For each tick
in this table every arrow lies within 45° of its target.
Even 22.5° of reading error leaves room to spare.

The experiment uses the finite-radius movie of
[305](../305-movies/) at a radius just over 1.110001.
One tick is the time the corresponding quadratic movie takes
to repeat. The finite-radius movie keeps slipping out of
step with it. At this particular radius, over a long enough
wait, the arrows for any finite list of distinct counts
visit every open combination of directions. The
[proof](PLAN.md#one-time-can-encode-an-entire-list)
uses one exact radius in [1,2] for all lists.

## What does the time cost?

We supplied the answers, searched for a time, then used
that time to read the answer in one look. The clock setting
stores the information. The method offers no shortcut for
finding the original answers.

We [checked 131,072 ticks](times.csv) starting at zero.
Each entry gives the first hit and total hits. P means yes
and C means no.

| Counts | Patterns hit | First hit for the primes | Latest first hit seen |
| --- | ---: | ---: | ---: |
| 2 through 7 | 64 of 64 | 1,937 | 26,353 |
| 2 through 9 | 210 of 256 | 7,045 | 129,635 |

With eight counts only two ticks in the search gave the
prime pattern. Its reverse never appeared in that window.
For a list of length L the long-run fraction of ticks that
give any *one* chosen pattern is 1/4^L. This gives no
deadline for its first appearance.

At tick 1,937, through count 7, absolute errors of at most
1/1,792 tick and 1/3,472,896 in the radius suffice together
with the reading error above. For this code the allowable
range of radii typically gets very narrow. To keep the
largest count n≥4 inside its 45° target throughout a
connected interval of radii in [1,2], the interval can
have length at most 1/(nt) at tick t>0.

## What if the movie repeats exactly?

In the quadratic movie the arrow makes n² turns per tick.
No time at the starting point can put 3, 4 and 5 inside
the required prime targets together. Since 3²+4²=5²,
the directions for 3 and 4 must add to the direction for 5.
Right plus left would put 5 near the left. This only rules
out that particular code.

We can say more on the growing ranges of [318](../318-screen/).
Give the two groups equal chances. Choose uniformly from
the primes in [N,2N) or uniformly from the composites left
after screening out multiples of the small primes through
⌊√(10 log₂ N)⌋.

The observer may now change **every position and time**
after learning N and after each noisy answer. For the
quadratic movie the best accuracy still tends to **50%**
with any common bound on the expected number of looks per
group and fixed positive independent uniform angular errors.
For the finite-radius movie with bounded radius this also
holds if all times are bounded by a fixed multiple of N.
A lasting advantage there requires the time allowance to
grow faster than N.

The [proof](PLAN.md#a-bound-for-all-polynomial-phases-at-once)
uses a bound of [Tao and Teräväinen](https://arxiv.org/pdf/2107.02158#page=4).
It controls an average for every polynomial phase of fixed
degree at once. Fix a possible series of reports. That fixes
the observer's settings along this path, however complicated
the rule. After slightly smoothing the noise we can write
the likelihood of this path as a sum of such phases with
controlled weights. The same estimate then works for every
path. The plan gives [necessary budgets](PLAN.md#how-the-observation-budget-enters)
when the precision or number of looks can grow, and an
[extension](PLAN.md#other-measurements-with-common-bounds)
to certain weighted measurements with common bounds.

## Can feedback help in practice?

Yes. At N=8,192 we had 872 primes and 830 screened
composites. We allowed denominators q from 2 to 31.
The first menu uses a position 1/q of a lap from the
start. The second uses the starting point 1/q tick before
the quadratic movie repeats. Uniform errors up to 1/64
turn still let us read the remainder of n or n² upon
division by q.

| Menu | One look | Two fixed looks | Second choice after first report |
| --- | ---: | ---: | ---: |
| Position | 57.83% | 79.87% | 82.51% |
| Quadratic time | 57.83% | 65.86% | 68.35% |

These are the best balanced accuracies in the specified
menus. At N=512 the quadratic menu went from 94% for a
fixed pair to 100% with feedback. The limit gives no
numerical starting range for poor scores.

Run `python run.py 327` or
`python -B experiments/327-retune/check.py --details`.
The [driver](retune.py) optimized the probability gaps
in [14 menu comparisons](adaptive.csv) and bounded the
arrows using decimal intervals. The [checker](check.py)
minimized overlap and used binary bounds on distances to
the targets. All 320 timing rows and all menu comparisons
agreed. All [planned guesses](PLAN.md#attempts-to-break-these-claims)
passed.
