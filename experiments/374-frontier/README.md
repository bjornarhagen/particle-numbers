# 374 · Can one grid do well on both lists?

**One fixed grid can score at least 19/23
(about 82.61%) on each list.** We cannot raise that guarantee
even if we know both lists in advance. Aiming
for a perfect score on the first range leaves
the second below 50%.

## A camera that works on both

Range A contains counts 128 through 255. Range B
contains 256 through 511. After crossing out
multiples of 2, 3, 5 and 7, we have 23 primes
and seven composites in A, 43 primes and 15
composites in B. Each range's score gives
primes and composites equal weight.

Take the launch arrow at **927/4378 lap**.
Multiply its angle in turns by eleven, add
**76/199** and round down. Use the remainder
on division by eleven. Call bins 2, 3, 4, 6
and 9 composite and all other bins prime.
This scores 19/23 on A and 1069/1290 on B.
We chose the position, rotation and answers
using the same counts on which we report the
scores. We have no test on unseen counts here.

| Aim | A | B |
| --- | ---: | ---: |
| Perfect on A | 100.00% | 47.21% |
| Allow one prime error on A | 97.83% | 60.70% |
| Maximize the lower score | 82.61% | 82.87% |
| Best possible on B | 56.83% | 89.53% |

The [full table](tradeoffs.csv) gives the
eleven pairs where improving one score requires
lowering the other. It includes an exact camera
for each pair. In the mask column, bit k is one
when bin k calls composite. For example the
camera above has mask 604.

To see why 19/23 is the limit on the lower
score, require A strictly above 19/23. The
best B score then drops to 514/645, already
below 19/23. A smaller sacrifice also matters.
Allowing the first error on A buys 261/430
on B, with one prime missed and all composites
correct on A. This changes the camera settings
as well as the decision table.

## Why did all the perfect fits fail?

[368](../368-transfer/) called every unused
training bin prime. We tried **every possible
answer** in unused bins. It made no difference.
All eleven bins were occupied in every perfect
fit to A.

There are only four ways these grids group
the A counts together, ignoring bin names.
Together they give just twelve distinct lists
of predictions on B. Among all twelve, the
same six primes and twelve composites are
always wrong. They include 271, a prime,
and 289, a composite.

Those mistakes alone limit the score to
114/215, about 53.02%. To get below half
we must also account for errors that vary
with the settings.

* In three of the four groups, ten primes
  and thirteen composites are wrong throughout
  the group. This alone caps the score at
  581/1290, about 45.04%.
* In the other group, eight primes and
  twelve composites are always wrong. These
  alone allow 109/215, about 50.70%. Among
  its nine different prediction lists the
  best actual score is only 203/430.

We can summarize the extra errors from that
exhaustive maximum. In units of 1/1290 a wrong
prime costs 15 and a wrong composite costs 43.
The shared errors cost 606 units, and every
list loses at least 681. So every list misses
**at least one more composite or at least five
more primes**. Either is enough to exceed the
645 units lost by guessing. This deduction
uses the score bound. We have no separate
geometric explanation forcing those additional
errors in the second group.

## Checks

The [plan](PLAN.md#reduce-the-continuous-choices)
reduces the continuum to intervals between
crossings. Even assignments with a point on
an edge occur nearby. The [driver](frontier.py)
sweeps every gap and skips choices that cannot
improve the frontier. The [checker](check.py)
uses the gaps that can introduce new assignments.
Both calculations collect the predictions with
perfect A separately from the frontier search.

Of 23 checks, 18 passed. Four forecasts missed
because the shared errors fell short of forcing
a score below half, both globally and in one
group, under both rules for unused bins. The
fifth miss was predicting at most ten pairs
on the frontier. The two calculations agreed
on every field, including the [failure counts](failures.csv).

Run `python run.py 374` and
`python -B experiments/374-frontier/check.py --details`
from the project root.
