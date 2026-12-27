# 377 · How special was the perfect movie frame?

**A perfect score fell to 36.05% on the next
range.** The frozen camera called all 15 new
composites prime. The search that found it
could have fitted 6.32% of all ways to place
seven composite labels on the 30 training
examples.

## What the camera learned

Take the counts from 128 through 255. Cross
out multiples of 2, 3, 5 and 7. This leaves
23 primes and seven composites. In the search
of [371](../371-frames/) just one frame could
separate them with eleven equal bins.

Set the radius to 128. Look at 15/33 lap
after 128 + 26/33 scaled cycles. The angle
in turns, ignoring whole turns, is

    n·15/33 − (128 + 26/33)·256·(√(128²+n²)−128).

Multiply by eleven, round down and take the
remainder modulo eleven. Call bins **1, 5
and 6** composite and the other eight prime.
The training examples occupied all eleven
bins, so this used no default answers.

| Bin | Training composites | Composites from 256 through 511 |
| ---: | --- | --- |
| 0 | — | 299, 319 |
| 1 | 187 | — |
| 2 | — | 323, 377 |
| 3 | — | 341, 473, 493 |
| 4 | — | 289, 481 |
| 5 | 169, 209, 247 | — |
| 6 | 143, 221, 253 | — |
| 7 | — | 361, 403, 407 |
| 8 | — | 451 |
| 9 | — | 437 |
| 10 | — | 391 |

For example 253 lands at about 0.63609 turn
in bin 6. The prime 263 lands at about
0.56066 turn in that same bin, the first
mistake on the new range. The square 289
lands at about 0.45198 turn in bin 4, which
held only primes during training.

On this next range 31 of 43 primes and
zero of 15 composites were correct. Giving
each class half the weight yields
(31/43 + 0/15)/2 = **31/86**. This explains
the score for these particular counts. We
have no rule forcing a similar exchange of
bins on later lists.

## What changes if the camera grows?

Keep the same position, fractional wait
26/33 and table of decisions. Either keep
the radius and whole wait at 128, or set
one or both to the new range start N.
Each row covers [N,2N) after screening
through ⌊√(10 log₂ N)⌋. The last column
shows the [launch grid of 374](../374-frontier/).
All scores are percentages.

| N | Fixed | Change wait | Change radius | Change both | Launch grid |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 256 | 36.05 | 40.39 | 46.20 | 51.55 | 82.87* |
| 512 | 55.86 | 49.76 | 41.67 | 47.90 | 48.62 |
| 1024 | 51.81 | 51.06 | 46.76 | 53.12 | 48.59 |
| 2048 | 49.61 | 47.62 | 53.57 | 48.25 | 53.98 |
| 4096 | 50.16 | 50.60 | 49.86 | 49.85 | 48.50 |
| 8192 | 49.78 | 51.94 | 49.98 | 49.78 | 49.89 |
| 16384 | 50.40 | 50.12 | 51.66 | 49.88 | 49.33 |

\* The launch grid used both the 128 and
256 lists when choosing its settings. The
82.87% score is a training control. The
movie saw only the 128 list during fitting.
Some later lists already featured in other
studies. These tests do not assume independent
random samples. The [exact fractions](transfer.csv)
settle close comparisons. At N=8192, for
example, the fixed camera narrowly beats
changing both settings.

Of 141 checks, 132 passed and nine forecasts
missed. Changing both settings failed to beat
keeping both fixed at N=512, 2048, 4096, 8192
and 16384. The launch grid also failed to
beat the fixed movie at N=512, 1024, 4096
and 16384. The independent checks agreed.

## What did the search buy?

Choose the seven composite labels uniformly
among all 30 training counts. Let the camera
learn the best answers for each new labeling.
We counted every case exactly. The first row
restricts the search to radius 128 and whole
wait 128. The second includes every radius
and wait from the finite movie search in 371.

| Settings tried | Labelings fitted | Of 2,035,800 | Fitted just once |
| ---: | ---: | ---: | ---: |
| 1,089 | 39,873 | 1.96% | 39,464 |
| 9,801 | 128,615 | 6.32% | 112,688 |

The [counts](selection.csv) include settings
that group examples identically. For example
the three largest-radius menus give the same
1,194 fittable labelings. The launch grid of
[368](../368-transfer/) fitted 10.14% with
continuous position and rotation choices.
These percentages measure how often the
specified search finds a perfect fit on
shuffled labels. Real prime labels are fixed.

## How precise must the frame be?

Count 253 was closest to an edge in all
three tests. It sits just below 7/11 turn.
Increasing the angle or position, or reading
slightly earlier, can move it from bin 6 to
bin 7 and change its label.

| Change one quantity | Safe absolute error, strictly below |
| --- | ---: |
| Angle | 0.000270203885782 turn |
| Position | 0.000001067999548 lap |
| Time | 0.000000006786081 scaled cycle |

Each number is a lower bound for preserving
all 30 training bins. The [upper bounds](margins.csv)
are just 10⁻¹⁵ higher in the same units.
The position tolerance of the launch grid
chosen for stability in 368 was about 7.45
times as large. We kept the movie frame
exactly as found.

After fitting, the movie uses one angle
reading, eleven stored decisions and a
wait of over 128 scaled cycles. Searching
all nine menus required 294,030 placements
of training examples into bins. The tolerance
test assumes the other settings are exact.
It gives no error guarantee on later lists.

Run `python run.py 377` and
`python -B experiments/377-clockfit/check.py --details`
from the project root. The [driver](clockfit.py)
compares exact square roots by squaring with
sign checks. The [checker](check.py) brackets
the roots by bisection and independently
recounts the [perfect fits](PLAN.md#count-every-relabeling).
