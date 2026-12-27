# 385 · Spend the same photons on one reading or many?

**Four photons gave 62.17% correct decisions
in one count and 64.17% with feedback** on
the smallest list. Keeping more answers can
help when the next reading changes settings.
Dividing the same exposure at unchanged
settings into several reports gains nothing.

## What the camera reports

Use counts n in [N,2N), crossing out multiples
of primes through ⌊√(10 log₂ N)⌋. The score
gives primes and surviving composites equal
weight. For the finite examples use the
first prime grids beyond the screen, no
blur and visibility 1/2.

Each photon samples a hidden site on one
of the chosen grids. A reading keeps only
the number of positive signs. If j out of
k equally weighted grids have size dividing
n, the chance of a positive sign is

    1/2 + j/(4k).

At a prime this chance is always 1/2 on
these grids. A single grid hit out of four
gives 9/16. In [380](../380-grids/) a hit
on one of four grids guaranteed detection
with uniform error ±1/8. In this sampling
model even several photons can miss it.

## When one grid wins

At N=256 grid 11 alone hits five of the 15
screened composites. On those five each
photon has a 3/4 chance of a positive sign.
For all remaining counts it gets 1/2. With
four photons on this grid the best rule
calls composite at three or four positive
signs. This gives 877/1536, about 57.10%.

Even with grids 13, 17 and 19 available,
that score was optimal for every tested
schedule fixed in advance at this N. The
selected schedules used only grid 11. With
feedback the score reached 58.01%.

| N | One count | Four fixed | Four with feedback | Expected sites with feedback |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 62.17% | 62.70% | 64.17% | 46.37 |
| 256 | 57.10% | 57.10% | 58.01% | 48.38 |
| 65,536 | 52.82% | 52.82% | 53.05% | 55.44 |

These are exact optimizations on known lists,
rounded for display. We tried equal mixtures
on all nonempty subsets of the first four
grids. Each column uses four photons. The
last two schedules obtain one answer per
photon. At that resolution choosing one grid
per answer suffices even if arbitrary mixture
weights are allowed. Randomly picking a grid
before a single photon can reproduce any
mixture and use fewer sites.

## When four groups beat eight

At N=65,536 take the first eight grids in
increasing order, from 13 through 41. Divide
them into consecutive groups. Use one count
per group and divide the photons equally.

| Reports | Grids per report | 8 photons | 16 photons | Site uses |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 8 | 52.125% | 53.021% | 203 |
| 2 | 4 | 52.298% | 53.183% | 204 |
| 4 | 2 | 52.353% | 53.310% | 206 |
| 8 | 1 | 52.319% | 53.431% | 210 |

With eight photons the four groups did a
little better. With sixteen, eight groups
won. A smaller group gives a bigger signal
for one hit but fewer photons to measure
it. These four schedules require all eight
grids and equal allocation.

If we can **choose** the schedule, allowing
more reports cannot hurt. We can reproduce
any count by adding smaller counts taken at
the same settings. Given the total, every
placement of the positive signs is equally
likely whatever n is. This explains why
repeating the same setting with a fixed
photon budget leaves the score unchanged.
Repeating with fresh uniform noise in 380
can improve the score.

## What happens as N grows?

Write L=log N with natural logs. With L
photons, no blur and no hardware cap, the
best limiting score is 50% for one count,
66⅔% for √L counts and 75% for L separate
answers. We allow changes after each report.
A schedule fixed in advance already attains
each limit.

More generally use L^τ total photons, L^γ
reports with 0≤γ≤τ, and up to L^κ grids
and L^β sites per report. Use any fixed
positive visibility up to one. For Gaussian
blur of standard deviation c√(log L)/N
laps put D=2π²c². At y=n/N use

    h=min((τ+γ)/2−D y², τ−2D y², κ+γ, β, (β+γ)/2).

Drop the terms for absent hardware caps.
Use 50% if h≤1/2 and 1−1/(4h) otherwise.
The [limiting score](PLAN.md#predictions)
averages this result over 1≤y≤2. The same
limit applies under the stated expected
budgets. This assumes exact positioning,
fixed calibration and independent photons
from the same launch. It leaves the cost
of the optical apparatus open.

Of 378 checks, **377 passed**. We predicted
over 60% in [menu 3](limits.csv) with
τ=γ=1 and D=1/8. The bounds give between
54.10% and 54.11%. Here h=1−y²/4. For
y≥√2 even single-photon reports leave the
limiting score at 50%. Blur weakens the
signal, and the photon cost depends on the
square of that signal.

Run `python run.py 385` and
`python -B experiments/385-counts/check.py --details`.
The [driver](counts.py) uses binomial masses
and the [checker](check.py) combines single
photons by convolution. Both recompute the
[finite scores and costs](batches.csv).
