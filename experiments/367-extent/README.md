# 367 · Does a bound on cloud size limit the photon cost?

**Yes. If half the light stays inside a known
radius, two counters suffice.** The worst case
can still cost exponentially many photons.
Even recording the exact position and height
of each photon leaves that cost exponential.

The camera must tell three turns from four
for any of the [steady clouds in 361](../361-disks/).
It knows the axis, the global bound K on the
coefficient in the wave equation, and a radius
H containing at least half the light when viewed
down the axis. It sees where photons land.
It has no phase or background reading. Each
photon arrives independently with probability
proportional to the brightness there.

## How big is the effect?

Measure H in units of 1/√K. Call this size
X=H√K. Let T be the fewest photons that allow
one rule to reach 99% accuracy on every cloud
meeting those bounds.

| Size X | More photons than this are necessary | This many suffice |
| ---: | ---: | ---: |
| 1,024 | 2^1,092 | 2^3,185 |
| 2,048 | 2^4,046 | 2^6,161 |
| 32,768 | 2^92,686 | 2^94,884 |
| 131,072 | 2^376,331 | 2^378,571 |

These are powers of two. Even the smallest
lower bound exceeds 10³²⁸ photons. The numbers
in the middle column rule out smaller budgets
for **any** decision from the positions. The
right column gives a guarantee for the simple
disk rule below.

The gap is large. We can still pin down the
leading term. The natural logarithm of T divided
by X tends to two as X grows. At X=131,072
that ratio is already between 1.99 and 2.01.
The same limit holds at any fixed accuracy
strictly between 50% and 100%. These bounds
leave open the exact power of X multiplying
the exponential.

## Why two counters work

Count photons within distances 1/(2√K) and
1/√K of the axis. The outer count includes
the inner count. Choose four turns if the
outer count exceeds 512 times the inner count,
and three if it falls short. Choose either
answer on a tie or a zero count.

Three turns give a brightness ratio near 256
and four give one near 1,024. The [disk
estimate](../361-disks/) guarantees a correct
decision if each count is within 10% of its
mean. So the hard part is getting enough
photons into the small disk.

The wave equation limits how fast a positive
amplitude can change after we divide out the
power of radius due to the turns. A [comparison
using Gaussian averages](PLAN.md#a-uniform-rule-using-just-two-counters)
shows that some fixed fraction of the light
within H must reach the small disk. We can
therefore choose a budget before seeing the
cloud. The guaranteed fraction can be extremely
small.

## Why even a better camera can struggle

Take a bright ring just inside H. Give one
cloud three turns and the other four. Their
brightness profiles are proportional everywhere
except in a central region that stays the same
size as H grows. The amplitude falls exponentially
on the way from the ring to this region. Squaring
the amplitude to get brightness doubles the
exponent.

If no photon lands in the center, the two
conditional distributions of all observed
positions are identical. Even height information
cannot resolve the difference. The [ring
construction](PLAN.md#a-bright-ring-can-hide-two-different-cores)
gives the lower bounds in the table. The
backgrounds are prescribed separately. We
only require the rotating field to solve its
equation.

The **fraction** of light near the axis matters.
An absolute brightness floor on a fixed band
can coexist with arbitrarily much light farther
out. The [wide clouds of 364](../364-photons/)
give such an example. A known upper bound on
total brightness as well as a lower bound on
the band's light would give a positive fraction
and restore a uniform guarantee.

## Reproduce

Run from the project root. The first command
rebuilds the tables separately. The second
checks the saved originals.

```sh
python run.py 367
python -B experiments/367-extent/check.py --details
```

The [driver](extent.py) and [checker](check.py)
used different series for logarithms and different
methods for square roots. They agreed on every
field in the 15 [upper bounds](upper.csv) and
15 [ring bounds](rings.csv). All [forecasts](PLAN.md#challenges-before-scoring)
passed. No simulated photons were needed.

In the tables c and f are the exponents in
the sufficient and necessary bounds. These
integers, their difference c−f, the size X
and its exponent j are exact. The other
columns round down in billionths.
The last column of the upper table and the
next-to-last column of the ring table bound
log(T)/X before rounding.
