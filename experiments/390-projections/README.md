# 390 · What if the next position is completely free?

**With the real-zero gap (G), an observer
needs more than a square root of the log
scale to beat guessing by a fixed amount.**
This holds even if each detector position
can be any real number chosen after all
earlier answers. The proof also gives a
bound using only older prime estimates.

## What the observer sees

Pick a uniform prime or a uniform screened
composite in [N,2N), giving the two lists
equal weight. The screen removes multiples
of primes through ⌊√(10 log₂ N)⌋. Keep that
same count n. At position x laps the arrow
points at nx turns. Choose a reference t
and read one sign. Its probability of plus
is (1+v cos(2π(nx−t)))/2, independently
given n and the current settings. Visibility
0<v≤1 is fixed. Settings are exact.

Write L=log N with natural logs. These
are limiting **best** scores with (G).

| Number of signs | Score |
| --- | ---: |
| √L | 50% |
| L^(3/4) | 66⅔% |
| L/(log L)³ | 75% |

More generally let d=o(L/(log L)²) with
log d/log L→α. The limit is 1/2 for
α≤1/2 and 1−1/(4α) above it. This applies
also to an expected budget under each label.
The [strategy of 387](../387-arrows/PLAN.md#read-a-mark-with-many-binary-answers)
attains these scores in the limit with all
settings chosen in advance. It can require
a large likelihood table. We count signs,
allowing arbitrary preparation and computation.
The proof leaves budgets of order L open.

## What depends on recent work?

Using older results alone, we show that
the entire sequence of answers on primes
can be approximated in total variation by
using a longer screen on integers. This
means that **any** decision based on the
answers has nearly the same probability
under these two laws. The longer screen
runs through the larger of the original
cutoff and d(log L)². Its law may need
one extra weight from a real Dirichlet
character.

The [gap (G)](PLAN.md#what-assumptions-concern-zeros)
in two October 2026 preprints makes this
extra weight negligible. We have not
independently verified their proofs. The
[older bound](PLAN.md#translate-to-the-score)
allows up to 75% at √L signs and up to
87.5% at L/(log L)³, while the attainable
scores in the table need no such gap.
The gap concerns zeros of Dirichlet
L-functions. The Riemann hypothesis for
the zeta function alone would not give it.

## Why count the probabilities of all histories?

[387](../387-arrows/) used a common grid
for many of the frequencies in an answer
sequence. That grid could grow too large.
Here we [count the contributions outside a
smaller grid](PLAN.md#count-projections-without-forming-their-common-period)
by combining only a few frequencies at
once. The bound pays for each history in
proportion to its probability. This matters
because there are 2^d possible histories.

For a finite example use six signs at
positions 1/7, 1/11, 1/13, 1/17, 1/19 and
1/7, alternating the two reference phases
1/4 and zero. Compare integers coprime to
Q=60·7·11·13·17·19 with those coprime
to 420, drawing over one period of Q.
Each of the 64 histories changes probability.
Our [relative bound](signals.csv) allows
a change of at most 3/4 times the second
probability at each history.

* Replacing every probability by one gives
  a total variation bound of **24**. A
  probability distance cannot exceed one.
* Adding the actual probabilities gives
  the useful upper bound **3/8**.
* The exact distance is **1/20**.

## The missed prediction

Of 396 checks, **395 passed**. We also
tested an artificial bias keeping only
counts congruent to 3 modulo four. In
menu 4, positions were 1/Q, 2/Q, 4/Q,
8/Q, 16/Q and 32/Q. We expected that
bias to change both laws of the six signs.
It changed only the law restricted to
integers coprime to Q.

The [smaller modulus](weights.csv) stayed
at B=60. Adding the bias still leaves
the weight periodic modulo 60. On averaging
over a period of Q, a frequency h/Q can
survive only if Q/60=323,323 divides h.
Yet every frequency in the probability
of six signs has |h|≤1+2+4+8+16+32=63.
Only the constant survives. Each history
keeps probability 1/64 with or without the
bias. Under the full restriction even the
first plus probability changes by 1/3,317,760.
These are periodic examples. They give no
evidence for an exceptional zero.

Run `python run.py 390` and
`python -B experiments/390-projections/check.py --details`.
The [driver](projections.py) expands each
sign probability directly. The [checker](check.py)
combines pairs of amplitudes and uses
inclusion and exclusion on the odd primes.
Both check the [exact identity](PLAN.md#compare-the-probabilities-of-all-histories)
for every history. The limiting estimates
require separate mathematical review.
