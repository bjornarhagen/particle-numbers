# 416 · How soon can we say prime?

**From 64 through 127, no prime can be
confirmed in fewer than five signs.**
Screen out multiples of 2, 3, 5 and 7.
Now a single sign can confirm a prime.
The only remaining composite, 121, needs
at least four signs.

The wave makes n turns at steady speed
on one lap. Its starting direction is
known. Compare the arrow at position x
with a reference at t turns. With fresh
randomness the detector gives minus with
probability sin²(π(nx−t)), and otherwise
gives plus. The observer knows the list
of possible counts and their labels.
Settings can use earlier answers.
The final label must be correct with
probability one for every count.

## A lucky path

Set x=1/q and t=u/q. A minus sign rules
out every count leaving remainder u
on division by q. The [saved path](witnesses.csv)
for 67 on the full list uses five such
signs.

| q | u | Counts left after minus |
| ---: | ---: | ---: |
| 2 | 0 | 32 |
| 3 | 0 | 22 |
| 3 | 2 | 11 |
| 5 | 1 | 9 |
| 5 | 0 | 7 |

All seven remaining counts are prime.
If a plus occurs we can switch to
[reading the count bit by bit](../396-capacity/).

How often does this work? Applying the
probability formula to the saved settings
after scoring, at 67 the first minus is
certain. Each of the next two has chance
3/4. Together the last two have chance
5/16. So all five have chance **45/256**.
A path can certify the label even when
the path itself is unlikely.

Could a different rule get there in four?
Each answer on a possible path can remove
only a single remainder class, or at most
one count at an isolated position. A
class spaced 64 apart can also do the
latter. We checked [all ways to cover
the opposite label](PLAN.md#how-short-can-a-lucky-path-be)
with these sets, keeping the intended
target possible. Four never suffice
for any of the 13 primes.

## Why screening reverses the comparison

After screening, all 13 primes remain.
To confirm a prime we only need to
exclude 121. As a further illustration,
use q=64 and u=57. All 13 primes have
a positive chance of minus at that
**same** setting. If we hope to
confirm 67, the saved choice q=4, u=1
does better at that count. The minus
is certain at 67 and impossible at
121. It also excludes some primes.

To confirm 121 we have to remove
all 13 primes. Four classes suffice.
For example, checking the list after
scoring gives the settings (q,u)
of (4,3), (9,1), (3,2) and (16,1).
The search excludes every shorter
path.

| 64 through 127 | Full | Screened |
| --- | ---: | ---: |
| Number of composites | 51 | 1 |
| Shortest prime paths | 5 | 1 |
| Shortest composite paths | 1 to 4 | 4 |
| Mean of individual minima | 153/64 | 17/14 |
| Mean using the low bits | 107/32 | 31/14 |

Each mean weights all allowed counts
equally. Individual minima give a
lower bound on the best average.
Different targets may need different
settings, and other answers can take
longer. The last row is an upper
bound from one rule working for the
entire list. The exact best average
on these finite lists remains open.

## What survives on larger lists?

Use N through 2N−1. The usual screen
removes multiples of primes through
⌊√(10 log₂ N)⌋. Let L=log N with
natural logarithm. The [proof](PLAN.md)
gives two conclusions.

* Even the shortest prime answer
  takes nearly log₂ N signs on either
  list as N grows. To leading order
  this costs as much as reading the
  whole count.
* With all allowed counts equally
  likely, the best average grows like
  **L/log L** on the full list and
  **L** after screening, up to constant
  factors. The small example with one
  remaining composite cannot last.

Why can the average fall below the
cost of confirming any prime? Most
counts are composite. On the full list
we can start with a short fixed schedule
that usually rules out every prime.
Only when both labels remain possible
do we need to read the bits. For the
matching lower bound the proof uses
[Thorner and Zaman's theorem on primes
in arithmetic progressions](https://arxiv.org/pdf/2108.10878v2#page=1)
to show why many composites still
need long observations.

This saving [requires some signs to be
random](PLAN.md#what-changes-if-every-sign-must-be-forced).
If each answer has to be certain at
every count still possible, any useful
setting must split the list on the
lowest bit that varies. Both mean
costs then grow like L.

## Check the results

Run `python run.py 416` for a fresh
calculation. Use
`python -B experiments/416-timing/check.py --details`
for independent verification.

The [driver](timing.py) searches all
remainder classes. The [checker](check.py)
reduces them to prime powers and
searches in a different order. They
agreed on 693 targets across [30
lists](depths.csv). The largest searches
visited 667 and 3,617 states respectively
for one target, below the million-state
limit. All forecasts passed. The
large-range conclusions use separate
mathematical arguments.
