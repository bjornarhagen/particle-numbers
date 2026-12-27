# 407 · When must a good test start learning the sign?

**At five readings.** With four, the
best test gives no clue to the sign until
the last answer. With five, any test
that waits that long can get at most
**93.12%** right. A simple test that
starts learning the sign on the second
answer gets **93.75%**. A small change
raises that to **93.99%**.

The loss from waiting persists at **every
larger budget**. These percentages measure
the chance of telling +1 turn from −1
turn. As in [404](../404-four/), a random
rotation error spans one full turn and
stays the same throughout. We assume no
other angle errors. The initial part of
a test is **blind** if all its answers
together, including any random choices
known to the observer, are equally likely
under the two signs.

## Try the five readings

Picture an arrow pointing in a hidden
direction. Each reading asks for two
headings, one for +1 and one for −1.
The true sign selects the heading.
The answer is + or −, with mean equal
to the cosine of the angle between the
hidden arrow and that heading. The two
headings set the [rotation and reference
phase](../404-four/README.md#try-it-on-paper).

1. Use east for both signs.
2. Use east for +1 and west for −1.
   If the answers agree, your candidate
   is +1. If they differ, it is −1.
   Already the candidate has a 75%
   chance of being right.
3. Use north for both signs.
4. For the candidate aim east if answer
   one was +, west otherwise. For the rival
   aim south if answer three was +, north
   otherwise. If answer four is +, take
   the candidate and stop.
5. If still undecided, keep the rival's
   heading and aim the candidate in the
   opposite direction. Take the candidate
   on + and its rival on −.

The improvement changes only the last
heading for the candidate. Take twelve
steps in its original fifth direction
and five in its fourth direction. Aim
along the resulting diagonal. For example,
if answers one and three were both +,
aim twelve steps north and five east.
The [calculation](PLAN.md#five-readings-already-beat-it)
gives 391/416 for either true sign.

## Why does waiting cost so much?

A blind start can tell you about the
hidden arrow. The best last question
then aims along your estimate for one
sign and opposite it for the other.
Even a very accurate estimate sometimes
points a little off target.

With n readings, [the error from
waiting](PLAN.md#an-upper-bound-with-binomial-coefficients)
is at least 1/(4n). The best tests with
a blind start approach that bound in
relative terms as n grows. By comparison,
tests that start learning the sign earlier
can make the error decrease exponentially.
One way is to use groups of five, shifting
all headings in each group by a fresh
random rotation. Each group then gets
the same independent chance of success
even with the shared angle error. Take
a majority of an odd number of groups.

## What the finite checks settled

| Readings | Upper bound with a blind start | Success of one test |
| ---: | ---: | ---: |
| 5 | 93.12% | 93.99% |
| 6 | 94.71% | 95.68% |
| 12 | 97.76% | 98.79% |
| 24 | 98.93% | 98.96% |

The upper bounds round up. We have no
claim that the last column gives the
best possible successes.

* From six through fourteen readings
  we used the last three to compare
  signs. The [tilted directions](PLAN.md#the-three-sign-comparisons)
  won through eleven. A straight majority
  on the estimated axis won from twelve
  through fourteen. The [policy table](policies.csv)
  gives exact probabilities for both.
* From fifteen through twenty-four the
  three groups of five suffice, leaving
  extra readings unused. At twenty-four
  the tilt in the five-reading rule
  matters. Three groups using the simple
  rule get only 98.88%, below the bound.
  The [majority estimate](PLAN.md#from-fifteen-readings-onward)
  proves the strict advantage for every
  larger budget too.

## Reproduce

Run `python run.py 407` or independently
check the saved tables with
`python -B experiments/407-blind/check.py --details`.
The [driver](blind.py) tracks averages
of cosines as the estimated direction
changes. The [checker](check.py) works
backward through the answer probabilities.
Both use standard Python. They agreed on
all nine policy comparisons and forty
[bounds](thresholds.csv) through n=44.
All forecasts passed.
