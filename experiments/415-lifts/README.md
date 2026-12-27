# 415 · How many places must we look at an uneven wave?

**Through 98 turns, one test needs at
least 274,027,862 positions if we fix
them in advance. Choosing each position
from the earlier readings needs at most
15,680.** This works even if we ask for
the full number of turns. The lower
bound already applies to telling prime
97 from nonprime 98.

The example allows large speed changes
and almost a quarter turn of error in
every angle reading. With smaller errors
even two positions can suffice.

## What we see

Walk along a frozen ring of arrows.
They turn forward at a rate that can
vary with position. At the end of a lap
they have made an unknown whole number
of turns n between 1 and N. At every
point the speed must stay within δ of
n in turns per lap.

Look at a chosen point. We learn the
direction up to η turns of error. The
initial direction is unknown. Positions
are exact. We require the right answer
every time, even if all the errors go
against us. We charge for each distinct
position and allow unlimited calculation.

## What can two looks tell us?

Try steady turning and N=100. At two
positions 1/100 lap apart, the possible
changes in direction are spaced 1/100
turn apart. Each measured change can
be off by twice the error of a single
look. Two uncertainty intervals can meet
when **four** times the error reaches
the spacing.

* Below 1/400 turn of error per look,
  we can read the count.
* At exactly 1/400, no two sites can
  always give the count. Look 1/99 lap
  apart instead. Now the only tie is
  between 1 and 100, both nonprime.
  We can still tell whether n is prime.
* At 1/396 turn even this decision is
  impossible with two looks.

These limits still apply if the first
answer guides the second look. With
an unknown initial direction, any count
can give that first answer.

More generally, two looks suffice
[exactly when](PLAN.md#exactly-two-sites)
4mη+2δ<1. Use m=N for the count. For
the prime label take m=N−1 if N is
composite and m=N−2 if N is prime,
for N≥4. A spacing of 1/m lap works
whenever any spacing does.

For example, with η=1/512 and δ=1/4
the [two-site tests](cases.csv) recovered
the count through 63 and the label
through 64. At δ=1/2 even exact angles
at two sites can fail.

## Where does the saving come from?

For the opening example set N=δ=98.
The speed can be anything above zero
and at most 196, subject to the total
count and its own speed limit. Put
α=1−4η. This is the angle margin left
when comparing two possible changes.

A fixed regular grid of ⌈196/α⌉ sites
suffices. Between adjacent sites the
forward change lies above zero and at
most α. With errors added, the possible
changes fit in one turn, open at one end.
There is just one way to put back the
whole turns that an angle reading omits.
Add the corrected changes. All the errors
cancel on returning to the start.

Fewer fixed sites leave a gap longer
than α/196 lap. In that gap a wave with
97 turns could move very slowly and one
with 98 could move fast enough to hide
the critical part of its extra turn. The
[construction](PLAN.md#an-exact-fixed-optimum-at-δn)
lets the two waves give the same reports
everywhere outside the gap. Thus the
fixed cost is exact.

With feedback, start at 784 equally
spaced sites. Subtract a steady 98 turns
from the reports. The remaining speed
has magnitude at most 98.

1. On each interval list the changes
   consistent with its endpoint angles,
   the speed bound and the reading errors.
2. If two changes fit, read the midpoint
   and repeat on the two halves.
3. Add up the resolved changes, then
   put the 98 turns back.

Two possibilities mean the reported
directions are nearly opposite after
the subtraction. Both halves cannot have
this problem, since two half-turns would
bring us close to the original direction.
Only one half can need another look.

Here are [worst costs](budgets.csv) for
this rule beside the best fixed costs.
The tallies include all starting points.

| Error per look, turns | Best fixed | Selective splitting |
| ---: | ---: | ---: |
| 13/64 | 1,046 | 1,568 |
| 29/128 | 2,091 | 2,352 |
| 61/256 | 4,182 | 3,136 |
| 1,021/4,096 | 66,902 | 6,272 |
| 4,194,301/16,777,216 | 274,027,862 | 15,680 |

At the last error, about 89.99994°,
each starting interval can need 19 extra
looks. The [test wave](PLAN.md#a-case-where-every-arc-needs-another-look)
makes that happen on all 784 intervals.
The total cost is over 17,000 times
smaller than the best fixed cost. The
narrowest intervals are still only
1/411,041,792 lap wide. We have saved
readings while keeping exact control of
where to look. We have no claim that
this particular feedback rule is optimal.

## What changes as we vary the error?

At a quarter turn of angle error or
more, any two arrows can give the same
report. Certainty is impossible.

Below a quarter turn the [proof](PLAN.md)
gives the best adaptive cost up to
constant factors for **all** N≥4 and δ.
The answer has two parts.

* Multiply 1+δ by log(2/α). Even at
  a fixed range of counts, one extra
  turn could be hidden in many different
  places. Each can take repeated halving
  to resolve.
* Add log N divided by log(1/η), using
  zero for this part at η=0. Even with
  steady turning many different counts
  can still fit a short list of reports.

These orders apply to both the count
and the prime decision. For fixed sites
the two goals also have comparable costs.
The explicit fixed bounds still leave
a gap in some cases when N grows and
η approaches a quarter turn at the same
time.

## How to check

The [driver](lifts.py) searches the
possible best two-site spacings and
follows every split on the test waves.
The [checker](check.py) uses the spacing
theorem and the symmetry of the waves.
Across 582 two-site comparisons and 32
cost tests all 2,748 checks and forecasts
passed. We calculated the large fixed
budgets from the proven minimum.

From the project root use standard Python.

```sh
python run.py 415
python -B experiments/415-lifts/check.py --details
```
