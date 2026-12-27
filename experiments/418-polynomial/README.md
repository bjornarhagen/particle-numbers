# 418 · How many times must the lamp filter the wave?

**21 convolutions replace more than a
billion** for the same range of counts,
1 through 100. The new filter uses a
stronger reference and a different way
to combine its waves. Keep the peak
amplitude of the reference at one and
57 convolutions suffice.

Both versions still compare all 100
frequencies separately at the end.
Reading which raw channel clears the
threshold would already give us the
count. The filter lets one light give
the prime answer without storing a
table of those answers.

## What changed?

In [411](../411-filter/) we scanned
400 equally spaced sites. The wave
could turn faster or slower by up to
one turn per lap, and had to keep
turning forward. Every prime input
had a strong signal in its own channel.
So did every nonprime. The filter had
to weaken the latter.

We keep that task. A convolution here
means moving a prepared wave around the
sample ring and averaging products at
each shift. Each frequency is multiplied
by its own known factor. The old filter
used two convolutions per pass. At count
one each pass removed only a tiny part
of the signal.

Two changes help.

1. Keep the [four-square sum](../406-shells/)
   but stop subtracting odd frequencies
   beyond 100. Add 32 at frequency one.
   After this change the [reference](PLAN.md#change-the-reference-before-repeating-it)
   has no negative coefficients. Through
   100 each prime has coefficient zero
   and every nonprime at least 24, before
   scaling.
2. Keep two successive waves. Combine
   the newer wave with one convolution
   of it, then subtract the older wave.
   This gives a [Chebyshev polynomial](PLAN.md#the-best-polynomial)
   in the frequency factor. Its value
   at zero keeps each prime signal
   intact after the final scaling. It
   oscillates between small positive
   and negative values on the range
   assigned to nonprimes.

The [convolution counts](passes.csv)
are for the filter alone.

| Largest count | Old filter | New, peak one | New, higher peak |
| ---: | ---: | ---: | ---: |
| 16 | 1,254,096 | 11 | 7 |
| 49 | 79,675,128 | 29 | 14 |
| 64 | 216,301,020 | 37 | 15 |
| 100 | 1,191,186,318 | 57 | 21 |

## What do the savings cost?

For the largest example the sum of
reference coefficients is 174,089.
Divide by this to keep the peak at
one. Or divide by 22,400, giving a
peak of about **7.77**. The second
number bounds every coefficient by
a [count of possible contributions](PLAN.md#permit-a-larger-peak).
This keeps the convolution from
increasing the total power even with
the higher peak.

Count complex products in the direct
implementation for this example.

| Stage | Peak one | Higher peak |
| --- | ---: | ---: |
| Prepare reference | 800 | 800 |
| Filter | 9,120,000 | 3,360,000 |
| Read all frequencies | 40,000 | 40,000 |
| Total | 9,160,800 | 3,400,800 |

The 21 convolutions alone still cost
84 times the products for reading the
raw channels. The [full ledger](PLAN.md#what-work-have-we-counted)
also charges additions and real scalings.
The calculations use exact constants.

The 57 and 21 steps are **optimal under
a specific restriction**. Treat the
frequency factor as a variable. Apply
one polynomial that gives unit gain at
zero and reduces amplitude by at least
half for
every factor from the guaranteed positive
minimum to one. The minimum is 24 divided
by the chosen scale. A filter exploiting
only the actual finite spectrum could
do better. For example the largest
coefficient here was only 2,304.
We have no lower bound for all designs.

## How precise must the updates be?

Allow the same error limit in the stored
reference at each site and in the root
mean square error added to **each whole
update**. Only normalize after the last
step. Require the final amplitude error
from these two sources to be at most
1/128. The [precision test](errors.csv)
gives the least b for which an error
limit of 2⁻ᵇ suffices.

| Through 100 | Bits b | Worst error | If allowance doubles |
| --- | ---: | ---: | ---: |
| Peak one | 20 | .00494 | .00988 |
| Higher peak | 17 | .00530 | .01060 |

These rounded errors come from a
[sharp example](PLAN.md#errors-in-the-stored-reference-as-well)
on the steady two-turn wave. Make all
errors reinforce its signal. Doubling
the allowance breaks our amplitude
target, yet the answer on this input
remains correct. A brighter two still
reports prime. The bit counts describe
aggregate error limits, leaving the
word length of individual operations
open.

The [complete budget](PLAN.md#returning-to-the-lamp)
also allows small position and readout
errors. In the smooth speed test from
411, the smallest peak response to a
prime input through 100 was about .889
in both designs before errors. The
largest nonprime responses were about
.436 and .422 respectively. The decision
threshold is 9/16 in amplitude.

## How to check

The [driver](polynomial.py) uses scalar
recurrences. The [checker](check.py)
uses matrix powers and reconstructs
the distorted inputs by cyclic equations.
They agreed on eight designs, eight
error budgets and 458 distorted inputs.
All predictions passed. These checks
calculate the effects of the operations
without making a physical lamp.

From the project root use standard Python.

```sh
python run.py 418
python -B experiments/418-polynomial/check.py --details
```
