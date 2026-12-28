# 650 · Can unlabeled examples improve a fresh answer?

**Yes, if the noise law lasts long
enough.** A reader using 64 earlier
pairs reaches 69.96% correct here.
Even the best reader with only the
current pair reaches 58.33%. But
eight examples from the wrong law
can drive the same reader down to
45.83% on the next prediction.

We supplied two possible laws
and a rule for choosing between
responses. The reader infers which
law fits the earlier pairs without
seeing their answers. These are
exact finite probabilities. This
study assumes direct access to the
inputs. It tests the decision rule,
separately from any wave dynamics.

## What can the reader see?

For each pair, choose the correct
answer s uniformly from −1,0,+1.
Take a fresh Y uniformly from
4.23,5.23,…,11.23 and an independent
noise draw q. Supply X=Y−s+q and Y.
An exploratory project note proposed two
noise laws after [647](../647-decoder/).
Use the following weights out of 40.

| Law | −2 | −1 | 0 | 1 | 2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 1 | 16 | 6 | 16 | 1 |
| B | 4 | 4 | 24 | 4 | 4 |

Every possible observation occurs
under either law. Both are symmetric
with mean zero. The weighted sums
of squares are 2·4+2·16=40 and
2·4·4+2·4=40. Thus both variances
equal one. In the main test a fair
coin picks one law for the history
and fresh query. All pairs are
independent given this law.

The full information in the pair
for this task is d=Y−X=s−q.
Indeed Y is independent of d, s
and the law, and X=Y−d. Y alone
gets at most one third. X alone
leaks some information at the edges.
Write f for the mass function of
Y+q. It rises to a plateau at 1/8
then falls, by summing q weights
in a sliding eight-value window.
At each x the best conditional
choice takes the largest f(x+s).
That operation extends the plateau
by two positions, keeping the two
sloping edges. Summing and dividing
by three gives **5/12**, under
either law. The reader can make
this choice by moving toward the
center without knowing the law.

## Why the answer can change

For d=1, q=s−1 has to be −2,−1,0.
The weights for s=−1,0,+1 under A
are 1,16,6, so unchanged wins with
probability 16/23. Under B the
weights are 4,4,24, so increase
wins with probability 24/32.

| d | −3 | −2 | −1 | 0 | +1 | +2 | +3 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A frequency per 120 | 1 | 17 | 23 | 38 | 23 | 17 | 1 |
| B frequency per 120 | 4 | 8 | 32 | 32 | 32 | 8 | 4 |
| Policy A | −1 | −1 | 0 | +1 | 0 | +1 | +1 |
| Policy B | −1 | −1 | −1 | 0 | +1 | +1 | +1 |

At d=0 under A either sign is
equally good. At |d|=2 under B
unchanged also ties the chosen sign.
The [plan](PLAN.md) fixes these
choices before the counts.

| Correct out of 120 | Actual A | Actual B |
| --- | ---: | ---: |
| Use policy A | 82 | 28 |
| Use policy B | 52 | 88 |

With the law supplied the best
possible accuracy is (82+88)/240 =
17/24. Without a history the best
choice is always policy B, giving
(52+88)/240 = 7/12. Swapping the
two known policies gives 1/3.

### The optimal history rule

Maintain odds L of A against B.
Begin at one. On each past pair,
multiply by its frequency in A
divided by its frequency in B.
These factors are the first two
rows above. They multiply because
the pairs are independent given
the law. This update never receives
an answer s.

    choose policy A if L > 2, otherwise B
    predict using the fresh d
    only then multiply L by the frequency ratio for d

Why two? At **each** d=−1,0,+1
changing policy B to A adds 10
correct weight under A and loses
20 under B. Given the earlier pairs,
the change is favorable exactly
when 10L>20. At every other d
the common action is optimal.
Thus choosing a policy before the
fresh pair reaches the upper bound
even for a classifier that can
inspect everything at once. Updating
the odds with the fresh d and then
using this same cut would count that
pair twice.

Let a and b denote the probabilities
of using policy A under actual A
and B respectively. The accuracy is

    7/12 + (a−2b)/8.

With just one past pair, only
|d|=2 has odds above two. Hence
the improvement is (34−2·16)/960 =
1/480. A binary memory of that
event suffices in this case.

## How much history helps?

The [exact tests](tests.csv) give
these percentages, rounded here.
Guessing the law uses odds above
one. Parity counts even d minus
odd d as S. Majority uses S>0.

| Past pairs | Full odds >2 | Guess law | Parity S≥2 | Majority | Best signed sum |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 58.54 | 55.83 | 58.33 | 55.83 | 58.54 |
| 2 | 59.36 | 57.99 | 58.83 | 58.83 | 58.33 |
| 3 | 59.95 | 56.89 | 59.43 | 57.63 | 58.33 |
| 8 | 62.61 | 61.73 | 61.42 | 61.42 | 58.33 |
| 16 | 65.22 | 64.75 | 63.73 | 63.73 | 58.33 |
| 32 | 67.95 | 67.76 | 66.47 | 66.47 | 58.33 |
| 64 | 69.96 | 69.90 | 68.99 | 68.99 | 58.33 |

An even value occurs with probability
.6 in A and .4 in B. The odds using
this bit alone are (3/2)ˢ, with
exponent S. Thus S≥2 is optimal
for parity alone. Under each fixed
law S/n converges to +.2 or −.2
by the law of large numbers. The
probability of choosing the wrong
policy tends to zero. The optimal
full reader can do at least this
well, so both reach 17/24 in the
limit. Finite histories leave
overlap. A parity counter needs
at most 2n+1 states. The full
calculation can store four counts
of |d|, one redundant for known n,
or one log likelihood with enough
precision for a threshold decision.

Merely adding signed d values fails
to earn any gain at all tested
n≥2, even with the best possible
table for that sum. No tested sum
had odds above two there. Keeping
just the latest observation stays
at 58.54%. Counting a single
observation n times as independent
falls to 55.83% for n≥5. At that
point even d=0 sends the reader to
policy A since (38/32)⁵>2.

## Old evidence after a change

The [controls](controls.csv) give
eight old pairs and t pairs in the
new law before a fresh prediction.
Here are percentages for the full
odds reader.

| t | Same law | Hidden flip | Independent old law | Reset | Known flip |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 62.61 | 45.83 | 54.22 | 58.33 | 62.65 |
| 4 | 64.05 | 49.65 | 56.85 | 60.57 | 64.10 |
| 8 | 65.22 | 54.01 | 59.61 | 62.61 | 65.23 |
| 12 | 66.10 | 56.63 | 61.36 | 64.05 | 66.12 |
| 16 | 66.85 | 59.07 | 62.96 | 65.22 | 66.86 |

At t=0 the hidden flip makes
useful evidence actively misleading.
The first recovery above 7/12 comes
at t=15. Parity stays below 7/12
through t=16. Over these 17 queries
the hidden flip costs 1.53 extra
expected errors relative to reset
for full odds and 1.34 for parity.
An unrelated old law cannot help
initially. The unsuspicious rule
actually loses accuracy. Reset and
inversion both require an external
change signal. Inversion also uses
the fact that there are exactly
two regimes. The original likelihood
ratios lack reciprocal symmetry,
so knowing of a flip need not give
exactly the same accuracy as having
all observations from the same law.

All planned predictions passed.
[653](../653-switching/) tests an
ongoing stream with hidden switches
and alternative laws. The simple
formulas here require exact d,
known distributions, balanced
labels and conditional independence.
A wave or mechanical implementation
still needs to compute a useful
statistic and read the result.

## Verification

Run `python run.py 650` and
`python -B experiments/650-evidence/check.py --details`.
The [driver](evidence.py) enumerates
the four counts of |d| with their
multinomial weights. It combines
the two blocks directly. The
[checker](check.py) builds input
tables from all X,Y pairs, advances
observation counts one step at a
time, and independently maximizes
over the three answers for every
current observation. The signed
sum check convolves changes and
noise separately. All 350 rows
matched exactly. Divide onA and
onB by den and correct by 240·den.
The denominator counts weight,
including padding for controls.
There are no sampled trajectories
or estimated confidence intervals
in these comparisons.

[Topic guide](../../ADAPTATION.md) · [Sources and methods](../../SOURCES.md#study-650)
