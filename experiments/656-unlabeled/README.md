# 656 · Recovering a noise law without labels

**A reader estimated an unfamiliar
distribution from examples with
no answers attached.** After 48
observations it got 58.90% on a
fresh query under two new laws.
The best reader given their equal
mixture but no history got 50.42%.
When the law reversed just before
the query, the trained reader fell
to 33.67%.

This is a statistical program.
We told it how labels and noise
combine, which labels are equally
likely, and the possible noise
values. It sees the signed difference
of each pair. Nothing here shows
the receiver itself acquired a
decision rule.

## What identifies the unknown distribution?

As in [650](../650-evidence/) the
observed difference is d=Y−X=s−q.
Label s is uniformly −1,0,1.
The noise q is independent and
takes integer values from −2 to
2. Draw independent pairs under
one fixed law. Each Y is chosen
independently and adds no evidence.
Write pⱼ=Pr(q=j) and uᵢ=Pr(d=i).
Then

    3uᵢ = p₋₁₋ᵢ + p₋ᵢ + p₁₋ᵢ,

taking unlisted probabilities as
zero. The edge values determine
everything. For d=3 the only
possibility is s=1,q=−2. For d=2
the possibilities are q=−2,−1.
Subtract to find p₋₁. The left
edge works in reverse.

    p₋₂ = 3u₃                 p₂ = 3u₋₃
    p₋₁ = 3(u₂−u₃)           p₁ = 3(u₋₂−u₋₃)
    p₀  = 1−3(u₂+u₋₂)

Replace u by observed frequencies.
This is the complete update for
the empirical reader. Clip negative
entries to zero and divide by the
remaining sum. At the query,
choose the label s maximizing
p(s−d). The common normalization
can be skipped. Prefer sign d in
ties, then the smallest maximizing
label. With no history the reader
returns sign d, including zero.
The query itself is never counted
in its own training data.

## Four laws and what the readers know

Each row gives integer weights
divided by 40. A and B are the
earlier templates. C and D are
a new reversed pair selected to
test transfer.

| Law | q=−2 | −1 | 0 | 1 | 2 |
|---|---:|---:|---:|---:|---:|
| A | 1 | 16 | 6 | 16 | 1 |
| B | 4 | 4 | 24 | 4 | 4 |
| C | 1 | 15 | 8 | 4 | 12 |
| D | 12 | 4 | 8 | 15 | 1 |

* **Blind** uses sign d with
  no history. This is optimal
  for the equal A/B mixture at
  n=0. The C/D comparison needs
  a stronger baseline.
* **Template** receives A and B
  and assumes prior odds one.
  **Informed** gets the correct
  two possible laws and their
  equal prior. Both multiply the
  likelihoods of the old d values
  under each candidate. Weigh each
  law by that product before
  computing the three possible
  fresh scores. When the family
  and persistence assumptions
  hold this is the Bayes rule.
* **Empirical** uses the edge
  frequencies above. It has no
  candidate laws or prior over them.
* **Oracle** gets the true law
  at the query. This bounds what
  histories can achieve because
  the new pair is conditionally
  independent of all old ones.

For C/D the equal mixture has
weights (13,19,16,19,13)/80.
The best reader given this mixture
but no history maximizes its
weights for each d. Counting
from d=−3 to +3, the best counts
are 13,19,19,19,19,19,13.
Their sum divided by 240 gives
**121/240=50.4167%**, versus
46.6667% for sign d. This is
also the n=0 informed score.

The signed observations under
C have masses
(12,16,24,27,24,16,1)/120.
D reverses them. Thus every
history of absolute values has
the same probability under C and D.
Any reader using only those old
magnitudes, even knowing both
laws, is capped at 121/240.
The A/B template sees only
magnitudes in its likelihoods.

Conversely an informed reader
needs only the difference in
counts at −3 and +3. Each extra
−3 multiplies C/D odds by 12.
The signed sample mean also has
information, since E[d]=−11/40
under C and +11/40 under D.
This transfer task allows a
simple bias cue. The result
does not show that full law
recovery is necessary.

## Fresh accuracy

The tables below average each
pair of laws equally. Values are
percentages. We integrated over
all possible training histories
and queries, with no sampling.
The [persistent results](tests.csv)
give every individual law and
the [controls](controls.csv)
switch to its partner at query
time, without warning the reader.

| Old pairs | A/B empirical | A/B informed | C/D empirical | C/D using A/B | C/D informed |
|---:|---:|---:|---:|---:|---:|
| 0 | 58.333 | 58.333 | 46.667 | 46.667 | 50.417 |
| 1 | 57.778 | 58.542 | 48.188 | 47.667 | 51.976 |
| 2 | 57.071 | 59.358 | 49.628 | 47.383 | 53.374 |
| 4 | 56.830 | 60.573 | 51.790 | 47.808 | 55.763 |
| 8 | 58.747 | 62.611 | 53.783 | 47.674 | 59.305 |
| 16 | 62.275 | 65.221 | 55.185 | 47.741 | 63.415 |
| 32 | 65.636 | 67.952 | 57.995 | 47.725 | 66.664 |
| 48 | 67.193 | 69.266 | 58.901 | 47.672 | 67.714 |

The oracle reaches 70.833% on
A/B and 68.333% on C/D. The
empirical score on C/D overtook
the best no-history mixture
among the tested lengths at four
pairs. On A/B, four pairs still
**hurt** compared with sign d.
The first tested gain there
appeared at eight. The informed
reader remained better on average
in both settings.

| Switched at query | Blind | Empirical | A/B template | Informed of family only |
|---|---:|---:|---:|---:|
| A/B, n=48 | 58.333 | 34.062 | 35.372 | 35.372 |
| C/D, n=48 | 46.667 | 33.669 | 47.672 | 23.321 |

Confidence in the correct *past*
law can be especially damaging
at a hidden switch. The unchanged
A/B template score under C/D
reversal follows from its use
of magnitudes only.

## Precision, costs and a bound

Four counts and n suffice for
the empirical reader. Each fits
in ceil(log₂(n+1)) bits up to n
with n≥1. The current comparison
uses small integer multiples of
those counts. The signed difference
d must be observed to better than
half a unit to recover every
integer by rounding. If X and Y
are read separately, errors below
.25 in each suffice. The program
assumes that access. It does not
simulate measurement, feedback or
the cost of producing the pairs.
Exact Bayes arithmetic here keeps
products of probabilities using
integer weights growing in bit
length with n. A practical
implementation could sum log odds
at the cost of finite precision
in close comparisons.

The raw estimate can contain
negative components. At n=48 the
probability of any negative entry
was 23.78% on A/B and 37.62% on
C/D. Mean sums of absolute errors
before clipping were .470 and .578.
High classification accuracy alone
would be weak evidence of accurate
probability estimates.

For n>0 the raw estimate is a
mean of n independent vectors W
from the inversion formula, each
with expectation p. A single draw
gives squared Euclidean length 19
for |d|=3, 13 for |d|=2, and 1
otherwise. The first two events
have respective probabilities
(p₋₂+p₂)/3 and (1−p₀)/3. Hence

    E||p̂−p||² = [1+6(p₋₂+p₂)+4(1−p₀)−||p||²]/n
              ≤ 11/n.

Clipping before comparison cannot
increase any coordinate error.
At each d the penalty in true
probability mass for choosing
the wrong maximizer is at most
the sum of the absolute errors
in the two competing entries.
Across d each q is a candidate
three times. Dividing by three
for the uniform label prior bounds
accuracy loss by the raw sum of
absolute errors. Cauchy–Schwarz
then bounds expected loss relative
to the oracle by min(1,√(55/n)).
This proves convergence
for every fixed law on the stated
support. It is deliberately loose
for these small n. The enumerations
give sharper finite expectations.

## Where identification fails

* **Unknown label prior.** In
  one model take uniform s and
  q=0 always. In another take
  s=0 always and q uniform on
  −1,0,1. Both generate the
  same uniform d on −1,0,1.
  One needs the answer d and
  the other zero.
* **Unknown dependence.** Keep
  s uniform in both models. In
  one set q=0. In the other set
  q=2s. Both obey the stated
  noise support and give uniform
  d. The correct labels are d
  and −d respectively.

Even unlimited unlabeled pairs
cannot distinguish those models,
since the independent Y contributes
no information. These examples
allow zero mass at some noise
values.

## Verification

Run `python3 unlabeled.py` and
`python3 check.py --details`
with standard Python. The driver
enumerates counts by placing
separators among n observations.
For a given vector of counts it
uses the multinomial coefficient
times the appropriate powers of
the bin weights. The checker
instead partitions counts by
successive binomial choices and
computes fresh rewards directly
over all (s,q). It checks the
template rules using the A/B
odds threshold 2 from 650 and
the C/D extreme counts.

The empirical calculation groups
the seven observations into four
tail counts and the remaining
middle. At n=48 this visits
270,725 count vectors. The two
template calculations need four
and three bins. These enumeration
costs apply to exact evaluation
of the readers. Prediction uses
only the counters. All 64 rows
agreed exactly. Direct enumeration
of every ordered d history up to
n=4 also matched.

[Topic guide](../../ADAPTATION.md) · [Sources and methods](../../SOURCES.md#study-656)
