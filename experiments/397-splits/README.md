# 397 · How many signs give a perfect prime label?

**For 32,768 through 65,535, a fixed
schedule needs 8,853 signs. With feedback
it takes just 15.** Screening first changes
these exact minima to 5,100 and 14.

Take one pure count n in [N,2N). Each
reading at position x and reference t
gives a plus sign with probability
[1+cos(2π(nx−t))]/2, using fresh
randomness. The observer knows both lists
and may set x,t exactly. Require the
correct label for every allowed n with
probability one. Charge for signs in
the worst case. As in [393](../393-gaps/)
the optional screen removes multiples of
primes through ⌊√(10 log₂ N)⌋.

## Why the schedule matters

Read the count's binary digits starting
at the low end. Stop as soon as the
remaining possibilities all have one
label. Skip digits forced by the promise.
A **mixed split** occurs when both digits
and both labels are possible. The [proof
in 396](../396-capacity/PLAN.md#certainty-for-any-labels)
shows that a fixed schedule needs one
sign for each mixed split. With feedback,
only the longest path matters.

| N | Fixed, full | Adaptive, full | Fixed, screened | Adaptive, screened |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 52 | 7 | 20 | 6 |
| 160 | 62 | 8 | 23 | 6 |
| 192 | 76 | 8 | 32 | 6 |
| 196 | 78 | 8 | 35 | 7 |
| 200 | 77 | 8 | 34 | 6 |
| 224 | 79 | 8 | 33 | 6 |
| 32,768 | 8,853 | 15 | 5,100 | 14 |

For either promise, as N grows, the fixed
cost divided by the number of primes is
asymptotic to log₂(log N), using a natural
log inside. At many depths almost every
prime is alone among primes in its group,
yet has a screened composite in the other
branch. The [counting proof](PLAN.md#count-the-mixed-splits-at-one-depth)
uses elementary bounds. The finite costs
can still differ considerably.

## When the extra digit matters

Write H=2^k≤N<2H. For sufficiently large
N the adaptive full cost starts at k and
is k+1 once N−H≥N^(7/12+ε). Screening
saves at least the parity question. It
keeps the cost at k−1 through **3H/2**
and gives k once N−3H/2≥N^(32/37+ε).
Here 0<ε<5/37 is fixed. The [proof of
the long paths](PLAN.md#how-to-populate-a-long-screened-path)
uses [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1).
The table illustrates possible fluctuations
close to a transition.

Why does the screened cost stay down so
long? Reaching k requires a mixed pair n
and n+H and a survivor in the other branch
one level earlier. That branch contains
the midpoint n+H/2. But the three counts
give all residues modulo 3, so the midpoint
cannot survive. The next choices require
a span of at least 3H/2, impossible among
N≤3H/2 consecutive integers.

## What the three misses taught us

All 198 [trees](trees.csv) and 2,376
[depth records](depths.csv) agreed between
programs. Of the checks and forecasts,
3,755 passed and three missed. The following
explanations were worked out after scoring.

### One past halfway

We expected some of the nine screened
cases at N=3H/2+1 to reach k. None did.
In fact it is impossible whenever k≥2
and the screen includes 7.

Put h=H/2. A triple spanning at least
3h must use both endpoints, 3h+1 and
6h+1, plus either 4h+1 or 5h+1.

* For odd k, h is 1 modulo 3, excluding
  5h+1. Since h is 1 or −1 modulo 5,
  either 4h+1 or 6h+1 is a multiple of 5.
* For even k, h is −1 modulo 3, excluding
  4h+1. The powers of two modulo 7 give
  h equal to 1, 2 or 4. Respectively,
  6h+1, 3h+1 or 5h+1 is a multiple of 7.

Thus the k-sign path is still impossible.

### Sixteen past halfway

We forecast at least five rises to k.
Only k=7,8,11,12 reached it. To check
the obstruction directly, take each odd
u in [N,N+16) and test u,u+3h together
with either u+h or u+2h. These are the
only triples of the required form that
can fit.

At k=9,13,14 no such triple survives.
At k=10 the only surviving triple is
1,567, 2,591 and 3,103. The pair separated
by H consists of two primes, 1,567 and
2,591. At k=15 the only triple is 49,169,
81,937 and 98,321. Again the first two
are the needed pair and both are prime.
They have the same label, so there is
no final mixed split on that path.

### The screened list at N=224

We expected seven signs. Six suffice.
Only two mixed pairs are 128 apart.
For 233 and 361, the possible siblings
inside the interval are 297 and 425.
They fail the screen at 3 and 5. For
263 and 391, only 327 fits and it is
a multiple of 3. Thus neither path can
branch at all seven levels. The recorded
path through 263 has six mixed splits.

## Reproduce the checks

Run `python run.py 397` and
`python -B experiments/397-splits/check.py --details`.
The [driver](splits.py) works back up a
binary tree. The [checker](check.py)
groups by residues separately at every
depth and counts the splits for each
prime. Both use known classroom labels.
The proofs and the further explanations
of misses require separate review.
