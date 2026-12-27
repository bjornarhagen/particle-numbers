# 162 · What can two readings at the same site recover?

**Pairing two widths recovers every directed triple count, for any
positive retention.** At a prime length this identifies the marked
ring up to rotation. On some composite lengths distinct rings can
still have the same triple counts.

Take a binary ring x with n≥6 slots. At each site i add the current
bit, r times the previous bit, r² times the one before that and so
on. Write hᵢ(s) for the sum through s taps. Pick **one** r>0. Keep

    Y(s,t) = Σ_i hᵢ(s)² hᵢ(t),     1≤t≤s≤K,    K=floor(2n/3).

The two readings have to come from the **same** site before we sum.
This uses K(K+1)/2 numbers. The K ordinary cubic readings are the
diagonal Y(s,s). A histogram at each width separately loses the
correspondence. That mattered for [157](../157-necklaces/), where
even every separate histogram at the special retention β gave a tie.

## Why subtraction works

For each pair of delays define T(s,t) as the number of marked sites
with marks s and t steps behind them. A repeated delay gives a pair
count C(s)=T(s,0). Imagine expanding one measurement into all triples
of taps. How can we keep just delays 0,t,s?

1. Subtract the previous width of the short register. This forces
   its tap to be t. Write D(s,t)=Y(s,t+1)−Y(s,t).
2. Subtract the previous width of the long register. This forces
   at least one of its two taps to be s.
3. Remove the terms in which neither long tap is at zero. Those terms
   are the same difference shifted by one place. Three shifted taps
   contribute a factor r³.

Only two arrangements remain, putting delay zero first or second.
This gives, for 0<t<s<K,

    D(s+1,t)−D(s,t)−r³ [D(s,t−1)−D(s−1,t−1)] = 2r^(s+t) T(s,t).

Since r>0 we can divide. For pair counts apply the same endpoint
subtraction to the diagonal and remove the triples already found.
Complete the table by using its row sums m C(s), where m is the number
of marks, and the symmetries under a change of starting tap. See the
[derivation](PLAN.md#how-to-isolate-one-triple) and [129](../129-recovery/)
for the few near-equilateral triples whose three marks cannot fit
inside K consecutive slots.

Conversely expanding any Y gives only weighted triple counts. Rings
tied on T stay tied for every width pair and every r. For prime n
all Fourier coefficients of a nonconstant binary ring are nonzero.
Equal T then forces all frequency phase differences to come from the
same circular shift. The [proof](PLAN.md#how-to-isolate-one-triple)
uses no model for the distribution of primes.

### Why the last width is necessary

For each n there are three-mark patterns with three different gaps
as close together as possible. The pattern and its mirror have the
same word counts through width K−1. Width K just reaches the three
marks in a changed order. At r=1 every separate histogram still agrees
because reversing a word preserves the number of marks. The paired
readings first differed at K on every tested length from 6 through 60.

## The hard examples

The [exact comparisons](triples.csv) check each recovery against direct
counts. On all binary rotation classes from 6 through 13 and r=1,1/2,2,
the only mixed ambiguity at each r was the same pair on twelve slots.
At 13 slots and r=1 the 632 classes gave just 380 diagonal signatures.
Pairing the widths recovered all 632.

| Pair from [157](../157-necklaces/) or [134](../134-six/) | Slots | First mixed difference at β | First at r=1 |
|---|---:|---:|---:|
| Long runs | 17 | 7 | 7 |
| Long runs | 137 | 7 | 7 |
| Ones far apart | 137 | 61 | 61 |
| Same triple counts | 12 | None | None |
| Same triple counts, doubled gaps | 24 | None | None |

Each row agrees on the entire tested diagonal for both retentions.
In the last two rows even extending both widths forever cannot help.

## Why five decimal places help

Use r=1 and divide each Y(s,t) by n s² t. At n=27 the 171 numbers
through width 18 gave the following [rounding test](noise.csv) on all
10,966 six-mark rotation classes.

| Decimal places | Different rounded lists | Pairs tied | Largest group |
|---:|---:|---:|---:|
| 3 | 10,931 | 35 | 2 |
| 4 | 10,965 | 1 | 2 |
| 5 | 10,966 | 0 | 1 |

Five places give absolute error at most 0.000005 per reading. The
[recovery bound](PLAN.md#what-if-the-readings-are-rounded) permits
any error strictly below 1/(27·18²·17), about 0.00000672. Here is
why it is stronger than simple rounding of the raw numbers.

* In the first column, undoing the normalization gives error below
  1/17. Round to the nearest integer. This gives m at the top.
* Every diagonal integer equals s m modulo six because q³−q is a
  multiple of six. The raw error stays below 18/17. Choose the nearest
  integer in that class.
* Subtract one third of the diagonal second difference from the first
  difference of column one to recover C(s). Since q² and q have the
  same parity, the parity of Y(s,t) is the parity of the sum of pair
  counts over the two tap lists. The remaining raw errors are below
  one. Choose the nearest integer of that parity.

The exact entries returned for every five-place list. Applying errors
at 99% of the bound to each entry of the mirror pair below also worked.
At 101%, the nearest-parity rule on entry (18,17) missed by two in
the direction of the error. This breaks that decoder. A separate
six-term subtraction for T(3,2) missed by half a unit when aligned
raw errors of 1/6 were used without first rounding the readings.

## One number out of 171

After scoring, we located the only pair still tied at four places.
It is exactly the [mirror pair from 126](../126-gaps/). The marks
have the same density and the same pair counts. The two directions
give opposite answers to a single comparison.

| Ring | Marked slots | Raw Y(18,9) | Four places | Five places |
|---|---|---:|---:|---:|
| X | 0, 4, 8, 13, 18, 22 | 877 | .0111 | .01114 |
| Y | 0, 4, 8, 13, 17, 22 | 875 | .0111 | .01111 |

The common denominator is 27·18²·9=78,732. **All other 170 entries
agree before rounding.** We can explain this for every n=6q+3 with
q≥2. Use [126 row eleven](../126-gaps/classes.csv) with short gap q,
long gap q+1, and orders 001101 and 001011. Write p=2q+1, so n=3p
and K=2p. These are mirrors with the same word counts through K−1.

At width K only one word on each ring has both ends marked.
Indeed the shortest changed four-gap order costs 4q+1=K−1 and
occurs once on each. Three gaps cost at most 3q+3, which for q=2
could equal 4q+1 only with three consecutive long gaps. Neither ring
has those. In the marked-end words the middle mark moves by one,
from delay p−1 on X to p on Y. All other delays agree.

Expand Y(K,t). Every term missing an end cancels by the shorter
word counts. The changed triple must use both ends and the middle.
If the short factor supplies an endpoint, both triples occur equally
often. If it supplies the middle, the other two taps have two possible
orders. The short register includes the changed mark on X alone
exactly at t=p. Thus the entire difference is **two units at (K,p)**.

The normalized gap is 2/(n K² p). At absolute error 1/(n K² p) both
rings can give the same midpoint data, so even an ideal decoder can
fail. This upper bound is less than twice the sufficient tolerance
above. This family and the identification of the lone four-place
collision are retrospective explanations.

## Reproduce

Use `python run.py 162` from the project root and
`python -B experiments/162-history/check.py`. The [driver](history.py)
works in the exact field of the chosen retention. The [checker](check.py)
uses integer polynomial products and direct counts. For the rounding
test, ties round upward. To locate the pair in a repeat run, group
the six-mark rings by the tuple of four-place readings. The two gap
orders above identify the unique group of size two up to rotation.
