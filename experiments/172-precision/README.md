# 172 · The exact margin for reading two widths together

**On 27 slots the sharp error threshold is 1/78,732 per reading.**
Stay strictly below that and we can recover the whole table of directed
triple counts. At the threshold two different tables can explain
exactly the same observations. Twenty of the 171 measurements can
be dropped without changing this answer.

Take any binary ring of length n≥6. At each site i count the marks in
the s slots ending there. Call this count hᵢ(s). Keep the following
[paired readings](../162-history/), now using equal weights.

    Y(s,t) = Σ_i hᵢ(s)² hᵢ(t),       y(s,t) = Y(s,t)/(n s² t),
    1≤t≤s≤K=floor(2n/3),              h=floor(n/3).

Allow arbitrary independent errors on the **normalized** y(s,t). The
exact threshold is

    ε = 1/(n K² h).

The quantity recovered is T(d,j), the number of marked sites with
marks d and j slots behind them. At prime length that identifies
the whole input up to rotation. Other lengths may allow different
inputs with exactly the same T, even with zero error.

## How to force failure

Place three marks on 27 slots with gaps 8,9,10. Compare with the
mirror having gaps 9,8,10. Only an 18-slot window can see all three
marks in the available measurements. Its two endpoints must be marked
and the middle mark lies either eight or nine steps back.

Compare Y(18,t) on the two rings. If the short factor uses one end,
the other two factors can use the middle mark in either case. If the
short factor uses the middle mark, it sees a difference only at t=9.
The two remaining factors can exchange ends. That gives a difference
of exactly **two units in just one place**.

The normalized gap is 2/(27·18²·9). An observer who receives the
midpoint of the two lists can be exactly ε away from each. No decoder
can guarantee which is right. The same issue occurred with [six marks](../162-history/README.md#one-number-out-of-171).
A comparison by [three gaps](PLAN.md#why-a-better-tolerance-is-impossible)
works at every n. If n leaves remainder two upon division by three,
a second difference survives at t=h+1. Its normalized size is smaller.

## Why the wider windows do not cost more precision

Recovering the integer Y(s,t) means multiplying the observed number
by n s²t. This magnifies the errors most in the far corner of the
measurement table. The key step is to **skip that corner**. Keep the
first column and the diagonal, then keep interior entries only when

    s+t ≤ n                    for n divisible by three,
    s+t < n                    otherwise.

At errors strictly below ε the first column rounds to integers
correctly. On the diagonal the residue modulo six is known from the
number of marks. These two parts together give every pair count. Pair
counts give the parity of every Y(s,t). At the retained interior
entries the raw error is below one, so rounding to that parity is
exact. The [bounds](PLAN.md#how-to-omit-less-precise-readings) explain
how the floor in h enters.

How can we skip whole measurements? Treat three marks as the three
gaps between them around the ring. Moving the starting mark changes
the order cyclically and leaves the count unchanged. Read shorter
spans first. Then many of the counts needed for the wider windows
already appear under a different name. The sum of each row is known
from the diagonal. Another sum is known by fixing one pair and
counting all possible third marks. When the two remaining gaps add
to 2c−1 with both at most c, they can only be c and c−1. One order
is already known, so subtraction determines the other. The [proof](PLAN.md#why-the-missing-part-is-redundant)
specifies the order of these subtractions for every length.

## What the checks covered

| Slots | All entries | Retained | Sharp threshold | Inputs in the error test |
|---:|---:|---:|---:|---:|
| 6 | 10 | 9 | 1/192 | 14 |
| 13 | 36 | 32 | 1/3,328 | 632 |
| 27 | 171 | 151 | 1/78,732 | 10,966 |
| 137 | 4,186 | 3,657 | 1/51,052,365 | 4 |

We compared [all distinct triple tables](distances.csv) through 13
slots with both measurement lists. The smallest maximum coordinate
difference always equaled 2ε. Both lists gave one closest pair at six
slots and two at every later tested length through thirteen. For all
195 lengths from six through 200 we checked [the witnesses](witnesses.csv)
and independently eliminated unknown cyclic gap counts from the retained
equations. In each case removing (K,h) from the full list reduced the
separation of the witnesses.

The [error tests](margins.csv) recovered every triple count at 99%
of ε with alternating signs and with those signs reversed. At 27
slots they covered all six-mark inputs up to rotation. At 137 they
covered the two pairs from [157](../157-necklaces/). A 101% error at
(K,h) shifts the nearest integer of the right parity by two in the
direction of the error on the three-mark examples. The midpoint
argument gives the stronger conclusion at exactly 100%.

From the project root use `python run.py 172` and
`python -B experiments/172-precision/check.py`. The [driver](precision.py)
decodes the retained entries explicitly. The [checker](check.py) uses
integer bit counts and a separate elimination argument. The margin
assumes the same-site products above, equal weights and an independent
absolute error bound. A different choice of measurements, normalization
or noise model need not have the same threshold.
