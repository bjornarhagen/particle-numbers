# 243 · Choosing later readings from earlier answers cannot beat the limits

**Eight and nine adaptive measurements have the same sharp
error limits as fixed measurements on sufficiently long rings.**
This fills the two gaps in [238](../238-adaptive/). In this
family, even a strategy designed for a specific known length
cannot do better in the worst case.

Use [148's signed groups](../148-mixed/), winding at grid tick
2,100 and the 55 means of [233](../233-minimum/). The observer
may choose each new pair of widths from the earlier answers.
Errors may vary arbitrarily within their bounds. The table
combines results from [237](../237-short/), [238](../238-adaptive/)
and this test.

| Maximum queries | Error per mean allowing ambiguity | Adaptive exclusion from n |
| ---: | ---: | ---: |
| 6 | 0 | 13,577 |
| 7 | 1/(700n) | 21,504 |
| 8 | 1/(600n) | 25,606 |
| 9 | 1/(384n) | 61,528 |
| 10 or more | 1/(300n) | 69 |

All the positive thresholds with **strictly smaller errors**
have working [fixed decoders](../233-minimum/README.md#simple-decoders-found-after-scoring)
for every n≥69. The lengths in the last column suffice to
prove ambiguity at equality. No earliest lengths are known
here for budgets six through nine.

## What changed the answer

Start with one central ring. If a strategy asks about windows
of widths s,t with 1≤t≤s≤10, multiply the true mean by
n s²t to get its integer count Y(s,t). With μ twice n times
the error allowance, set L=⌊μ s²t⌋. Respond with the mean
corresponding to a count shifted by **L/2**. Use **−L/2**
instead at these pairs.

| Budget | Pairs with negative shift | Alternative rings |
| ---: | --- | ---: |
| 8 | (9,4), (9,5), (10,9) | 411 |
| 9 | (8,3), (8,4), (8,5) | 1,316 |

A ring can share such an answer if its count change from
the center lies in [0,L], or [−L,0] at a reversed pair.
The [signed gap tables](shifts.csv) describe possible changes
with different winding. The central ring has enough gaps of
every type to realize any one of them at the same length,
using the [construction in 238](../238-adaptive/PLAN.md#one-actual-central-ring-for-all-the-displacements).

Follow the strategy on these replies. No set of eight or nine
questions respectively can rule out every alternative. At least
one other ring can therefore give **the same replies along the
whole path**, forcing the strategy to give the same answer
for different windings. These replies can be fixed even before
the first question. By [238's randomization argument](../238-adaptive/README.md#choosing-readings-at-random)
some fixed ring with fixed errors then causes failure with
probability at least 1/412 or 1/1,317 respectively, even with
randomized queries. These probability bounds may be loose.

## Why reversing just one answer failed at eight

[The plan](PLAN.md#why-these-signs) used the failed menus of
238 to predict that reversing only (10,9) would work at eight.
It breaks the old obstruction, but two further constraints
appear. The following explanation uses the new results.

Write Δ for the raw change at an alternative ring, Aₛ=Y(s,1),
Lₛ=Y(s,s) and k for the number of groups. Put Yₛₜ=Y(s,t)
when s is a single digit. The [attempts](attempts.csv)
gave two menus. Each includes Y₇₃, Y₉₈, A₁₀ and Y(10,8).

| Other four readings | Winding change forced by the menu |
| --- | --- |
| Y₆₂, L₇, Y₉₅, Y(10,4) | ΔY₉₅ − ΔY(10,4) |
| A₁, Y₇₂, Y₉₄, Y(10,5) | ΔY₉₄ − ΔY(10,5) |

In each row the two changes on the right have magnitude at
most one and the **same parity**. If both must be nonnegative
they are equal, forcing ΔW=0. Reversing (9,5) removed the first
obstruction. Reversing (9,4) too removed the second. The third
attempt passed the full test. At nine the three proposed sign
changes worked on the first attempt.

### Checking the two constraints

Use the [coefficient table](../233-minimum/readings.csv)
and let C₅ count pairs at distance five. For both menus
ΔY₇₃=ΔA₁₀=0. For the first, ΔY₆₂=0 and |ΔL₇|≤1.
As L₇≡21k modulo six, ΔL₇=0 and Δk is even. Also
Y₆₂=18k+3C₅, forcing ΔC₅ even. For the second, Δk and
ΔY₇₂ vanish. Then ΔL₇ vanishes since L₇=35k+2Y₇₂.

For both, ΔL₁₀−ΔL₉ is divisible by six. It equals
ΔY(10,8)−ΔY₉₈ since ΔA₁₀=0. Both changes here have
magnitude at most two. Thus ΔL₁₀=ΔL₉. Insert these facts
in the [seven-reading pilot identity](../233-minimum/PLAN.md#compute-the-integer-from-the-measurements).
This gives the first expression directly. For the second,
use ΔY₆₂=3ΔC₅, ΔY₉₅=ΔY₉₄ and
ΔY(10,5)=ΔY(10,4)+5ΔC₅. Finally the coefficient table gives

    Y₉₅ − Y(10,4) + A₁₀ ≡ C₅    (mod 2)
    Y₉₄ − Y(10,5) + A₁₀ ≡ 0     (mod 2).

This verifies the parity step in each menu.

## Recheck

Run `python run.py 243` to stage the 233 tables and the 238
search code. Use `python -B experiments/243-feedback/check.py`
for the independent verification. The checker counts directly
on signed gaps, tests all 55 readings, and verifies by integer
elimination the excluded ranges of offsets in each failed
attempt. The corresponding fixed menus detected every pair
at 99% of the error threshold. No new wave integration is used.

In [attempts](attempts.csv) and [coverage](coverage.csv)
number pairs from zero in increasing s then t. An offset entry
`j=a` means that pair j shifts by L/2−a. Omitted a values
are zero. A box entry `j=l:h` excludes the indicated interval
in conjunction with the other entries on the row. Omitted
coordinates there are unrestricted. The displacement vectors
in [shifts](shifts.csv) follow the thirteen columns of 233.
Edges are sorted by spacing, then left and right signs, with
negative before positive.
