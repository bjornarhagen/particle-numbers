# 477 · Wait for the frequency drift, then read the bits

**One camera can recover the whole count in a single
forward run, with no upper limit on the count.** This
works for an evenly wound launch starting at one million
turns or more. The clock and processing are exact.

There is a large cost hidden in the word *brightness*.
We allow errors of .001 **after** removing damping.
At one million turns, the reader needs only 37 pictures.
At its final observation the corresponding raw error
budget is so small that a bound of 2⁻ᵇ needs
**b = 185,775** to meet it.

## What the camera watches

The main oscillation nearly completes a whole number
of brightness cycles every πR units of time. Here
R=5/2. There is a small frequency correction from
the wave equation. That correction accumulates.

1. Read at πR, twice that time, four times, and keep
   doubling. Stop at the first reading below .9.
   The delay tells us a range for the count. For
   example, a first drop at 32,768 times πR puts
   the count between 491,520 and 1,245,184.
2. At each subsequent step use the binary digits
   already known to choose when to look next. The
   two possibilities for the next digit put the
   brightness on opposite sides of .5. If they would
   land too close to .5, move the observation a little
   later. Read from the lowest digit upward.

All times increase. The [proof](PLAN.md) bounds the
difference between the oscillation model and the
nonlinear wave at **all times**, including the long wait.
It also accounts for the changing phase during the
digit readings.

## Why moving the observation matters

Try 1,740,803 and 1,740,807 turns. The first two binary
digits from the right agree. At the time for the third
digit, both counts can give **exactly .5 as the reported
brightness**, within the allowance. They can share every
previous report too.

The reader sees this risk in advance. Moving the third
digit reading slightly later gives a brightness gap
between .88 and .90. All nine [pairs tested](controls.csv)
showed this effect at the third digit.

## What we pay

| Starting count | Pictures | Last time, approximately | b for the final raw error bound |
| ---: | ---: | ---: | ---: |
| 1,000,000 | 37 | 257,524 | 185,775 |
| 1,346,269 | 39 | 514,891 | 371,426 |
| 63,245,986 | 49 | 16,471,205 | 11,881,474 |
| 1,000,000,000,000 | 77 | 269,860,754,412 | 194,663,386,071 |

The last column gives the least b for which 2⁻ᵇ is
at most .001 exp(−t/2). It measures the absolute error
scale in the raw squared length. It does not measure
how many significant digits a floating-point number
needs. Damping makes even a fixed absolute noise floor
a serious obstacle.

At fixed normalized accuracy the last time grows in
proportion to the count and the number of readings
grows logarithmically. [474](../474-aliases/) and the
[counting argument](PLAN.md#costs-and-limits) explain
why neither order can improve in the worst case.
These bounds apply to this measurement model.
Uncertain times and unknown launch ripples remain
outside the recovery guarantee here.

## Checks

All [27 synthetic records](tests.csv) gave the correct
counts and every forecast passed. The records include
alternating errors that fit the actual wave by the
uniform bound. The two calculations agreed on every
row, including the nine additional pairs.

    python run.py 477
    python -B experiments/477-strobe/check.py --details
