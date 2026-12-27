# 474 · What if we have no upper limit on the count?

**No fixed number of brightness pictures always decides
Fibonacci membership or primality** when counts can be
arbitrarily large and each picture has some positive
error allowance. This remains true if we see the whole
ring and choose each observation time after studying
the previous pictures.

We only need evenly wound launches to show this. Their
brightness agrees everywhere on the ring at each time.
We assume a deterministic reader that must be right
for every allowed set of errors.

## One example, two possible counts

Try **1,346,269** turns and **1,357,969** turns. The
first is Fibonacci. The second falls between consecutive
Fibonacci terms. In the [three-picture test](tests.csv)
we allow an error of 1/32 in brightness after removing
the damping. Both counts can report the same three
values, shown here rounded.

| Picture | Time divided by πR | Common report |
| --- | --- | ---: |
| 1 | 1/3 | .250000 |
| 2 | (3−√5)/2 | 1.000000 |
| 3 | √3−1 | .319873 |

R is the ring radius 5/2. Picture 3 uses a different
time if the first report is above .5. We can separate
this particular pair easily once we know the two
candidates. The [extra times in the plan](PLAN.md#finite-checks)
put the true brightnesses more than .67 apart at one
of two observations.

The general result works the other way around. First
fix the reader. Then find two counts it cannot separate.
At large counts the brightness is close to a squared
cosine. Given any finite list of times we can find a
much larger count that puts this cosine almost back
where it started at **every** listed time. Building the
list from previous replies still leaves this possibility.

## Which cost has to grow?

| Conditions | Consequence |
| --- | --- |
| Any finite cap on pictures | Even arbitrarily small positive error allowances can leave the label ambiguous. |
| A fixed positive lower limit η on normalized brightness error allowances | A correct reader on exact replies at a positive example n must sometimes wait until at least ηn/6−1. |
| A fixed positive lower limit on **raw** brightness error allowances | Even unbounded waits cannot suffice. Damping weakens the signal. |
| Independent time errors alone, with a fixed positive allowance floor or a cap on pictures | The two waves can report zero everywhere. Each wave crosses zero very frequently. |

These limits concern individual pictures. A detector
that [monitors continuously from launch](../473-trigger/)
gets a different kind of information.

## The exception matters

With exact timing and progressively better brightness
precision, every **actual** count can get an answer in
finitely many readings even though there is no common
cap. At the [golden clock time](../452-native/), keep
halving the error allowance until the measured interval
lies entirely above or below one. The [proof](PLAN.md#a-necessary-exception)
guarantees success for pure launches from one million
turns onward.

Every finite run of reports equal to one could be real.
An endless run of ones cannot come from any single
allowed count. An impossibility proof that assumes
termination on that endless run would exclude a
working method. The [finite-cap argument](PLAN.md#why-the-cap-on-steps-changes-matters)
avoids that assumption.

## Checks

Two independent calculations agreed on 30 shared records
and [20 precision checks](controls.csv). Every forecast
passed. For the example count 1,346,269 the error bound
certifies a decision by step 40 with brightness allowance
2⁻⁴⁰. The clock-only example allows zero reports through
step 16 with time allowance 2⁻¹⁶. These are sufficient
bounds, and the two examples use separate error models.

    python run.py 474
    python -B experiments/474-aliases/check.py --details
