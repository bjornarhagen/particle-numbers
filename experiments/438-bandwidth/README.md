# 438 · How many averages does a very uneven wave need?

**Four averages suffice at 400 sites**
for speed variation up to 100 turns
per lap. [432](../432-harmonics/)
gave a sufficient count of 14 with
the same sites. We changed how the
readings are combined. We also found
how the least number grows as the
grid gets finer.

## Try the four readings

Use one frozen ring with 1 through
100 turns. The local speed must
stay positive and within 100 of
the turn count. The starting angle
is arbitrary. Take 400 unit arrows
at equal intervals.

1. At each site multiply the next
   arrow by the complex conjugate
   of this arrow. The result is a
   unit arrow at their relative angle.
2. Average the 400 step arrows.
   Do the same with their squares,
   cubes and fourth powers. Take
   each power **before** averaging.
3. Rotate these four averages back
   by 90°, 180°, 270° and 360°
   respectively. Call their vertical
   components v₁ through v₄.
4. In radians estimate the mean
   step angle by

       π/2 + (224 v₁ − 72 v₂ + (64/3) v₃ − 4 v₄)/129.

5. Divide by 2π/400 and round to
   get the turn count. For a prime
   label use arithmetic or a lookup.

Every step angle belongs to the
half-circle from 0° to 180°.
The rotation puts its center at
zero for the calculation. The
four terms approximate the actual
angle on that whole interval.

Even if each complex average has
an error of magnitude up to 1/1,600,
the [error bound](PLAN.md#which-sufficient-order-works)
in radians is

    1/(4·129√2) + (964/387)/1,600 < .003.

This is less than half of one
count step, π/400. It costs 1,600
complex products and four complex
reports. Assume exact positions and
exact processing after those errors.

## Finite guarantees

Write J for the number of sites.
The count range ends at J/4.
Each column here fixes the allowed
speed error as a fraction of J.
The entries give **sufficient numbers
of harmonics**, the consecutive powers
used for the step averages.

| Sites J | J/12 | J/4 | 5J/12 | Prior rule at J/4 |
| ---: | ---: | ---: | ---: | ---: |
| 400 | 2 | 4 | 6 | 14 |
| 1,600 | 2 | 4 | 7 | 16 |
| 6,400 | 3 | 5 | 8 | 18 |
| 25,600 | 3 | 6 | 9 | 21 |

The new [orders](orders.csv) came
out the same with exact reports
and with errors up to 1/(4J).
The prior rule had its own [error
allowance](PLAN.md#finite-comparisons-before-scoring).
Use the exact case to compare them
on the same terms.

At speed error J/4, how many are
**necessary**? At 400 sites the
collision test here rules out one
report. [432's earlier examples](../432-harmonics/witnesses.csv)
already rule out **two** at all
four sizes. Their exact collisions
need speed allowances below 80,
247, 754 and 2,300 respectively,
all below J/4. At 400 sites this
leaves three open, and four work.
At 25,600 sites three reports
can miss a prime. Four and five are
open, and six work. The examples
giving identical reports work even
without measurement errors.

## Why the growth is logarithmic

The known speed bound restricts
the steps to an arc. On that arc
a [polynomial in the step
direction](PLAN.md#a-polynomial-for-an-arc)
can estimate the angle very accurately.
Off the arc the polynomial can
grow large. That freedom gives
much smaller errors where we need
it. For narrow arcs we can first
estimate their center from some
of the same readings.

For the reverse direction take
two waves with consecutive counts,
one prime and one even. [Move
groups of steps](PLAN.md#move-steps-without-changing-their-reports)
to move their angle totals apart
by one full turn while preserving
all the measured averages across
the pair. The proof tracks the
roots of a polynomial. Its size
outside the arc limits how far the
steps can move. These two arguments
agree to within a bounded number
of reports as J grows.

For fixed 0<c<3/4 and speed error
cJ, put b=min(2πc,π/4+πc) and
ρ=cot²(b/4). The least number of
reports, up to a bounded difference,
is

    [log J − (1/2) log log J]/log ρ.

Use natural logarithms. The same
formula holds for the full count
and for the prime label, including
errors up to 1/(J log log J) for
large J. We assume the instrument
starts at the first harmonic and
uses all consecutive ones. Other
choices of frequencies remain open.

The number of samples is still J,
and d averages take dJ complex
products. If we can read all J
individual angles, [a simpler
method](../432-harmonics/README.md#costs-and-limits)
can add the turns with constant
angular precision per arrow.

At c=3/4 a step can reach a whole
turn. [Half as many exact reports
as sites](PLAN.md#precision-work-and-endpoints)
suffice. Any positive error allowance
can now defeat every finite number
of reports.

## Checks

The [driver](bandwidth.py) and
[checker](check.py) agreed on
96 [weight calculations](weights.csv)
and 24 order comparisons. All 195
checks and forecasts passed.
Use standard Python from the project
root.

```sh
python run.py 438
python -B experiments/438-bandwidth/check.py --details
```
