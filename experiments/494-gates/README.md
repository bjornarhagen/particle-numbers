# 494 · The third brightness mark tells us when to stop

**Three calibrated marks suffice. Two never
guarantee a finite decision** with a positive
error allowance in this model. Two suitable
marks still give the right count if we can
inspect the entire infinite record.

Take the evenly wound wave of [489](../489-order/)
with n≥5. We have continuous observation.
The clock can speed up or slow down in any
continuous strictly increasing way that
eventually shows the whole evolution. The
detector can stretch the brightness scale in
the same way, fixing zero, one and the marks
we choose in advance. Each trace uses a fixed
clock and detector. Their calibrations can
differ between possible explanations.

The error is continuous and bounded in
**raw brightness before the detector**.
It must keep the input in [0,1]. We can even
require an exact start at one and limit zero.

## A concrete reader

Write X=exp(−5π/2), about .0003882.

| Calibrate | Purpose |
| --- | --- |
| X/32 | Separate one return from the next |
| X/16 | Confirm a rise even on the first weak return |
| X | Decide which returns to count |

Wait until X/32. Watch the next rise to X/16
and descent back to X/32. If the reading
exceeded X in between, count one and repeat.
At the first complete return that failed to
exceed X, stop. Halve the count and round up.

At five turns, for instance, we can count
nine or ten before stopping. Either gives five.
The [peak bounds](../491-tolerance/) put
return 2n−1 safely above X and return 2n+1
safely below it. All through those returns
even the weaker peaks clear X/16, and valleys
reach below X/32. The gap between the lower
marks prevents noise alone from faking an
extra completed swing. The [proof](PLAN.md#how-three-levels-solve-the-timing-problem)
also covers an exact touch of the upper mark.

### How accurate must the raw reading be?

With A=5π/4 the following absolute error bounds
suffice.

| Counts | Raw allowance |
| --- | --- |
| 5 to 255 | .05 X/n |
| From 256 | (A−6/n) X/n |

The decision rule needs no prior n. A common
smaller allowance .05 X/N also works if a
ceiling N≥n is available. The leading constant
A for large counts is sharp **for this triple**.
At N=n+1 and n≥10⁶, allowing A X/N on both
possible counts can give [identical entire
records](PLAN.md#how-much-noise-defeats-these-three-levels).
Small physical changes line up all three marks
with corresponding points on adjacent waves.
A change of response and clock then aligns
every intervening reading.

## Why two marks cannot certify the end

With X/32 and X alone, the full infinite record
reveals how many rises exceeded X, separated
by returns to X/32 after the first such low
reading. But when can we be sure no further
rise will come?

Take **any** two interior marks, even if we
know in advance that the count is one of
1,000,000 and 1,000,001. Give each possible
count any positive fixed error allowance.
The [construction](PLAN.md#why-two-cannot-certify-the-end)
makes one real record at the smaller count.

1. Show the true wave through its final high
   return to the lower mark, using launch if
   there was no high return.
2. After this, clip the signal a tiny amount
   below the upper mark and above a positive
   floor slowly decreasing to zero.
3. Given any proposed finite end of observation,
   make the larger wave reproduce the same
   beginning. Then let its clock run so slowly
   that its true brightness barely moves from
   the lower mark. Choose its detector so the
   tiny allowed changes there can produce the
   entire remaining visible range up to that end.

The larger-wave explanation can change with
the length of the movie. Whatever finite time
a reader chooses on the one real smaller wave,
the other count still fits. This is why allowing
a different waiting time on every input cannot
help. It also explains how a complete infinite
record can still settle the count.

## Post-plan deduction about displayed error

If the error is added **after** the detector
changes scale, any fixed finite list of interior
marks can fail even on complete infinite records,
for sufficiently large adjacent counts. This
allows different unknown detectors in the two
explanations and any positive displayed error
allowances, even decreasing with n.

To see why, [489's peak map](../489-order/PLAN.md#match-the-entire-record)
φ aligns the adjacent records, sending each raw
value z on the smaller one to φ(z) on the larger.
On interior values 0<φ(z)−z<.368/n. Take n
large enough that each marked z maps below
the next mark, including one as the last boundary.
Choose d positive below both error allowances
and every gap. An increasing piecewise linear
detector D on the larger wave can fix the marks
while sending every φ(z) to z+d. Let C interpolate
z+d back to z at each such point. Both maps
fix zero and one. Then C moves any value by
at most d, and C ∘ D ∘ φ is a detector on the
smaller wave fixing every mark too. The two
displayed traces now differ by at most d.
Their midpoint is permitted for both.

## Replay

All [12 examples](tests.csv) and [12 guard
checks](controls.csv) matched both computations
and all forecasts. At a million turns, extending
the shared prefix by one displayed time
unit uses a clock rate between 2⁻⁵⁴ and 2⁻⁵³
in this particular construction. Covering a
billion units instead is covered using 84 bits for the
rate. These are example clocks. The proofs cover
arbitrary finite observation and the stated ranges
of counts. The tables check the numerical margins
and parameters of the construction.

Run in this directory with standard Python.

    python3 -B gates.py
    python3 -B check.py --details

The first script rewrites both tables. The
second recomputes them by a separate method
without writing files. Omit `--details` for a
short report.
