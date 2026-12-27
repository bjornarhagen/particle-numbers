# 508 · One camera can recover the count from three peak heights

**One extra height at a second brightness mark
resolves the ambiguity in [500](../500-placement/).**
This works for every allowed smooth launch from
ten million turns upward. The camera can stay
at any one point. It keeps no timestamps or
return numbers.

## How to watch

Use [500's golden angle](../500-placement/PLAN.md)
β=π(3−√5)/2 and its reflection π−β. With radius
R=2½ the two brightness marks are

    F = exp(−Rβ/2)       ≈ .22313529,
    G = exp(−R(π−β)/2)  ≈ .08830012.

Use the exact marks. Wait for .02, then watch
each rise to .05 and back to .02, recording
the maximum between these two crossings.

1. Keep the peak immediately before the first
   one below F and that first lower peak. Their
   spacing gives at most two consecutive possible
   counts, as in 500.
2. Keep watching until the first peak below G.
   Save its height too.
3. Use [the two phase tests](PLAN.md#reading-the-peaks)
   on the candidates. Exactly one survives.

This takes about .618n returns, compared with
about .382n before. The camera needs calibrated
brightness and continuous observation. The first
two readings require absolute error at most
.1/n². After those, the error can rise to
.009/n. Keeping three heights is a small memory
requirement in number of values. Their precision
and the work of watching the wave grow with n.

## Why the second mark helps

At the first mark, one extra turn shifts the
phase by about 1.2 radians. At the reflected
mark the shift is in the opposite direction,
after accounting for a whole peak interval.
To hide the extra turn at both marks the
ripple would need to change faster than its
derivative bound allows.

For example, 1,134,903,170 and 1,134,903,171
can give the same first two heights. For the
first [test](tests.csv), the second phase test
gives distances of about .525 and 1.417 radians.
Only the first is within .945.

## Can all three readings coincide?

Yes, if the later error allowance rises to
**.045/n**. The [controls](controls.csv) match
the third peak too. The largest required late
error bound times n was below .041036. In
every pair only the smaller count was Fibonacci.
The same construction extends to every Fibonacci
index from 45 onward by [500's bounds](../500-placement/PLAN.md#how-to-hide-one-extra-turn).
The offsets X₀,X₁ stay within the intervals in
the [construction](PLAN.md#checks-before-calculation).
With G<.089, K>4×10⁸ the larger scaled cost
is below

    .089 R[(.744 + 3×10⁻⁸)/4 + 220010/(4×10⁸)] < .042.

Thus the order 1/n in the later error allowance
matters. The constants leave a gap. The
ambiguity concerns these three stored heights.
Other parts of the movies can differ.

## Checks

All 60 tests recovered the count. All ten
larger-error pairs allowed common reports.
These are constructed heights with error bounds
for the actual peaks of the nonlinear wave.
Both calculations use the corresponding
first-marker routines from 500. One forms the
second phase directly and the other uses
Fibonacci displacement with binary intervals.
Neither reads previous result tables.

Run here with standard Python.

    python3 -B reflect.py
    python3 -B check.py --details

The first command regenerates both tables.
The second verifies every row. Omit
`--details` for the short report.
