# 349 · Could small wave cells settle the 72-block case?

**The early errors look small enough to try a full proof.**
We have tested only through time π/2, about 1.57.
The readings in [171](../171-split/) were at time
24. This test alone cannot tell us whether either
wave keeps its final turn count.

The two launches have 72 blocks with the same 16
marked. Each mark gives the wave one push or two
narrower pushes. The two choices put in exactly
the same energy. At time 24 the earlier grid tests
gave zero turns for one push and −1 for two.

## Let the grid travel with the pulses

The pulse formula changes at the breakpoints of
a polynomial. Draw lines to the left and right
from every breakpoint at the speed of the wave.
These lines form diamonds in space and time. A
rapid change can now travel along an edge instead
of moving from cell to cell across a fixed grid.

Fit a polynomial inside each diamond. Copy its two
outgoing edges exactly into the next diamonds.
Then substitute the polynomial into the wave equation.
The amount by which the two sides differ is the
**defect**. High powers of the polynomial can hide
between the points used to fit it. We estimate
their contribution separately.

For example, choose a ripple that alternates between
1/2 and −1/2 at the fitted points. Its cube there
equals one quarter of the ripple. Halfway in height
between zero and 1/2 the two expressions differ by
3/64. A [control](PLAN.md#controls-that-must-pass)
checked that the extra allowance catches this gap.

## What changed with the degree?

The first degree in the table applies along paths
from unmarked blocks and the second from marked
blocks. Each entry is the largest estimated defect
in the original wave equation over the 37 layers.

| Degrees | One pulse | Two pulses |
| --- | ---: | ---: |
| 12 and 24 | 7.09 × 10⁻¹² | 1.31 × 10⁻¹¹ |
| 16 and 32 | 6.85 × 10⁻¹⁷ | 1.44 × 10⁻¹⁶ |
| 24 and 48 | 1.38 × 10⁻²² | 1.28 × 10⁻²² |

We tried the [error estimate of 156](../156-persist/)
with a changing weight on the field error. Then
we asked what would happen **if** the largest
defect stayed this small up to time 24, the later
error growth rate were at most one and the weight
never increased. The test target for the error norm
was 1/4,096. The coarsest pair of degrees missed
it in both launches. The two finer settings passed
in both. With degrees 24 and 48 the projected
errors were about 2.09 × 10⁻¹¹ and 1.96 × 10⁻¹¹.
These estimates assume future bounds and omit
allowances for arithmetic error.

## Nine misses

Here is our reading of the [forecasts](PLAN.md#predictions-before-running)
after scoring.

* Four guesses concerned the extra allowance for
  hidden powers. At each of the two lower settings
  we expected it to dominate on some layer in both
  launches. It never did. The term from the fitted
  points must be multiplied by 4/h², about 525, in
  wave units. On the last layer of the coarsest
  two-pulse test the hidden term was about 4.5
  times the other term **before** that conversion.
* One guess concerned the two-pulse projection
  at degrees 16 and 32. It passed with room to spare.
  The [recorded exponent](layers.csv) of −16 puts
  it between 1/65,536 and 1/32,768.
* We expected two pulses to give a larger defect
  at every setting. The finest setting reversed
  that order. At this scale the hidden term on the
  last layer is below 10⁻²⁸ in both cases. We have
  no bound here separating the contribution of
  rounding from the remaining defect.
* We expected more updates for two pulses at all
  three settings. Their slowest cells took 11
  updates. One pulse took 12 on layer 11 each time.
  Its largest sampled squared radius on that layer
  was about 8.44 compared with 8.17 for two pulses.
  A larger radius can make the cubic force more
  sensitive even with a wider pulse. The data leave
  the cause of the extra update open.

## Reproduce the test

Run `python run.py 349` from the repository root.
This uses standard Python and a C++17 compiler
with signed 128-bit integers, arithmetic right
shifts and overflow checks as in GCC or Clang.
The [driver](diamonds.py) sets up the polynomial
maps. The [solver](solver.hpp) and [diagnostics](stress.cpp)
use integers in units of 2⁻¹¹⁶.

Run `python -B experiments/349-diamonds/check.py --details`
to audit the saved results without compiling. The
[checker](check.py) independently recalculates
defects on selected diamonds from [39,818 saved
nodes](probes.csv). It checks all [222 layer
rows](layers.csv) and the projections. The audit
relies on the reported maxima outside the saved
cells. To also regenerate and compare every field
using the same solver, run `python -B check.py --replay`
from the build folder printed by the run command.

In the layer table E and T give the two defect
terms. Divide by 2¹¹⁶, then multiply E alone by
4/h² and add T. Here h=π/36. U and H determine the
radius estimate. B0, B1 and B2 measure starting
errors. The last columns give the base-two exponents
rounded down for the running and projected error
norms, then the next mass in quarter units.
