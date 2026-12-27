# 625 · Which second rhythm is most useful?

Test a golden angle.
Compare it to the established clock
and alternatives under identical
budgets. We choose each ratio in
advance by changing the coupling.
No claim of spontaneous selection.

## Ratios and linear benchmarks

Use ids 0 through 7 respectively for

    √(5/2),  (1+√5)/2,  √2,  √3,
    π/2,     829/512,   809/512,   13/8.

The golden ratio gives the negative
of the golden angle modulo one turn,
which has identical gaps. Take
N=2ᵇ for b=2,…,16 and find

    min |dρ−p| for 1≤d<N and p integer.

Use the first minimizing lag. In
tests.csv write 120 rows in id
then N order with integer columns

    id N d p low high

giving an enclosing interval in
10⁻¹⁵ turns at most one unit wide.
Use integer or rational bounds and
independent verification. Predict
the two 512-denominator choices
are jointly optimal at 512, but
collide at 513. Predict √3 beats
the golden ratio on gap at 512.
Contrast this with worst returns
across large unknown horizons.

## Full dynamics

Use the same X,Y launch as 600,
both 1 at rest. For each nominal
ratio ρ use k=(ρ²−1)/(2ρ²+1).
Match nominal energy per unit length
to 9·10⁻⁸ by solving for the positive
amplitude A. Reuse this A when the
actual ratio changes by h·10⁻⁶ for
h=−4,0,4. Record energy changes.
Read Y−iY′/√(2+2k) using the
nominal marker frequency throughout.
Take 512 peaks including launch.

Use the nearest of 512 angles.
Allow M=0,8,32 initial labeled
samples before the independent
tests M,…,511. With zero samples
use nominal phases. Otherwise use
the anchored fit from 622. Count
ambiguous labels as errors. Thus
the nominal 13/8 reader always fails.
For a cleanly successful row use
the 622 simultaneous angular error
radius. Convert conservatively to
an absolute error radius in the
physical marker via A times the
minimum marker modulus times the
sine of that radius. Compare both
10⁻⁹ and 10⁻⁷ marker errors with
and without 10⁻⁵ timing error.

In controls.csv write 72 rows
in id,h,M order with columns

    id h M amplitude energy time misses angle absolute

Scale amplitude by 10¹², energy
and absolute radius by 10¹⁵, time
of the last peak by 10⁶ and angular
radius in radians by 10¹². Use
zero radii when already wrong.
Compare actual observation times,
phase and velocity costs, training
burden, dynamics and choice of
ratio. No timing guard is implied
by the angular radius alone.

Predict at least one tuned rational
beats the golden design at h=0,M=0,
and that both the golden design and
a tuned rational have at least one
success at nonzero h after calibration.
Try to falsify the linear ranking.
Do not count recovery after training
as free. Use fresh full trajectories,
the two independent integrators and
checks of 600 and 622. Require
relative energy drift <10⁻⁷, peak
separation between 5 and 8, compare
continuous quantities to 2·10⁻⁶
or better. Retain any mismatches.
