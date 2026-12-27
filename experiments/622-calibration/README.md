# 622 · Eight peaks can fix one clock and spoil another

**All 2,520 later readings were
correct in the original five tests.**
Learning a small correction from
the first eight labeled peaks fixed
444 wrong readings in two detuned
clocks. With a deliberate error of
just .0001 radian on the seven
nonzero calibration peaks the same
procedure made **621 mistakes**.

We reproduced both results on the
rounded [600 table](../600-beats/tests.csv)
and on newly integrated trajectories.
The choice of eight readings came
from an exploratory comparison
of several lengths. These
first five runs are replications.
The [plan](PLAN.md) then set more
difficult tests in advance.

## What the decoder knows

Use the triangle of [600](../600-beats/).
Two fields equal 1+A(X+Y) and the
third equals 1+A(X−2Y). At each
maximum of X observe

    M = A(Y−iY′/ω₀),    ω₀=√(5/2),
    φ = arg M.

Here A=a6·10⁻⁶ and each coupling
is k=.25+dk7·10⁻⁷ unless specified.
Launch X=1 at rest, Y=1 at rest
except in the phase tests below.
The maximum at launch is label 0.
There are 512 possible labels.

Use m=8 or 32 consecutive **labeled**
calibration readings. These require
an origin, peak detection and a
short count. Angles are in radians.
Fit the correction to the nominal
angle per cycle by

    rᵢ = wrap(φᵢ−2πiω₀) into [−π,π),
    c = Σ i rᵢ / Σ i²,   b = 0,   0≤i<m.

For a free initial phase use the
ordinary line fit rᵢ≈b+ci with
intercept instead. This assumes
residuals stay on one suitable
branch. Both methods need a prior
rate and a phase convention.

Make a table of the 512 directions

    Pⱼ=b+j f,   f=2πω₀+c,    0≤j<512.

Return the nearest direction to a
single later observation. We keep
the calibration labels as rivals
too. The fit itself needs only a
fixed number of running sums. A
sorted table costs O(N log N) work
and O(N) entries with O(log N)
search per read. A direct scan uses
O(N) comparisons and can generate
one direction at a time.

The reader receives no later index.
Reversing the later order or skipping
every seventh later peak left each
retained label unchanged. Missing
a peak **during calibration** had
a different effect. Omitting peak 3
without correcting the following
labels made all 503 later decisions
wrong for each original m=8 test.
This acquisition error is expensive
even with perfect angle sensing.

## Sharp angular tolerance for a given trajectory

Treat the measured phases here as
fixed exact inputs. The dynamics
used to obtain them are numerical.
Suppose the clean reader has every
later label strictly correct. Allow
independent additive errors of size
at most e in calibration and test
angles. We find the first e at
which a competitor can tie a true
label. No distribution is assumed.

Below the first wrap discontinuity
the fitted parameters change by

    Δb = Σ uᵢ Δφᵢ,     Δc = Σ wᵢ Δφᵢ.

For known origin uᵢ=0 and wᵢ=i/Σj²
over the fit window. For a free
origin put h=(m−1)/2. Then

    wᵢ=(i−h)/Σ(j−h)²,    uᵢ=1/m−h wᵢ.

For any later n and rival j≠n,
equality of cosine scores factors
into two possible events. Either
Pₙ=Pⱼ modulo 2π or φₙ is on a
bisector of their directions.
Write dist(x,L) for distance to
the nearest multiple of L. The
respective sharp thresholds are

    dist((n−j)f, 2π) / (|n−j| Σ |wᵢ|),
    dist(φₙ−b−(n+j)f/2, π)
       / (1 + Σ |uᵢ + (n+j)wᵢ/2|).

Indeed for each linear form the
largest perturbation equals e times
the sum of absolute coefficients,
attained by choosing the signs.
The extra one in the second line
accounts for the test reading. Take
the smallest value over both lines
and all pairs. Below it the strict
ordering against every rival persists
by continuity. At it at least one
pair ties. The [driver](calibration.py)
checks this minimum lies below every
fit wrap distance in the successful
tests. The [checker](check.py) also
constructs a perturbation attaining
the limiting equality. For late
errors alone the second numerator
without division gives the threshold
after minimization.

This explains the sensitivity of
the early fit. For known origin
Σ|wᵢ|=3/(2m−1). A common bias on
peaks 1 through 7 changes c by
one fifth of the bias. By label
511 the shift is 102.2 times the
original error. The table can also
change its ordering.

## Predictions and failures

At a6=100 the first five runs had
zero clean misses for both lengths.
For m=8 the fit and later readings
may jointly tolerate much less error
than later readings alone.

| dk7 | Nominal misses | Rotated fit misses | Late margin | Joint radius |
|---:|---:|---:|---:|---:|
| −10 | 247 | 242 | .001604 | .00002122 |
| −1 | 0 | 86 | .002014 | .00003540 |
| 0 | 0 | 68 | .001470 | .00002589 |
| 1 | 0 | 57 | .000927 | .00001638 |
| 10 | 197 | 168 | .002583 | .00004531 |

At m=32 the same bias on readings
1 through 31 left all five sets
correct. The smallest joint radius
rose to about .0000991. Passing
one specific perturbation above
that radius is possible.

**A timing prediction failed.**
Delaying just the nonzero calibration
readings by .00001 physical time
units gave no errors for either
length in these five runs. This is
consistent with a roughly .0000158
radian shift, below even the smallest
listed radius. Delaying just the
later reads produced no misses in
any cleanly successful test. These
are individual offsets, without a
peak-finding noise model.

### Additional challenges

* At dk7=−37,−6,4,23 and a6=100,
  the m=8 fit reduced 1,036 errors
  to 56. The m=32 fit reduced 1,029
  to 46, on a smaller test set.
  All remaining errors came from
  dk7=4. The linear ratio here is
  close to 721/456. The last 56
  labels have rivals exactly 456
  indices earlier. The minimum
  separation in the new clock can
  matter more than the nominal
  size of the detuning.
* At nominal coupling with a6=300,
  1000 and 3000, m=8 gave three,
  107 and 418 errors respectively,
  versus zero, 48 and 432 nominally.
  Calibration sometimes made a
  working decoder worse. The m=32
  fit still missed 192 at a6=3000.
* In runs 12 and 13, dk7=4 with
  Y=cos θ and Y′=−ω₀ sin θ at
  launch and θ=−.8,+.8 radians.
  Forcing the zero origin missed
  all 504 later labels with m=8.
  Fitting b reduced these counts
  to 57 and 56. This tests a change
  of launch as well as an unknown
  phase relative to the reader.
* In runs 14 and 15 the coupling
  changed at time 1280 from nominal
  to dk7=−10 or +10. The change in
  energy per unit length at the
  external switch was about
  −3.44 × 10⁻¹⁴ or +3.44 × 10⁻¹⁴.
  The old m=8 fit then made 46 or
  56 errors. This step tests one
  kind of drift. No recalibration
  occurred.

These results concern the stipulated
phase decoder. More of the state,
another reader or a different range
of labels could give other answers.
A known counter range is itself
information. At A=.0001, a .0001
radian marker rotation costs about
10⁻⁸ in physical marker distance
for a normalized marker near one.

## Checks

Run `python3 calibration.py` and
`python3 check.py --details` with
standard Python and the neighboring
600 folder. The [tests](tests.csv)
store b,c, late margin and joint
radius in 10⁻¹² radians. The
[controls](controls.csv) store miss
counts in the order of the plan.
The skipped calibration test has
one fewer test label, and the late
drops omit multiples of seven.

The driver uses the 600 Taylor
coefficients in site displacements.
The checker uses 600's independent
extrapolation in X and Y, rescans
all directions by projection and
visits peak locations by fresh
partial steps. Both enforced peak
spacings between 5 and 8 and relative
energy drift below 10⁻⁷ on either
side of any switch. The checker's
largest relative drift was below
2.3 × 10⁻¹². All counts agreed,
with angular differences below
3.6 × 10⁻¹² rad. Numerical agreement
does not certify these trajectories
or the number of peaks in continuous
time. The formal bounds for one
nominal preparation in [605](../605-counter/)
apply to its own reader.
