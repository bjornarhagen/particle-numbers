# 633 · Can the corrected reader survive near a true repeat?

In [626](../626-distortion/) the
corrected eight-peak reader made
no errors across 15,120 tests.
[630](../630-return/) proves some
nearby launches must fail for any
instantaneous reader. Challenge
the apparent success off the old
grid, without refitting the formula.

## Launch grid

Use the X,Y system and initial
conditions of 626. Nominal k=.25
and nominal ω=√(5/2) always for
the reader. Use a6 in

    50, 100, 125, 500, 2000, 4500

and A=a6·10⁻⁶. Vary actual k by
two schedules in this order within
each table, with the second index
increasing faster than amplitude.

* tests.csv has 48 rows. Set
  k=k*+jA²/100, j=−40,−34,−33,
  −32,−31,−30,−20,0 with k* of
  630. At a6=100 the roots proved
  to exist in 630 lie somewhere in
  the first-to-seventh bracket.
* controls.csv has 24 rows. Set
  k=.25+j·10⁻⁸, j=−73,−18,5,62.

The same columns in each file are

    a6 j raw train both gap state slope margin radius

Use peaks 0 to 7 for calibration,
8 to 511 as independent tests with
all 512 rival labels, using the raw,
train and both readers of 626.
Record miss counts. With the original
marker record the signed wrapped
angle difference at 456 from peak 0
and the normalized state distance

    √[(X−1)²+(Y−1)²+X′²+(Y′/ω)²]

there. For the corrected reader
record its slope correction, late
angular margin and simultaneous
angular radius in **corrected**
coordinates, as in 622. Use zero
for the last two on failing rows.
Scale all five continuous columns
by 10¹². Bound the corresponding
radius in raw angles including the
fit using the slope bounds for the
correction. Check perturbations
making the decision ambiguous.

## Predictions and checks

Expect the near-alias grid to break
the eight-peak reader even at one
of the three smallest amplitudes.
Expect the sign of the 456 gap to
flip across the j range at each
small amplitude. Expect much smaller
angular tolerances than comparably
small controls. Predict at least one
control failure at a6=4500 and at
least one improvement over the raw
reader in both tables. Examine
failures and near-ties individually.
Do not infer an actual repeat from
a small computed angle.

Use the two independent integrations
from 622 and its sharp pairwise
radius. Check the corrected phases
by inversion in two ways, plus an
independent search among neighboring
directions. Seek drift below 10⁻⁷,
agreement to 10⁻⁷ in continuous
quantities and agreement on counts.
Report misses and any ambiguous
counts. These are simulations.
Only the earlier certified results
and the conditional angular bounds
are proofs.
