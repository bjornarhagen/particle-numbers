# 564 · Reading the shape of the detector

In [560](../560-reference/) the same
intensity can indicate matching or
opposite signs at unknown readout offsets.
An exploratory calculation on those
outputs used three points at the same
time. Let L,M,R be the intensities to the
left, at the middle and to the right.
With spacing h define

    C(h) = (2M−L−R)/M.

At h=1/8, the 560 central positions
across the five times gave at most
.003663 for matching signs and at least
.004758 for opposite signs. The middle
tap never moved in that calculation.
This was a fit to previous results.

## Predictions before the new runs

For a smooth intensity I and small h,
C(h)=−h² I″/I + O(h⁴). Increase h to 1/2.
Multiplying the approximate midpoint by
16 suggests T=.067. Return matching
signs for C≤T. This requires just the
comparison L+R ≥ (2−T)M at a single
time and no initial intensity reading.
No data from the new runs may tune T.

1. Expect all 96 new launches correct
   at the central time and site under
   continuous coupling. Seek errors with
   the full 15 offsets, especially shifts
   in the middle position. Predict fewer
   misses than the fixed T=.57453 rule
   from 560 over all offsets.
2. Switch off the interaction at t=16
   and propagate the detector on its own
   for nearly four time units. Predict
   at least 90% correct at nominal
   timing and position, and more than
   90% of detector squared norm on x≤−2
   at every read. Report the fraction
   at t=16 as well. No residual coupling
   means no further input from u even
   if the reference pulse stays nearby.
3. Test the h² approximation at additional
   spacings. Predict that using the
   unadjusted threshold .067 at .375
   or .625 spacing will cause at least
   one new error, compared to .5.
4. Common positive gain should have no
   effect. Independent gain errors and
   additive errors should eventually
   dominate. Evaluate a ±.1% independent
   gain tolerance plus absolute error
   ±10⁻⁷ per intensity, at common gain 1.
   Compare with the exact extreme errors.
   Predict this loses some guarantees.

## Launch and offsets

Use 560 with b=1/n, n=24,48,72 and
first pulse shifts a/8 for a=−6,5.
Set the pulse amplitudes independently
to .67 or .74. Run all four signs.
At t=16 make two continuations with g=0
or g=2. Keep v, v_t, u and u_t unchanged
at the switch. Account for the energy
change. Read all three taps at

    t=20+j/16,  j=−2,…,2,
    x=−8.375+i/8,  i=−1,0,1,
    taps x−h, x, x+h.

The time and central position errors
are common to the three taps. No search
for the best time, position or spacing.
Measure the original center rule from
P=|v(9,0)|². Also score three control
spacings h=.125,.375,.625 with their
predicted thresholds .067(2h)². For
.375 and .625 retain the fixed threshold
answers as spacing error controls.

## Output

Both tables use the keys

    den,a,signal,reference,sigma,rho,g,j,i

in ascending lexicographic order with
amplitudes in hundredths and g the final
coupling. Each has 2880 rows. In tests.csv
append

    center,old,curve,answer,gain,robust

for M/P, old answer, C(.5), new answer,
signed relative gain margin and whether
the combined error test gives a strictly
positive margin (0 or 1). The relative
gain margin is σρ times

    [L+R−(2−T)M] / [L+R+(2−T)M].

In controls.csv append

    c1,c3,c5,a1,a3,a5,f3,f5

for the three C values in increasing h,
answers with adjusted thresholds and
the last two answers at fixed T. Save
nonintegral columns rounded in units
of 10⁻⁷. Calculate all decisions from
unrounded readings. Keep misses.

Use NumPy with 551 Fourier evolution and
556 scaled finite differences at two
resolutions each. Require agreement in
every decision and to 10⁻⁵ in scaled
readings and margins. Flag decisions
sensitive to numerical uncertainty. Check
sign reversal of positions and velocities,
edge errors at |x|≥40 below 10⁻⁷ and
relative energy drift below 10⁻⁵.
