# 576 · Reading beyond three matched carrier integrals

[567](../567-relay/) used two different
release times for a rounded energy and
momentum coincidence. [574](../574-coincidence/)
suggests a much stronger test. Can a
carrier pair with the **same** launch
settings, release time and nearly equal
integrals leave different records on C?
Test a single local threshold alongside
the whole field.

## Inputs

Use the final stage 1 row of 574's
tests.csv for α and q to 12 decimal
places. Do no further optimization.
Keep zero shift, b=11/96 and β=.66.
Use all four input signs. Independently
recompute Q and (E,P)/|Q| at release.
Predict less than 10⁻⁸ distance between
the ratios on the finer methods. Verify
that after free flight the small gap
persists to 10⁻⁶. Report measured
differences. This is a numerical match.

Follow 567's first protocol. Set g=0 at
q, clear u and u_t, keep v,v_t and start
the second coupling to fresh C at T=20.
At T+2 remove the interaction and erase
v and its velocity. Read C at T+4.
Also try each T=20+k/8, k=−2,…,2 and
read at T+4+j/8 for each j=−2,…,2.
Use each setting for both products.
No switch depends on any measurement,
external bit or input sign. Include
an uncoupled C control.

## Predictions

1. Flip ρ only. Predict raw intensity
   distance above 10⁻⁵ on x≤−2 for
   every T and read time. Compare
   (C,C_t) on the entire grid as well.
   Keep spacing 1/8 and norm squared
   equal to the sum of squares times
   the spacing. No normalization by b².
2. Use I=|C|² at x=−8.375, the 556
   position. Predict nominal product
   separation exceeding 10⁻⁵ there.
   Separately test a calibrated site,
   the left sample with largest absolute
   difference at T=20,j=0, first on
   ties. Calibrate each threshold using
   the midpoint and orientation at
   σ=+1,k=j=0. Return the closer label,
   ties to matching. Predict one timing
   offset defeats at least one rule.
   Report the worst signed intensity
   margins for both. The nominal pair
   is calibration, including its sign
   copies, and carries no unseen-label
   accuracy claim.
3. Reversing both signs must give identical
   C and C_t. Blocking v↔C must keep C
   in the vacuum. Require errors below
   10⁻⁷. Account for the work of both
   switches and both discarded fields.

## Tables

Use 100 tests.csv rows in ascending
order of the first four columns

    sigma,rho,k,j,image,state,fixed,site,best,
    margin1,margin2,answer1,answer2

Give raw pair distances, fixed intensity,
calibrated grid index (0 at −48) and
intensity, signed margins and answers.
Use 20 controls.csv rows in ascending
order of the first three columns

    sigma,rho,k,A,B,Q,gap,later,blocked

for the two release ratios, charge,
ratio pair distances at release and
T, and maximum blocked intensity error
over all five readings. Save ratio
diagnostics and other real values to
nearest units of 10⁻¹² in controls.csv,
10⁻⁹ in tests.csv. Decide from full
precision data. Keep misses.

Use NumPy and the two solver families
of 567. Step to the same q directly
with a final fractional step. Check
two resolutions each, discrepancies
below 10⁻⁶, identical sites and decisions,
total energy drift relative to launch
below 10⁻⁵ after accounting for the
switches, and boundary errors below
10⁻⁷ at |x|≥40.
