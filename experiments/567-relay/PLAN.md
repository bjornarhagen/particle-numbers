# 567 · Can a moving detector write to a fresh field?

In [565](../565-release/) a detector
carried information about a sign product.
Here we test a second interaction,
without decoding, feedback or a switch
that depends on the data. Test a fixed
sequence of the [existing equations](../551-packets/).

## Fixed schedule

1. Launch the [565 pulses](../565-release/PLAN.md)
   in u with signs σ,ρ. Use n=28,56,
   a=−4,4 and ordered amplitude pairs
   (.65,.72), (.72,.65), with all four
   signs. The probe amplitude is b=1/n.
   Couple u and v with g=2 until t=16.
2. Set g=0 and remove the old signal
   from the active pair. Keep both v and
   v_t. Fly freely for 2,4,6 units in
   separate trials. Each schedule is
   the same for all signs and launches.
3. At T=18,20,22 respectively place a
   fresh field C=1 with C_t=0 in the
   first slot. Couple C and v with g=2
   for two units. No readings enter
   this operation. It acts wherever the
   fields overlap.
4. At T+2 set g=0. Remove v and fly C
   alone until T+4. Score C only after
   the transfer protocol is complete.

Track work of the switches and energy
removed with each discarded field. Test
retaining u,u_t during the free flight,
with g=0, and replacing both only at T.
Compare v,v_t then with early removal.
As controls, block the second interaction,
or replace the carrier at T with an
independent copy evolved from launch
under g=0. This reset keeps the original
carrier charge and its flight duration.
It requires a separate preparation.

## Predictions

* Initially C_tt=−2|v|². Two v profiles
  with different intensities produce
  different early responses. Test whether
  that distinction persists at finite
  times. Flip ρ alone. Predict distances
  above .001 for carrier intensity at T,
  complete receiver state at T+2 and T+4,
  and receiver intensity at T+4. Use
  a common spacing 1/8 and norm squared
  equal to the sum of squared differences
  times spacing. Divide distances by b².
  Use the whole line for (C,C_t) and
  x≤−2 for intensities.
* Use the profile 1−|C|² at T+4 on the
  left divided by its norm. Calibrate
  only on n=28, a=−4, amplitudes .65,.72,
  σ=+1 at T=20. Score the projection on
  the unit vector in the direction of
  matching minus opposite. Return matching
  if nonnegative. Predict at least 24 of
  28 other T=20 trials correct, excluding
  the two calibration trials and their
  conjugate copies. Look for errors
  applying that unchanged rule to other
  delays. No calibration or decision
  occurs between the interactions.
* Reversing both signs should conjugate
  the original u and leave the outgoing
  carrier and receiver identical. Predict
  no sign difference from the reset
  and no receiver response at all when
  the second interaction is blocked.
  Test leakage below 10⁻⁷ in the
  scaled fields.

## Challenge from 566

At n=30, a=−5, amplitudes .68,.71
reproduce the [two releases](../566-invariants/README.md#what-if-release-is-possible-only-on-clock-ticks)
q/1024 for q=15281 and 13624. Use
**each** release on all four sign choices.
Start C at T=20 throughout. Check that
the energy and momentum divided by
absolute charge, rounded to 16 fractional
bits, agree at (154276,−137322) for
matching at q=15281 and opposite at
q=13624. Predict the two resulting
receiver intensity profiles still differ
by more than .001. Also compare the same
input at different releases to check
for a timing cue. This selected pair
alone cannot establish sign transfer.
The fixed-schedule experiments test that.

## Tables and verification

For both files use these keys in ascending
order with mode 0 for the 96 main cases
and 1 for the eight challenges. Express
amplitudes in hundredths and q in units
of 1/1024, including q=16384 for t=16.

    mode,den,a,signal,reference,sigma,rho,q,T

In tests.csv append

    A,B,carrier,write,after,image,projection

for the two unrounded release ratios,
four distances and the receiver score.
In controls.csv append

    switch1,discard1,switch2,discard2,reset,change,blocked

for signed work and positive discarded
energies in chronological order, then
scaled left receiver intensity norms
of the reset response from vacuum,
the main result minus the reset, and
the blocked response from vacuum. Save
observables to nearest units of 10⁻⁸.
Use full precision for the 16-bit test
and all decisions.

Use NumPy with 566's Fourier and independent
scaled finite-difference solvers. Use
two resolutions each and short 1/1024
steps around off-grid releases. Require
agreement to 10⁻⁵ in observables and
identical decisions. Check stepwise
energy accounting with error below 10⁻⁵
relative to initial total energy and
edge errors below 10⁻⁷ for |x|≥40.
Report failures as well as successes.
