# 560 · Does a two-reading threshold transfer to new launches?

[556](../556-parity/) chose one detector
site using two calibration launches.
The calibrated threshold failed on two
of the deliberately shifted trials.
After inspecting **all** the 556 results
we saw that .57453 would have worked on
that entire grid. Freeze that threshold
and the original site **before** trying
the following unseen conditions.

## Measurements

Keep 556's incoming pulses, constant g=2
and detector launch. Let P be the initial
detector intensity at x=9 and Q the later
one at x=−8.375 and t=20. Initially
P=b². Read P from the field, without
supplying b to the comparator. Return +1
for Q≤.57453 P and −1 otherwise. The
target is σρ. Put I=Q/P and track the
signed margin m=σρ(.57453−I).

## New grid

* Nominal pulse amplitudes .70 and .70.
  Use denominator n=20,40,80 with b=1/n
  and first-pulse spatial shift a/8 for
  a=−7,−3,3,7. Use all four σ,ρ. These
  are 48 new main trials.
* Amplitude challenge. Take n=20,80
  and a=−7,7. Change each pulse amplitude
  independently to .63 or .77. Use all
  four σ,ρ. These are 64 new trials.
* For every launch additionally score
  the output read at x=−8.375+i/8 and
  t=20+j/16 for i=−1,0,1, j=−2,…,2.
  This is a sensitivity test. The reader
  never selects the best position or time.

## Gain and bias controls

Evaluate the actual comparison with
Y₀=G P+B₀ and Y₁=G(1+d) Q+B₁.
Assume recording P has no effect on the
simulation. Include G=.1,1,10 and
independent fixed dark levels B₀,B₁=±.001.
Subtract the two measured dark levels
before comparing. Also test what happens
without subtraction. No assumption of
linearity beyond this readout model is
implied.

With corrected offsets check the largest
adverse d in magnitude, m/I when m>0.
Consider drift |d|≤.01 with each dark
measurement or reading leaving combined
additive error at most 10⁻⁷ per channel.
At each G use a strict test for guaranteed
success. Check the full set of extreme
signs against the analytic bound. State
what fails when the gains of the two
channels vary independently.

## Predictions

1. For nominal amplitudes at the fixed
   t,x expect all new sign products correct
   with positive margin. Predict all stay
   correct at common arbitrary G>0 with
   exact dark subtraction. Predict at least
   one wrong comparison with the tested
   dark levels uncorrected.
2. Predict some main launch loses a
   guarantee under the combined drift and
   bias errors above at the smallest G.
   Seek a failure of the new threshold at
   some changed pulse amplitude or shifted
   output read. Report each total even if
   the full grid passes.
3. Reversing both signs should leave all
   detector intensities identical. Count
   these pairs as symmetry copies in any
   interpretation of the results.

## Tables

Write tests.csv by nominal then challenged
grid, increasing n, a, signal amplitude,
reference amplitude, σ,ρ. Save 112 rows
at nominal readout. In controls.csv use
the same order with each launch expanded
by j then i in increasing order, including
the central repeat, for 1680 rows. Use
the same columns

    grid,den,a,signal,reference,sigma,rho,j,i,intensity,margin,
    answer,drift,robust,raw_wrong

Use grid 0 or 1, the denominator and shift
integer a, pulse amplitudes in hundredths,
signed inputs and read indices, I and m,
the nominal answer, the signed ratio m/I,
the count of the three gains with strict
robustness, and the number of errors
without dark subtraction among the twelve
cases at d=0. Round I,m,m/I to nearest
in units of 10⁻⁷.

Use the Fourier method of 551 and the
scaled finite differences of 556 with
NumPy. Check position and velocity under
sign reversal, two space and time
resolutions, relative energy drift below
10⁻⁵ and edge error below 10⁻⁷ at |x|≥40.
Compare normalized outputs within 10⁻⁵
and all classifications exactly. Flag any
decision sensitive to solver disagreement.
