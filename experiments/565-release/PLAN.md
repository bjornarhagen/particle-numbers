# 565 · Did switching off the interaction erase the record?

In [564](../564-curvature/) the detector
shape gave reliable answers under continued
coupling. A rule using the same three
intensities fell to chance after release
at t=16. Did the information disappear or
did the decoder fail?

## New test

Use [560's](../560-reference/) incoming
pulses and detector with n=28,56, shift
a/8 for a=−4,4 and amplitude pairs
(.65,.72) and (.72,.65). Test all four
σ,ρ. As in 564, evolve with g=2 to t=16,
then separately with g=0 and g=2 up to
t=20. Use the original line and units.

Write W=v/b, J=|W|². Keep positions
x∈[−48,48) at spacing 1/8 and include
1/8 in each inner product. Test the
distance between opposite products for
fixed n,a,amplitudes and σ. Flip ρ only.
Use the full pair (W,W_t) and the
intensity J restricted to x≤−2 at times
16,18,20. Predict every distance exceeds
.001. Check separately that conjugating
both inputs leaves the entire detector
unchanged. The sign product is the only
target.

## Separate reads on the released field

1. At t=20 and x=−8.375 use 564's C(.5)
   with T=.067. Predict at most 60%
   correct after release and at least
   90% under continued coupling.
2. Take L,M,R at spacing .125. At two
   released 564 launches (n=24,a=−6,
   amplitudes .67 and n=72,a=5, amplitudes
   .74), the slope (L−R)/M was near
   .047 for matching signs and .08 for
   opposites. Freeze slope threshold
   .065 with lower values indicating a
   match. Predict at least 90% correct
   after release and seek a failure with
   readout offsets t=20+j/8, x=−8.375+i/8,
   i,j=−1,0,1.
3. A reader with a wider view. At t=20
   divide J on x≤−2 by its norm there.
   Calibrate each final g separately using
   only n=28,a=−4,amplitudes .65,.72 and
   σ=+1. Let d be the normalized profile
   for matching signs minus the normalized
   profile for opposite signs. Score each
   profile by its projection onto d/‖d‖.
   Return matching for nonnegative score.
   Predict over 90% correct for each g on
   the 28 other trials, excluding both
   calibration inputs and their two
   conjugate copies. Report actual counts.

## Time reversal

At t=20 change v_t to −v_t and keep v,
u and u_t. Continue for four time units
without changing g. Compare the complete
detector with (W,−W_t) at 16. Predict
error below 10⁻⁵ when g=0 and above .001
when g=2. Also continue without changing
any velocity and test the same target.
These two inputs have identical v at 20.
Predict error above .001 for the latter.

For g=2 reverse both velocities and
continue for 20 time units. Check the
full state at the times corresponding
to t=16 and t=0, with both derivatives
reversed. Predict errors below 10⁻⁵.
Use the same norm as above on
(u,W,u_t,W_t). This full return is an
ideal coherent reversal. No reader has
the ability to infer all velocities
from a single sample of v in general.

## When does the readout change?

Use the two calibration launches only.
Switch off the interaction at q/4 for
q=48,…,80 and measure at 20. Predict
the difference in center intensities
(matching minus opposite) reverses sign
between q=64 and q=80, as seen in 564.
Seek any earlier reversals. This scan
changes the external protocol. It is
not a scan of the detector readout time.

## Tables and checks

For tests.csv use ascending order of
the first seven columns. Save 64 rows

    den,a,signal,reference,sigma,rho,g,
    d16,d18,d20,j16,j18,j20,curve,slope,projection,
    detector,forward,both,launch

Use pulse amplitudes in hundredths,
the final coupling, full detector
and left intensity distances by time,
the three readouts, then errors with
detector velocity reversed, unchanged
velocities, and both reversed at the two
return times. Repeat the latter pair
from the coupled control on both rows.

For controls.csv give 288 offset rows
with g off after 16, followed by 66
release sweep rows. Use ascending order
of the first ten columns in each group

    mode,den,a,signal,reference,sigma,rho,q,j,i,
    center,curve,slope

Use mode 0 or 1 and center J. Round all
outputs to nearest units of 10⁻⁷. Keep
errors and failed predictions. Check
all classification decisions directly
without reliance on rounded values.

Use NumPy with 551 Fourier propagation
and independent scaled finite differences
as in 556. Require same decisions, with
refinement and solver differences below
10⁻⁵. Check energy drift below 10⁻⁵
including the work of the switches,
edge errors below 10⁻⁷ at |x|≥40 and
conjugation of positions and velocities.
