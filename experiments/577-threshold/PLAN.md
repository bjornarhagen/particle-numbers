# 577 · Can the simpler corridor readings transfer?

In [570](../570-corridor/) our planned
ratio performed poorly. After seeing
all results we noticed two accidental
separations. Keep those thresholds and
the original schedules fixed on a new
grid. No further calibration.

## Predict before testing

In the autonomous three-field corridor
define I=(1−|C|²)/b². Keep 570's masks.
Two independent rules return matching
signs under the following conditions.

1. Total of I² on Y from time 0 to 36
   at least 5, using 570's space and
   time quadrature.
2. I at x=−22 and t=33 at most .6.

Test each rule separately. Both need
a calibrated b or equivalent scale.
The second also needs a well-timed
measurement. The first requires a
window, a spatial array and an integral.

Use n=24,40,64 with b=1/n and shifts
a/8 with a=−6,0,6. Test phase amplitude
pairs (.67,.74) and (.74,.67) in u.
This gives 36 launches with σ=+1,
ρ=±1. Also test n=24,64, a=−6,6 and
weaker (.61,.63) or stronger (.77,.79)
pulses for 16 challenged launches.
Simultaneous sign reversal gives the
same detector by conjugation, so omit
those copies.

Predict better than chance on the 36
main launches for each nominal reading.
Seek a failure on either grid. Expect
the integrated reader to do better
when measurement times change, but
test both. Examine the effect of the
launch strength and displacement on
any misses.

## Timing and readout stress

Take five readings indexed by j=−2,…,2.
Use integration ending at T=36+j/2 and
the center point at t=33+j/8. Each is
a fixed schedule for all inputs. Keep
the starting time at zero. Also use
time resolution 1/8 to estimate the
integration error.

Let the measured normalized deficit be

    G I + e/b².

G is a common gain on the raw intensity
difference from the vacuum level. e is
a constant residual offset in that
difference. Test G=.95,1,1.05 and
e=−10⁻⁵,0,10⁻⁵, including all nine
combinations. Offsets apply to every
sample, including the quiet period.
Predict one or more initially correct
answers will change. This is a finite
error grid. Make no guarantee about
all intermediate errors.

## Tables

In tests.csv use 260 rows in ascending
order of the first seven columns

    group,den,a,signal,reference,rho,j,
    total,center,finer,answer1,answer2

Group 0 is the main grid and 1 the
challenge. Use amplitudes in hundredths.
Save the nominal readings, finer total,
and both decisions at original resolution.
In controls.csv expand each row to nine
rows, 2340 in all, in increasing gain
then offset order. Use the same keys
followed by

    gain,bias,total,center,answer1,answer2

for gain in percent, e in units of 10⁻⁵,
the perturbed readings and answers.
Round real readings to nearest units
of 10⁻⁸, decide before rounding.

Use 570's NumPy solvers with two
resolutions each. Check scaled errors
below 10⁻⁵ times max(1,absolute value)
and all decisions exactly. Compare
direct integration of the shifted
samples to an independent calculation
using the integrals of 1, I and I².
Require relative energy drift below
10⁻⁵ and edge errors below 10⁻⁷ for
|x|≥56. Keep missed predictions.
