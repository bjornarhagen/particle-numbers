# 611 · Can the output read parity at identical total energy?

[609](../609-product/) had a direct
input link. Its interaction energy
already contained the product.
Remove that link exactly. Keep
identical reciprocal couplings k
from each input to a blank third
site and no other interactions.
Use the same homogeneous equations
from [596](../596-rhythm/).
All velocities start at zero. For
s,t=±1 set

    y₁=√(1+2as), y₂=√(1+2at), y₃=1.
    Uᵢ=1−yᵢ².

Check exact total energy 2a² with
no initial interaction. Read only
−sign U₃′ at the chosen time.
A zero is a failure. Distinguish
this test from a calibrated scalar
threshold, a nonlinear reading of
the sum of the signs and a pure
product coefficient.

## Predictions before integration

At k=±3/(5√2), put e=−sign k,
ω=2/√5 and T=2π/ω. The linear
symmetric modes have frequencies
ω and 2ω. The antisymmetric input
mode has frequency √2 and vanishes
on the blank site. At mT predict

    y₃′/a² → 3πm(1+e/√2)/(10ω)   if s=t
             −5e sin(2πm√10)/12     if s≠t.

The question came from the initial
energy concern and a pre-plan pilot
using 2048 midpoint samples of the
quadratic force for m=1. It estimated
1.79881633 and −.35496275 at negative
k, .30862809 and .35496275 at positive
k. The formulas above are analytical
predictions for all fixed m. At
negative k expect slight improvement
in the limiting worst margin at m=2,
a weak opposite response at m=3
and reversal at m=4. At positive k
the zero threshold should fail at
m=1 even though a calibrated level
could work.

Try to prove nonasymptotic signs
at m=1,2 by Duhamel estimates for
0<a≤10⁻⁵, nominal k, timing error
≤a/100 and additive U₃′ error
≤a²/8. Include errors from the
nonlinear launch coordinates.
At finite amplitudes 10⁻⁵,10⁻⁴,
10⁻³,.01,.05,.1 test both
couplings and m=1,…,8. Challenge
the hypothesis that the second
return has a larger worst margin
for every amplitude.

At negative nominal k also test
k+αa and time mT+βa at m=1,2,
a=10⁻⁵,.01, one perturbation at
a time. Use α=±1/16,±1/8,±1/4
or β=±1/2,±1,±2. Predict that
the limiting velocity above gains

    (s+t)(mT α+2kβ)

from linear leakage. Seek failure
for |α|=1/4 and m=1, |β|=2 on
one matching pair. Compare opposite
pairs and the two returns.

## Reproduction

Use standard Python. In tests.csv
sort 384 rows by

    a5 e s t m

and in controls.csv sort 192 rows
by

    a5 s t m alpha16 beta16

using a5=100000a and offset codes
in sixteenths. Append to both

    position velocity linear predicted read margin hit safe

where position=(y₃−1)/a, velocity
and linear are the actual and linear
y₃′ divided by a². Use linearization
from the exact initial displacements,
including both square roots. Predicted
uses the displayed asymptotic formulas
including leakage. Read is U₃′/a²,
margin is −st times read. Give bits
for margin >0 and >1/8 at full
precision. Round real entries in units
of 10⁻⁹.

Use a correction around the linear
trajectory and an independent full
Taylor solver. Check two resolutions
of each and energy drift below
10⁻⁶ relative. Seek agreement below
10⁻⁶ times max(1, absolute value)
and identical decisions. Preserve
failed predictions and distinguish
numerical checks from proofs.
