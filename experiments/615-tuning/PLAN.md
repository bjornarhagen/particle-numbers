# 615 · How far does canceling the first instability go?

The tuned controls in
[613](../613-escape/) looked like
three times the ordinary logarithmic
delay. At N=64 the reversal lay
outside that observation window.
Test a prediction fixed before
running any longer trajectories or
computing new coefficients.

## Prediction

Use 613's variables with

    μ = −5/32 + b a²,    ν = c a²,
    a = 1/(4πN),    γ = √6/4.

Expect a genuinely cubic growing
component in the normalized state.
In the averaged rotating system
permutation symmetry and a half
period phase change should imply
continuous transverse rotation
symmetry through degree five of
the Hamiltonian. Its associated
angular momentum and time reversal
may kill the second order growth.

Let I=6|z|²+|W|²+3|P|². Normalize
the energy E from 613 by removing
nonresonant terms through degree six
in the launch coordinates. Evaluate
the difference between the launch
energy and the pure mean orbit
energy at equal normalized action I,
including the change of variables
on the launch. For b=c=0 write
Λ for the coefficient of a⁴ in
that difference. Use two exact
polynomial calculations. From 613
expect −.43<Λ<−.37.

Predict

    C = γ (2Λ/3+b),    D = −c/2,
    R = √(C²+3D²),
    τ₀ = log(2/(a³ R))/γ.

For fixed R>0 try to prove 613's
outgoing limit with these C,D,τ₀.
Challenge residual oscillatory errors
and secular terms in the matching
argument. At b=c=0 predict τ₀ near
36.88,40.27 for N=64,128 respectively.
Changing b by 1/2 should reverse
the sign of Im W at the mean turn.
This changes the physical launch by
only a⁴/2. Check precision explicitly.

## Tests

Follow 613's lap sampling and
interpolation through slow time 44
starting at .5. For N=8,16,32,64,128
then B=−1,0,1 use b=B/2 and c=0
in tests.csv. In controls.csv use
the same N then H=−1,0,1. Take
b=0, c=H/8 except that for H=0
round the physical initial mean
displacement −5a²/32 to the nearest
multiple of 2⁻⁴² before launch.
Use its effective b for prediction.
The quantized launches are a finite
precision stress, outside a fixed-b
asymptotic family.

In 15 rows each record

    N,code,b,prediction,mean,receiver,W,P,error

with code B or H and the final
seven columns rounded to 10⁻⁷ units.
The final six follow 613's convention,
including −1 for missing times.
Predict the absolute mean timing
and amplitude errors below .1 at
N=128 without quantization. Check
reversal and sign changes under
quantization and compare to unrounded
controls. Retain all failures.

Use two resolutions of an integral
solver and independent replay of the
full equations. Target discrepancies
below .01 on all observables and
relative energy drift below 10⁻⁸.
Report the observed precision limits.
Do not infer stability from energy
conservation by itself.
