# 609 · Can a reciprocal triangle multiply signs?

Use the three real fields of
[596](../596-rhythm/) on a spatially
uniform launch. Set every k=−1/2.
Start at rest with displacements
from 1 given by x=a(s,t,0) where
s,t are independent ±1. Keep the
couplings fixed. The only reading
used for classification is the sign
of U₃′ for U₃=1−(1+x₃)².
Predict the product by −sign U₃′,
with zero counted as a failure.

## Predictions

1. The mean and transverse linear
   frequencies are 2 and 1. After
   time 2π the linear velocity is
   exactly zero. For general fixed
   initial x=aX at rest predict

       xᵢ′(2π) = π a² (XⱼXₖ−Xᵢ²) + O(a³).

   For X=(s,t,0) this isolates
   the signed product in receiver 3
   without baseline subtraction.
   The linearized field with a
   linear threshold cannot realize
   all four product labels. Test
   energy positivity, timing and
   whether there is a quantitative
   small-amplitude guarantee.
   Target 0<a≤10⁻⁴, absolute clock
   error ≤a/8, additive U₃′ error
   ≤a², at nominal coupling.
2. Challenge the product at later
   returns T=2πm, m=1,2,4,8,16,32,
   for a=10⁻⁴,10⁻³,.01,.04,.1.
   Predict an approximately m-fold
   velocity at the weakest amplitude.
   Seek a wrong sign at larger a or
   later m. Compare signed margins
   under the same noise allowance.
3. At m=1 test detuning k=−.5+αa
   and clock shift T=2π+βa. For
   a=10⁻⁴,.01 use the axes alone

       α=0,±1/8,±1/4,±1/2, β=0
       α=0, β=±1/8,±1,±2.

   Expect

       x₃′/a² → πst+(s+t)(2πα−β).

   Opposite inputs should suppress
   this first-order leakage. Predict
   failures at |α|=1/2 and |β|=2 for
   one equal pair. Treat boundary
   ties as sensitive.

## Tables and verification

Use standard Python. For the 120
tests.csv rows sort by

    a4 s t m

where a4=10000a. For 104 controls.csv
rows sort by

    a4 s t alpha8 beta8

with offsets in eighths. Append to
both tables

    X velocity linear predicted read margin hit safe

for x₃/a, x₃′/a², the exact linear
velocity divided by a², the leading
prediction above (times m at nominal
returns), U₃′/a², −st U₃′/a² and
two bits for strictly positive margin
and margin strictly above one.
Round real quantities to 10⁻⁹ units
and classify before rounding.
These bits refer to the sampled
times. A timing interval requires
a separate bound.

Avoid loss of the quadratic signal
by evolving a correction to the
known linear solution. Check with
an independent power-series solver
for the full normalized fields.
Compare two resolutions of both.
Require relative energy drift below
10⁻⁶ and agreement of observables
within 10⁻⁶ times max(1,absolute
value). Report any near ties and
retain all misses. Distinguish the
analytic one-return guarantee from
late-time numerical evidence.
