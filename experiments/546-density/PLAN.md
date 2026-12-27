# 546 · Can a few turns hold a large state?

Start with a *known* complex vector. What
does it cost to store it as a collection
of particle waves? Try two very different
sources of structure. A vector can have
few nonzero entries, or it can factor
across a division into two parts.

## A reversible launch

Take q=4,8,12,16 two-level systems,
N=2^q, d=√N and n=ad+b with 0≤a,b<d.
Given complex amplitudes c of norm one,
use these initial data for [540's damped
ring equation](../540-tail/PLAN.md).

    u(θ)=Σ cₙ exp(inθ)/d,     v=uₜ=−5u/4.

This is a new family of initial data.
Individual nonzero terms have winding n.
The sum can vanish and need not have a
winding at all. Use **only the launch**.
The known velocity rule lets us omit v.
Also try storing v independently as one
would for general second-order dynamics.

Predict exact recovery in complex arithmetic
from the N values u(2πj/N), j=0,…,N−1.
The normalization makes this map unitary.
Access to the complex samples includes a
phase reference. Here we supply c. We
do not infer it from one quantum system.

## Change the basis

For each q use these four cases in order.
H is the real d by d Walsh matrix with
Hₐᵦ=(−1)^popcount(a AND b). Include the
same final local phase i^b in every row.

| kind | cₐᵦ before that phase | predicted support K | predicted rank |
| ---: | --- | ---: | ---: |
| 0 | 1 only at a=b=0, zero elsewhere | 1 | 1 |
| 1 | 1/d everywhere | N | 1 |
| 2 | 1/√d when a=b, zero elsewhere | d | d |
| 3 | Hₐᵦ/d | N | d |

Rank means Schmidt rank across a versus b,
the matrix rank of the amplitudes. Seek
local rotations taking 0 to 1 and 2 to 3.
Predict equal nonzero Schmidt coefficients
within each example. At a budget of d
modes predict exact reconstruction of 0,2
and best squared overlap 1/d in 1,3.
For a single product predict best squared
overlap 1,1,1/d,1/d respectively.

## Count bits and work

For each case use p=4,8,12,16 bits per
real component. Use signed fixed point
with step Δ=2^(2−p), nearest rounding,
either neighbor at an exact tie. The
components of u and c are bounded by 1,
those of v by 5/4. No saturation is needed.
Take q,p, band and conventions as shared.

* An unsigned integer n costs q bits.
  A complex number costs 2p.
* A sorted mode list stores K in q+1 bits,
  then K indices and their complex c values.
  Include even entries rounded to zero.
* An ordinary dense vector or sampled u
  costs 2pN. A complete single sampled
  field with independent v costs 4pN.
  These are payloads, without an allocation
  or file format overhead.
* Count KN complex term products for
  direct synthesis at all N sites with
  phases supplied. Compare Nq/2 complex
  factor products for one radix-two
  transform, including trivial factors,
  before scaling. Account separately for
  lookup tables, additions, preparation
  and reconstruction.

Predict the packed list beats the dense
vector for kinds 0,2 and loses for 1,3.
Predict exact coefficient storage at p≥12.
For smaller p measure what survives.

## Falsifiers and error tests

Reconstruct the vector from quantized
coefficients and, separately, by inverting
the transform of quantized u. Measure
Euclidean errors without renormalization.
Measure v's error separately in the same
sample norm. Predict coefficient error at
most Δ√(K/2) and either field error at
most Δ√(N/2), below .0111 for p=16.

At q=16,p=4 predict

* kind 0 survives in the coefficients but
  disappears on the sampled ring,
* kind 1 survives on the sampled ring but
  disappears in the coefficients,
* kinds 2 and 3 disappear in both.

Here disappearance means reconstructed
norm zero. Predict v also disappears in
each case where u does.

In tests.csv write 64 rows in q,kind,p
order, p innermost, with columns

    q,kind,p,K,rank,integer,complex,modes,vector,field,full,direct,fft,mode_error,site_error,velocity_error

Use the bit and work counts above and
round each error to nearest millionth
in integer units, ties up.

## What cannot be recovered?

At each q use isolated unit coefficients
at 1, 2 and 1+N. Compare sample vectors.
Predict zero Euclidean gap in brightness
between 1 and 2 despite complex gap √2.
Predict zero complex gap between 1 and
1+N if we remove the band restriction.
With identical u for mode 1 and opposite
velocities ±5u/4 predict velocity gap 5/2.

For each s=4,8,12,16 also bound the bits
required for **any** fixed-length code
guaranteeing norm error at most 2^(−s)
up to global phase on all pure states.
Choose the last N−1 complex entries in a
real ball of radius 1/√2 and fix the first
positive by normalization. Try to bound
each codeword's possible tails within a
ball of radius 4·2^(−s) and compare volumes.
Predict a lower bound (N−1)(2s−5) bits.
This precision target differs from p.

In controls.csv give 16 rows ordered by
q then s. Write the four gaps above as
integer millionths as before, then the
predicted lower bound in whole bits.

    q,s,brightness_gap,complex_gap,alias_gap,velocity_gap,lower_bits

## Independent verification

Use standard Python. In the driver build
the examples with local rotations. Use
a radix-two transform and inverse. In
the checker evaluate samples by finite
products or geometric sums and compare
errors by norm preservation. Verify rank
and overlap claims by separate arguments.
Check all saved rows by default and
support --details. Target round trips
without quantization below 10⁻⁹ error.
At a rounding tie the error norm is
independent of which neighbor is taken.
Keep failed forecasts. Mark numerical
disagreements open. No interval proof
of the floating-point results is intended.
