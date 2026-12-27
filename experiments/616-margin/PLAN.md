# 616 · Can the remote parity gate tolerate a wider clock window?

Continue [614](../614-relay/) using
the four reciprocal fields with
uniform launch and no switches. Use
e=+1 only. Aim to prove statements
for **continuous** time windows of
the nonlinear ODE. The 614 tables
are available before this study.
They motivate the cases below.

## Predictions

* At m=13, p=7, a=.01 take all
  four signs. Seek a guarantee that
  sign(y_D²−1) gives st at any time
  within .5 of T=mπ/√2 and additive
  intensity error ≤10⁻⁴. Also try
  independent errors of at most
  10⁻⁸ in each y and y′ at launch
  and a shared constant coupling
  error ≤10⁻⁷. If this fails retain
  the result and check the weaker
  ±.2, 5·10⁻⁵ target.
* Expect a definite wrong sign on
  at least one wider block for the
  positive pair. At m=37, p=23,
  a=.05 take the negative pair.
  Try to certify a wrong sign
  throughout ±.2 with intensity
  error ≤5·10⁻⁵. Here budget only
  tiny launch and coupling errors
  of 10⁻⁶⁰. This challenges the
  weak-amplitude extrapolation of
  the held-out case, already seen
  to fail numerically in 614.

## Method and checks

Use standard Python integer Taylor
polynomials as in [605](../605-counter/),
initially degree 48, step 1/16,
90 decimal places. Adapt numerical
precision or degree if necessary.
Bound the full polynomial residual,
including high powers beyond the
truncation. Control growth in the
linear oscillator energy norm with
a local nonlinear bound on every
step. Enclose the nominal radicals,
the return time and all perturbed
outputs. Use a separate verifier
with a different residual calculation
and default and --details options.

## Tables

Use m then s then t increasing.
For tests.csv write five rows

    m s t read614 b6 defect radius12 lo12 hi12

with the read column from 614 at
the first return in its original
normalized units, the largest
step bound on displacement from
one for the candidate in millionths,
the decimal order d certifying
residual ≤10⁻ᵈ, the largest propagated
perturbed error radius in the energy
norm in trillionths, and bounds on
the exact nominal y_D²−1 at T in
trillionths. Round all enclosures
outwards.

For controls.csv append an index j
from −128 through 127 in each case
and write 1280 rows

    m s t j lo9 hi9

for perturbed raw y_D²−1 in units
of 10⁻⁹ over the entire closed
interval from T+j/128 to
T+(j+1)/128. Give the corresponding
signed margins, noise tolerances and
inconclusive blocks in the guide.
No extrapolation beyond these tests.
