# 591 · What can tilted receivers recover?

In [588](../588-identity/) every
intensity derivative could miss a
relative angle for smooth separated
data. What if the state is analytic?
How much of its dependence on position
can a few prepared probes recover?

Use the [575 equations](../575-enclosure/)
with a real receiver C initially
positive, C_t=0. Keep the interaction on.
Collect derivatives at launch, including
spatial ones, from repeated preparations
of the same unknown v and p=v_t. Write
q=v_s, I=|v|² and f=1−2C²−16I, so
v_tt−v_ss=fv.

## Before testing

* Predict three receiver profiles suffice.
  Start two at constants 1 and 2.
  Start a third at a positive profile
  with nonzero derivative on a dense
  open set. Expect to recover all six
  dot products among v,q,p at a point
  where that derivative is nonzero.
  Test this from C² alone through
  total order seven. Also specify the
  corresponding direct I measurement
  with receiver data.
* The wave operator applied to I gives
  |p|²−|q|² after removing known terms.
  Expect a change of uniform receiver to
  reveal |q|² at order four in I. A
  spatial tilt should reveal p·q at
  order five. Try to prove sufficiency
  up to one global orthogonal map
  for real analytic initial data.
  Identify any singular cases. Try
  to break this with vanishing v and
  with the smooth examples of 588.
* Try v=exp(iks), p=±iωv. Expect
  identical intensity histories on
  every spatially uniform receiver.
  Predict that changing the sign of
  ω changes no carrier intensity
  derivatives through order four,
  and no receiver intensity derivatives
  through order six, even for tilted
  probes. For a receiver with initial
  value g and spatial slope j at s=0
  predict positive-minus-negative
  sign gaps

      ∂t⁵ I    = −128 g j ω k,
      ∂t⁷(C²) =  512 g³ j ω k.

  The two states can have different
  signed charge and momentum. This
  sharpness test restricts the reader
  to intensities.

## Exact replay

Use integer or rational derivatives.
Any prescribed finite set at zero
can be realized by smooth periodic
initial data. The local plane wave
tests use integer k, while a global
plane wave on the length 96 ring
requires 96k to be a multiple of 2π.

For tests.csv use cases n=0,…,95.
At zero prescribe ordinary spatial
derivatives of orders m=0,…,7 on the
four real components v₁,v₂,p₁,p₂
indexed by a=0,…,3. With b=1+4m+a
set each derivative to

    ((n+2)^(1+b%5) + 3bn + 5b² + a) mod 11 − 5.

For n<8 make v identically zero.
For 8≤n<16 set v(0)=0 only. Use
receiver profiles locally 1,2,2+s+s².
Output

    n,v1,v2,q1,q2,p1,p2,vv,vq,vp,qq,qp,pp

with the final six columns reconstructed
from the observed outputs. Include
recovery of |p_s|² for n<8 as a check
outside the table.

For controls.csv loop over k=1,2,3,
ω=1,2,3, g=1,2 and j=−1,0,1. Use the
local profile g+js and output

    k,omega,g,j,carrier5,receiver7

with the measured derivative differences
in 54 rows. Report any lower-order
misses. Use an independent Taylor
calculation in the checker. Both
default and --details replay both tables.
