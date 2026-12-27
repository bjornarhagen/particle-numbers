# 588 · Can an entire history hide a relative phase?

Use [575's equations](../575-enclosure/)
on the ring of length 96. The mathematical
state includes both complex fields and
their velocities. Start a receiver C=1
at rest. Keep the interaction on. Start
the carrier v at zero with velocity

    v_t(s,0) = a f(−s−d) + b f(s−d).

Here a,b are unit vectors in the real
plane representing one complex number.
Let c=a·b. Use f=F″ times a nonnegative
smooth cutoff equal to one up to 1/8
and zero from 1/4. Keep it at most one.
Set F=0 at r≤0. For r>0 try

    F(r) = r⁴ 2^(−1/r)                   flat
    F(r) = r^(p+2) / ((p+1)(p+2))       power.

## Predictions

* Classify preparations by global rotations
  and reflections of v. Under probe
  couplings that see v only through its
  intensity and act on it by real scalar
  forces times v, predict exactly one
  distinguishable parameter c on this
  family. Specify the observer class
  carefully. Try to break the equivalence
  with a phase reference. Distinguish a
  description sufficient to predict every
  response from a proof of necessity.
* Predict identical carrier E,P,Q at
  launch. Expect equality of the intensity
  and receiver histories through t=d
  even for different c. For the flat
  front expect all temporal derivatives
  to agree there. Try to prove a strict
  ordering immediately afterwards by a
  wave integral estimate including the
  effect of C on v. These predictions
  concern the continuous field.
* At the midpoint at t=d+δ take the
  higher c minus the lower one for
  carrier intensity. Reverse subtraction
  for receiver intensity. For Δc>0 set

      L = F′(δ)/2,    J = F(δ)/2.

  Target bounds of [1.7,2.3] times
  Δc L² and [1.2,3.2] times Δc J²
  respectively for 0<δ≤1/(64(d+1)).
  Predict that the receiver needs more
  absolute precision. Report any failures.
* Try a discrete ring as a falsification
  test. Its second difference has no
  strict finite propagation speed.
  With two isolated velocity sites ±m
  predict a first distinguishing derivative
  of order 4m+2 for midpoint carrier
  intensity and 4m+4 for receiver
  intensity. Check all preceding orders
  from the equations as well.

## Reproduction

Use Python standard library arithmetic.
No sampled wave evolution is needed for
the continuum bounds. In tests.csv use

    d,k,p,dc,v_fail,v_pass,c_fail,c_pass

with d=1,3,7,15,31 in that order.
For each use δ=2⁻ᵏ at the upper limit
and half that, then p=0 (flat),2,4,8,16,32,
then dc=1,5,10 with Δc=dc/5. Expect
180 rows. Allow arbitrary absolute error
2⁻ᴮ in each reading. Give the largest B
for which the upper gap bound is ≤ twice
the error, and the smallest B for which
the lower bound is strictly greater than
twice the error. For the flat derivative
use 2/3≤log(2)≤7/10.

In controls.csv use a unit-spacing ring
of 8m+1 sites, velocity vectors (5,0)
and (u,w) with u²+w²=25 and w≥0,
and the same blank receiver. Compare
to the launch with u=−5. Use

    m,u,v_order,v_gap,c_order,c_gap

for m=1,…,8 then u=−3,0,3,5, giving
32 rows. Record first differing orders
and signed derivative gaps, in the same
orientations as above.

Derive the continuum bounds and check
their arithmetic. Use an independent
replay for both tables, with a second
derivative calculation for the lattice.
Support the default checker and --details.
