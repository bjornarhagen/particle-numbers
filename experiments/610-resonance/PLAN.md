# 610 · What happens after many resonant laps?

Use the spatially uniform triangle
of [609](../609-product/). Write
y=1+a q, start q=(s,t,0) with
independent signs s,t and zero speed.
Keep k=−1/2+a d fixed throughout
the interaction. Read U₃′ where
U₃=1−y₃². A positive signed margin

    −st U₃′/(2a) = st (1+a q₃) q₃′

means a correct sign product.

## Predictions

* The one-lap effect of order a²
  can build to order a on a fixed
  slow time interval τ=aT. Try to
  prove a uniform order-a error in
  the following approximation to
  the normalized motion, including
  bounded d.
* With m=mean q, x=q−m, rotate
  z=(m−i m′/2) exp(−2iT) and
  w=(x−i x′) exp(−iT). Seek

      z_τ = 3i mean(w²)/8 − i d z,
      w_τ = 3i z conjugate(w)/2 + i d w.

  Expect conservation of
  4|z|²+mean|w|² in the average.
  For opposite signs at d=0 expect
  z=i tanh(√6 τ/4)/√6 and w
  proportional to sech(√6 τ/4).
* Predict all four correct signs
  at a common lap near τ=1/2 for
  sufficiently small a. Target a
  uniform positive margin ≥1/32
  for |d|≤1/128 and physical clock
  error |h|≤1/64. Challenge both
  tolerances. Seek reversal of a
  matching label at later laps via
  phase winding and a further
  averaged invariant. Distinguish
  finite slow time from forever.

## Full and averaged checks

Use a=1/(4πN) and sample at physical
time T=2πN b+h. Use the full equations
and the averaged evolution through
τ=aT. Compare normalized velocities
directly, reconstructing the average
with the fast phases. Compute the
maximum magnitude of the differences
in z,w₁,w₂,w₃, and the true and
predicted signed margins. For the
predicted margin use st times the
averaged velocity alone.

In tests.csv use d=h=0. Loop in
order over N=1,2,4,8,16,32, then
s,t=±1 in increasing order, then
b=1,2,4, appending b=6,8,12,16,
20,24,28,32 within N=4. Save 104
rows with

    N,s,t,b,speed,average,distance,margin,predicted

In controls.csv use b=1 with N=4,16,
then s,t then D=128d and H=64h,
using −32,−1,0,1,32 for D and
−8,−1,0,1,8 for H. Save 200 rows
with

    N,s,t,D,H,speed,average,distance,margin,predicted

Round the final five columns to
units of 10⁻⁹. Use two independent
solvers and check refinement, the
averaged invariant, the explicit
opposite branch and conservation of
full energy. Require agreement of
observables and invariant drifts to
10⁻⁶ times max(1,absolute reference)
with energy normalized by a². Record
misses, small margins and the scope
of the analytic guarantee.
