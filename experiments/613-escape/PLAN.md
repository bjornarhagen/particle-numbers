# 613 · When does the apparently permanent answer reverse?

Follow the unexpected opposite-sign
failure at N=4, τ=12 in
[610](../610-resonance/). Keep
k=−1/2 and use its exact normalized
coordinates y=1+a q. Write

    q = m (1,1,1) + r (1,−1,0) + p (1,1,−2).

Start r=1, m=a μ, p=0, p′=a ν,
m′=r′=0. The new inputs shift the
physical launch by order a².
Rotate the three coordinates as
in 610, with frequencies 2,1,1,
to give complex amplitudes z,W,P.
Let τ=aT, γ=√6/4.

## Predictions

* First order averaging gives the
  nominal solution that approaches
  z=i/√6 and W=P=0. A transverse
  imaginary error grows near there.
  Try to determine its actual seed
  by second order averaging.
* Before the new tests predict

      C = γ (μ+5/32),     D = −ν/2,
      R = √(C²+3D²),     τ₀ = log(2/(aR))/γ.

  For fixed R>0, seek a proof that
  in a bounded window around τ₀
  the outgoing solution tends to

      z = −i tanh(γ(τ−τ₀))/√6,
      (W,P) = i(C,D) sech(γ(τ−τ₀))/R.

  The existing finite slow horizon
  theorem alone cannot justify this.
  Try to prove uniform matching on
  the growing interval and explain
  the role of the first oscillatory
  correction to the initial state.
* At μ=−5/32,ν=0 this seed vanishes.
  Seek a lower bound of
  2 log(1/a)/γ−O(1) on escape.
  Challenge with a tiny transverse
  velocity. Report any nonreversals.

## Tests

Use a=1/(4πN), N=4,8,16,32,64.
Read only at T=2π times an integer
from τ=.5 through 36. Track the
first crossing of Im z from positive
to nonpositive and independently
the first nonnegative q₃′ from a
negative value. Linearly interpolate
between these lap readings. Save
Im W, Im P at the interpolated mean
crossing, and the maximum across
z,W,P of the absolute discrepancy
from the proposed outgoing solution
at τ₀, interpolated in the same way.
Count an already crossed initial
reading as .5. Use −1 for absent
times or discrepancy and zero for
unavailable amplitudes.

In tests.csv use N then 32μ=−10,0,5
and ν=0. In controls.csv use N then
32ν=−1,0,1 with 32μ=−5. Each
table has 15 rows with

    N,mu32,nu32,prediction,mean,receiver,W,P,error

Use units 10⁻⁸ in the last six
columns including sentinels. Seek
mean predictions within .1 and
error <.1 for N=64 whenever R>0.
Attempt to falsify both signs of the
outgoing amplitude. Compare different
quadrature grids and two resolutions
of the exact normalized ODE. Require
absolute agreement of reported
observables within 10⁻⁵, invariant
drift below 10⁻⁸ relative to the
launch energy. Verify independently
with default and --details checks.
Separate empirical convergence from
asymptotic proof.
