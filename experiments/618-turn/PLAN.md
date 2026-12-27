# 618 · Can canceling again turn the growing wave by a right angle?

Use the same triangle and coordinates
as [615](../615-tuning/). Set

    Λ = −292727/737280,    b* = −2Λ/3,
    m(0) = −5a/32 + b* a³ + d a⁴,
    p′(0) = c a⁴.

Otherwise launch at rest with r=1
and p=0 as before. The new base
launch cancels the third order
component in 615. The two adjustments
d,c change physical positions and
velocities at order a⁵.

## Predictions before any new coefficients or trajectories

* Evaluate the degree-six resonant
  Hamiltonian Z₆ of 615 at two
  orientations with z=0 and W,P
  real. Put

      B = [Z₆(0,1,0)−Z₆(0,0,1/√3)]/2.

  Predict B≠0. Check by two exact
  rational calculations. If B=0
  report failure of the proposed
  mechanism.
* Try to prove that the first angular
  momentum drift is at fourth order
  in the normalized motion. In slow
  time τ and with γ=√6/4 expect

      [a⁴] d Im(conj(W)P)/dτ = −3B sech⁶(γτ)

  for the corrected rotating variables.
  Include the degree-seven terms and
  launch adjustment. Check whether
  the other growing component is
  still absent by parity.
* For D₀=−4B/(5γ), predict

      C=γd,    D=D₀−c/2,    R=√(C²+3D²),
      τ₀=log(2/(a⁴R))/γ.

  For fixed R>0 try to prove the
  outgoing limit of 615 centered at
  this τ₀. In particular d=c=0
  should produce Im W→0, |Im P|→1/√3
  at the mean crossing. This is a
  different direction from 615.

## Full checks

Use N=2,4,8,16,32 with a=1/(4πN).
Sample whole laps from τ=.5 through
60 as in 615. In tests.csv use
increasing N then code j=0,1,2 for

    (d,c) = (0,0), (0,4D₀), (√3 D₀/γ,0).

In controls.csv use increasing N
then code j=0,1,2 for

    (d,c) = (0,2D₀), (−2⁻⁴⁷/a⁵,0), (+2⁻⁴⁷/a⁵,0).

The last two controls perturb the
physical mean by fixed small amounts,
outside the asymptotic theorem.
The first removes both predicted
components and has no leading timing
prediction. Do not infer permanent
stability from missing reversals.

In 15 rows each store

    N,code,prediction,mean,receiver,W,P,error

with the conventions of 615 in
10⁻⁷ units. If R=0 store −1 for
prediction and error. Seek mean
and amplitude discrepancies below
.1 in the three main cases at N=16.
At N=32 test for departures due to
roundoff or control errors.

Use two independently calculated
normal forms and two quadratures
of the exact normalized equations.
Target solution agreement within
.02 at N≤16 and .1 at N=32,
relative energy drift below 10⁻⁸.
Check refinement too. Preserve
unresolved cases in the results.
The controls with R=0 may require
extra precision and must be assessed
separately. Document any revision.
