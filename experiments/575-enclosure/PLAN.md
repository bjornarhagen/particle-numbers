# 575 · Same release, same preparation, different signs

Attempt to certify a continuum zero in
[574's](../574-coincidence/) selected
family using [569's](../569-certificate/)
energy and residual method. In 569 the
release times could differ. Here every
parameter except one sign must agree at
the proposed collision, including time.
574's numerical estimate lies inside.

## Fixed target

Use b=11/96, a=0, β=.66, σ=1 and ρ=±1.
The sign product equals ρ. Let

    α=.7336+.002x,    −1≤x≤1,
    14.359375 ≤ q ≤ 14.390625.

Consider G(q,x)=R₊(q,x)−R₋(q,x) in
this order of variables. R=(E,P)/|Q|
is measured at release q or equivalently
at 16 after release. Predict a positive
boundary winding and a distance above
.00002 from zero. Seek a uniform
certificate costing less than .00001
per sign or otherwise small enough
to prove the winding. Preserve any
missed forecasts.

## Continuum estimates

Use six time-polynomial solutions per
sign at x=−1,−.6,−.2,.2,.6,1. Take
569's first candidate on the same
3073-site grid, shifted to put x_space=−4
at index 0. Interpolate the actual
fields in the amplitude parameter by a
polynomial of degree five. Try to bound
this candidate on the entire rectangle.

* Linear propagation, derivatives and
  jumps commute with the interpolation.
  Bound their errors with the absolute
  interpolation weights. Bound the
  extra launch error by differentiating
  the phase pulse in α.
* The nonlinearity does not commute.
  Bound only the terms of degree six
  through fifteen in the interpolated
  fields' cubic force. Keep the constant
  field separate by subtracting one
  nodal trajectory before forming the
  higher coefficients.
* Bound Jacobian growth around all
  interpolated trajectories. Price the
  defects and numerical precision as
  in 569. Use curvature of the true
  curves on the q edges, and of the
  approximate detector readout on the
  varying amplitude edges together with
  the uniform field error there.
* Use q steps 1/4096 and amplitude
  parameter steps 1/512 in x. Round
  R₊,R₋ separately at 10⁻¹⁰ before
  taking their difference. Test exact
  integer geometry including distances
  in the segment interiors.

## A possible one-bit distinction

Check intensity |v|² at release at nine
sites −4+96j/3073 for j=−32,−24,…,32.
Predict disjoint enclosures between signs
throughout the rectangle at one or more
sites. Test all nine. This would also
give different instantaneous accelerations
−2|v|² in a fresh uniform field starting
at 1 with zero velocity under the same
type of coupling.

## Tables and challenges

* tests.csv, 2,304 counterclockwise rows
  starting at the lower left. q_tick is
  time in 1/4096 from 14.359375, x_tick
  is 512x. Aplus,Bplus,Aminus,Bminus are
  the components of R in units of 10⁻¹⁰.
* controls.csv, 18 rows in sign order
  +1,−1 then increasing j. Use rho,j
  followed by low,high,radius,readout,
  time,amplitude in units of 10⁻¹².
  These are outward bounds on intensity,
  an upper energy error for the two final
  slabs, the vector error and the two
  interpolation allowances per sign.

Replay the shared energy certificate.
Independently check the interpolation
constants and integer boundary geometry.
Compare selected launch amplitudes at
both endpoint times against 566's
separate finite difference equations,
expecting normalized vector discrepancy
below 10⁻⁶. This last comparison tests
the implementation, outside the proof.
