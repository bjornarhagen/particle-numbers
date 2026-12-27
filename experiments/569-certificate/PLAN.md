# 569 · Can we certify the conserved-record collision?

In [566](../566-invariants/README.md#could-even-a-nonlinear-reader-fail)
the unknown-release-time collision is
conditional on a bound at the sample
times. Try to close that gap for the
continuum equations. Compare against
the original calculation, but base the
certificate on the residual of a proposed
solution. Keep any failed bounds.

## Frozen question and decision

Use 566's fixed setting n=30, a=−5,
signal .68, reference .71, σ=1, ρ=±1.
For release at s with ρ=1 or t with ρ=−1
measure R=(A,B)=(E,P)/|Q| at time 16.
Conservation permits evaluating those
integrals just at release on the coupled
history. Use the original rectangle

    14.5 ≤ s ≤ 15.5,    12.875 ≤ t ≤ 13.75.

Form a counterclockwise boundary grid of
spacing 1/512. Predict winding −1 and
minimum distance above .00446 from zero
for the difference polygon. Use R rounded
at 10⁻¹⁰. Use exact integer winding and
squared distance tests. Keep the .000121
allowance between nodes from 566, requiring
true nodal A≤2.5. Require Euclidean error
≤.002 on every computed R. These are
sufficient thresholds for an interior
zero. Test them separately.

## Proposed certificate

Use real arithmetic on four field
components. The candidate is piecewise
polynomial in time, with trigonometric
interpolation of each coefficient on
an odd periodic grid in space. Try
3073 sites, degree 12 and steps of
1/64, with refinement if warranted.
This is a design choice. Keep the test
rectangle and thresholds fixed.

1. Bound interpolation and rounding at
   launch by analytic derivative bounds on
   the compact bumps and a Fourier tail
   estimate. Evaluate the launch with
   extra precision.
2. Use an energy norm on the error
   including velocity, spatial derivative
   and a positive mass term. The growth
   exponent comes from the symmetric
   force Jacobian **plus** that mass
   squared times the identity. Bound the
   Jacobian on a tube around the candidate.
   Propagate the initial error, defects in
   the PDE and jumps at slab boundaries.
3. For the spatial derivative use the
   Taylor series for the squared arcsine
   on the centered second difference.
   Bound the remainder even for the
   highest mode by powers of differences
   of the actual coefficients. Bound
   aliasing of the cubic via the tails
   above 1/4 and 1/8 of the grid size.
4. Include arithmetic error explicitly
   under stated binary64 assumptions.
   Measure E and P with a separately
   bounded derivative approximation and
   use known launch Q. Convert the energy
   error to errors on these integrals.
5. Try an extra detector intensity at
   x=−2 and time 12 while both signs
   are still coupled. Predict different
   values without predicting their order.
   This needs a clock and storage before
   release.

Try to pass the continuum test. We have
no guarantee that the estimates or
arithmetic will be sharp enough. Report
the actual budget by source and the
remaining tolerance or shortfall. If the
bound fails, retain the computational
evidence and identify exactly what
remains conditional.

## Output and verification

Use NumPy and the standard library.
For tests.csv give 513 then 449 rows,
first ρ=1 then ρ=−1, each in increasing
time. Use tick=512 times the release
time. Give the computed A,B rounded at
10⁻¹⁰, then the Euclidean readout bound
rounded up at 10⁻¹². Use −1 if no such
bound has been obtained.

    rho,tick,A,B,error

In controls.csv give one row per sign
in the same order for the final run.
Give the spatial grid, steps per unit
time and polynomial degree. Record
maximum growth exponent integrated from
launch, then propagated energy norm
contributions from initial error, jumps
and residual forcing. Give the intensity
|v|² at time 12 and its absolute error.
Use 10⁻¹⁵ units for norm contributions,
10⁻¹² for intensity and its error and
10⁻⁶ for the exponent. Round bounds up
and observations to nearest. Use −1 for
an unavailable bound.

    rho,N,rate,degree,exponent,initial,jumps,residual,intensity,error

The checker should replay the bounds,
verify the geometry independently and
compare every R with a separate numerical
solution. Require differences below
10⁻⁶ for this numerical comparison.
Run the checks by default and offer more
detail with --details. Distinguish tests
of solver agreement from proofs. Identify
any shared code or numerical assumptions.
