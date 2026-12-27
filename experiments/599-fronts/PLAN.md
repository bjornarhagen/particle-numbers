# 599 · Can one real receiver reach the quarter trip bound?

Use exactly the real receiver of
[595](../595-kernel/) and observations
through amplitude order six as in
[597](../597-horizon/). Allow only
positive smooth profiles f, launched
at rest as C=ε f. Observe C² over
space and 0<t<24. Repeat the same
smooth carrier data v,v_t.

## Predictions

* Equality of those responses
  determines the full Gram kernel
  of the carrier launch even here.
  A quarter trip is sharp for these
  probes. The lower orders alone
  can need a half trip.
* Use an L² normalized narrow profile
  near one endpoint of a past cone.
  The concentrated square should
  compare a line integral of V along
  one edge with any single value on
  the other. Try to control the cross
  term that usually obstructs real
  polarization. Test the boundary
  argument and all constants.
* Use the wave equation to recover
  the missing spacelike dot products
  from this family of line integrals.
  Address both velocities, antipodal
  sites, preparation energy, order
  of limits and finite width errors.

## Independent finite challenge

Test a concentration step with exact
integrals. Work on 0≤a≤b≤1. Let

    φ(u) = 30u²(1−u)² on [0,1], zero outside,
    f(x) = φ(x/h²)/h,
    H(f) = (f(a)+f(b))/2 + λ(b−a) ∫[a,b] f,
    K = 1+a+2b,     J(g) = ∫∫ K H(g)² da db.

H uses either free transport or one
wave integral correction. This is a
calibration, not a full carrier solve.
For n=0,…,8 set h=2^−n, then take
mode 0,1 with λ=0,7/64 respectively.
Store exact fractions in two tables
with 18 rows each.

In tests.csv store

    n,mode,J,error,cross,mixed

where J=J(f), error=(J−5/7)/h²,
cross=[J(f+1)−J(f)−J(1)]/2 and
mixed=cross/h. Predict error tends
to 3/7+7λ/12 and mixed tends to
1+5λ/12. In controls.csv store

    n,mode,zero,scaled,slope

where zero=∫∫ a H(f)² da db,
scaled=zero/h², slope=∫ f'(x)² dx.
The limiting reading vanishes,
but predict a strictly positive
finite-width reading every time,
scaled tending to 5/28 and slope
growing as 120/(7h⁴).

Use exact polynomial integration
and independently weighted samples.
Check the limiting constants by
polynomial extrapolation in h² with
a degree bound. Verify with default
and --details options. Keep finite
diagnostics separate from the proof.
