# 600 · Can a second rhythm count cycles?

An instantaneous state of a single
[596](../596-rhythm/) periodic orbit
cannot say how often it repeated.
Use the same spatially uniform
triangle with two independent modes.
Test whether a second phase can
label individual cycles over a
specified finite horizon.

## Prepare and read

Take k=.25+dk7·10⁻⁷ on every edge.
Write the fields as

    1+A(X+Y),  1+A(X+Y),  1+A(X−2Y).

Start X=Y=1 at rest. At each successive
maximum of X, starting with the initial
instant n=0, read the marker
A(Y−iY′/ω) with nominal ω=√(5/2).
Decode by nearest angle among the
first 512 nominal linear peaks.
No stored running count is available
to the decoder. Charge the costs of
event selection, calibration, phase
precision and the decoder itself.

## Predictions and falsifiers

* In the nominal linear limit expect
  all peak phases distinct but with
  minimum separation of order 1/N
  for N peaks. Use exact integer
  comparisons, a continued fraction
  calculation and an independent scan.
  Ask what a fixed nonzero noise floor
  forbids even in the full homogeneous
  dynamics at bounded energy.
* Test the nonlinear system for
  A=a6·10⁻⁶ with a6 in 1,10,100,300,
  1000,3000,10000,30000 at dk7=0.
  Also test a6=100 with dk7=±1,±10.
  Predict all 512 correct at a6=100
  nominal, a failure at 30000 and
  at least one failure at |dk7|=10
  with nominal decoding.
* Challenge using independent absolute
  marker error ≤10⁻⁷ in the complex
  plane and sampling time error ≤10⁻⁵
  about each peak. Predict a6=1 fails
  this robustness test and a6=100
  nominal passes. Distinguish loss
  of a sufficient guarantee from
  actual ambiguity. Compare nominal
  and trajectory-specific lookup.
  Retain misses.

## Tables and checks

* tests.csv in a6,dk7,n order, 6144
  rows including n=0,…,511 for every
  launch, then t,X,Y,velocity,label,
  margin. Velocity is Y′. Label is
  the nearest nominal peak. The last
  column is the signed minimum distance
  of Y−iY′/ω to the two oriented lines
  bounding the true label's phase
  sector, positive inside. Round
  noninteger values to 10⁻⁹.
* controls.csv for N=2ᵇ, b=2,…,16
  in order gives N,d,p,low,high,bits.
  The minimum circular gap is |dω−p|
  turns for 0<d<N. Enclose to one
  unit of 10⁻¹⁵ with integer bounds.
  Bits gives the minimum whole phase
  bits such that half a uniform bin
  is smaller than half this gap.

Use a time Taylor method on scaled
displacements, replay independently
on another basis with a different
integrator. Check peak spacing and
curvature, energy drift and the
effect of numerical ambiguity near
sector boundaries. Aim for 10⁻⁶
absolute agreement. Only the linear
coding and analytical bounds are
proofs. The long nonlinear trajectories
are numerical evidence.
