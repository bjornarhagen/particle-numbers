# 579 · A certified second reading after release

Can [573's](../573-centroid/) single bit
resolve every ambiguity in the energy
and momentum ratios? Use the full
[12.875,15.5] interval for **both**
products and read at a common time 16.
Keep the earlier launch n=30, shift −5/8,
amplitudes .68,.71 and first sign +1.
Freeze the existing threshold. Report
matching if K>20.74517, opposite if
K≤20.74517, when both products are
compatible with the measured A,B.

## Predictions

* K alone fails even with perfect
  measurements. Seek an intermediate
  value witness K=20.8 for both signs.
* With exact A,B the threshold resolves
  every remaining ambiguity with K
  margin above .010. This remains
  meaningful because [569](../569-certificate/)
  established an actual ambiguity.
* Try p=6 through 20 fractional bits.
  Compare arbitrary independent errors
  ≤2⁻ᵖ⁻¹ on A,B against actually rounding
  both with ties toward positive infinity.
  Predict both models work at p=16 with
  additional K measurement error .001.
  Predict a certified counterexample
  for rounding at p=6 and seek the
  transition. For errors that defeat
  our sufficient test, report failures
  separately from inconclusive bounds.

## Numerical certificate

Generate the two trajectories by 569's
residual method. Sample at 1/2048.
Seek uniform absolute errors .000003
in A,B and .0004 in K at the nodes,
including rounding. Use 573's curvature
allowances .000008 and .000376 for the
time panels. Reject the corresponding
proof if a prerequisite fails.

For the moment integral replace the
coordinate s by a trigonometric weight
W with W(9)=9 and derivative

    1 − sin⁹⁶(π(s−9)/96)/mean(sin⁹⁶).

It differs little from s over the
entire possible detector support and
has only 48 harmonics. Bound the
high modes above N/5 in the computed
triple v,v_s,v_t. Seek a norm below
3·10⁻⁸. Removing those modes gives
exact integration of the weighted
energy on the grid. Price their removal
in both the grid and continuous norms.

## Tables and tests

* tests.csv in 573's format. Use
  t,Aplus,Bplus,kplus,Aminus,Bminus,kminus
  for 5377 rows with t=2048q increasing
  by one. Save A,B,K rounded to 10⁻¹⁰.
* controls.csv, columns
  mode,p,plus,minus,lower,upper,margin,
  hitplus,hitminus,bit. Mode 0 with
  p=0 is exact A,B, followed by p=6…20
  under arbitrary errors. Mode 1 uses
  p=6…20 and actual rounding. Count
  surviving panels per sign after
  intersecting A,B boxes (or ranges
  of codes) with the other product.
  Give minimum surviving matching K
  lower bound, maximum surviving
  opposite K upper bound and smaller
  signed threshold margin in units
  of 10⁻¹⁰ before reading errors.
  If there are no survivors use zeros.
  In mode 1 seek a pair of nodes with
  definite equal codes and the same
  bit even allowing .001 error in K.
  Report the lexicographically first
  pair of ticks and shared bit 1 or 0.
  Use −1 for absent or untested hits.

Replay the shared candidate and test
the moment quadrature bounds. Independently
check all integer panel decisions and
counterexamples. Compare every node
to the old table and to a separate
finite difference run. Predict agreement
within 10⁻⁶ in each coordinate. Keep
all missed forecasts.
