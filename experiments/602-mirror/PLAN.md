# 602 · Can the receiver chain form a perfect mirror?

Use a path of n≥2 real receivers with
the fixed wells from [590](../590-echo/).
Restrict to spatially homogeneous
motion. Couple only neighbors with
positive strengths k_i. The linear
equation about all ones is

    z″ = −H z,   H = 2I−2K,

where symmetric K has k_i adjacent to
its zero diagonal. Seek a time T
taking **every** displacement and
velocity to its reversed list with
one common sign. Require positive H.
Compare with [classical perfect
transfer](https://arxiv.org/abs/2008.01685)
and [other engineered chains](https://arxiv.org/abs/2110.01042).

## Predictions

* Test the proposed parity obstruction
  for odd n and inverse construction
  for every even n. For increasing
  frequencies πm_j/T, consecutive m_j
  should have opposite parity and
  mirrored squared indices should
  sum to one integer C=(2T/π)².
  Expect no uniform-coupling solution
  for any n≥3. Check assumptions on
  irreducibility, sign and positivity.
* Search every C≤250000 at lengths
  2,4,…,18. Predict the smallest C
  for the first four lengths to be
  5,65,425,1105 respectively. Record
  exact k_i² from the inverse spectral
  problem. Give an existence proof
  beyond this bounded search and
  discuss costs in time and precision.
* Challenge the linear designs of
  lengths 2,4,6,8 by launching only
  site one at displacement A, all
  velocities zero. Compare normalized
  displacements and velocities at T.
  Use A=amp6·10⁻⁶ with amp6 in
  0,10,100,1000,10000. Zero denotes
  unit input to the linear equation.
  Add a second linear case reducing
  every coupling by 100 ppm. Predict
  maximum absolute error below 10⁻⁶
  for the unmodified linear cases,
  above 10⁻⁵ for detuning, and at
  least one nonlinear miss above .001.
  Retain failures. Avoid inferring
  universal nonlinear transfer from
  a single launch.

## Tables and verification

* tests.csv uses n,C,sign,j,m,num,den
  in n,j order, one row per site for
  each length found. For tied C take
  the lexicographically first alternating
  list m of positive indices. Store
  k_j²=num/den for the edge to the next
  site in lowest terms and 0/1 on
  the last site. Use a single row with
  all columns after n zero when no
  design occurs within the search.
* controls.csv has 24 rows in order
  n,amp6,ppm with additional columns
  error,end,velocity,drift. Give the
  largest absolute component error,
  final normalized displacement and
  velocity at the last site, and
  relative energy drift from launch
  to T. Round to 10⁻¹⁰.

Compare integer enumeration with a
separate shortest-spectrum search.
Check the rational spectral construction
using a different polynomial algorithm.
Integrate the nonlinear equations by
two independent methods, aiming at
10⁻⁶ absolute agreement. Distinguish
exact arithmetic, analytical statements
and numerical challenges.
