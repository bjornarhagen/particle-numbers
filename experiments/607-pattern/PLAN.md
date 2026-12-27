# 607 · Can one receiver profile replace three?

Continue [591](../591-phases/).
Use exactly its equations, with
carrier v,p=v_t repeated only for
comparisons between experiments.
In the new experiment launch **one**
real C at rest with known positive
profile G. Read U=C² and its time
derivatives through order seven at
launch.

## Predictions

* For arbitrary real analytic carrier
  data, try a smooth G with open
  arcs equal to 1 and 2 and a third
  arc of nonzero slope. Use analytic
  continuation only of appropriate
  local identities. Check zeros
  and the smooth counterexample.
* For data with Fourier indices
  |j|≤B on the length 96 ring use

      z=exp(2π i x/96),   K>4B,
      G=3+zᴷ+z⁻ᴷ.

  Predict a single analytic G suffices
  with 4K+4B+1 equally spaced sites.
  Try removing known terms before
  interpolation. Isolate shifted
  Fourier coefficients around ±2K
  to recover the unknown derivatives'
  dot products X,Y,J of 591. State
  bandwidth, noise and energy costs.
* With K=4B predict a failure of
  this simple extraction at a band
  edge. Distinguish this from a
  lower bound for all observers.

## Exact tests

Use Laurent polynomials and ordinary
time derivatives. Replace 2π i/96
by λ=1,…,8 to test formal polynomial
identities through degree seven in
the spatial derivative factor.
Use integer Laurent coefficients
for the complex field, with conjugate
formed by reversing the initial
indices before differentiation.

Use B=1,2,3 then cases c=0,1,2,3
then λ=1,…,8. At mode j from −B
to B set

    vⱼ = ((j²+3j+2c) mod 7)−3,
    pⱼ = ((2j²−j+3c) mod 5)−2.

Replace all v by zero for c=0,
all p by zero for c=1. Use K=4B+1.
Evolve both equations through U₇
at launch. Retain only the cyclic
Fourier sums available on the
proposed sampling grid. Invert them
and compare X,Y,2J with direct
convolutions at all modes. Also
test the zero-v case of 591.

In tests.csv save the 96 rows

    B,c,lambda,sites,folded,X,Y,J2,extra

where folded counts derivative
orders of U with nonzero coefficients
outside the sampling band, X,Y,J2
give sums of squared integer Laurent
coefficients and extra does the same
for |p_x|² if c=0 or is zero otherwise.

For controls.csv use B=1,2,3 then
K=4B,4B+1 then λ=1,…,8. Set
v=p=zᴮ+z⁻ᴮ. Compare the true X
coefficient at −2B with the estimate
from the positive 2K band of R.
In 48 rows store

    B,K,lambda,actual,estimate

Use a separate checker with default
and --details options to replay
the tables and challenge the identities
independently.
