# 595 · Which smooth waves can every probe distinguish?

[588](../588-identity/) proved that a
global plane rotation or reflection of
the carrier v is invisible to radial
observers. [591](../591-phases/) gave
a converse for analytic launches. Try
to prove it for **every smooth launch**
using the same fixed coupling.

## Available experiments

On the ring of length 96 prepare the
same unknown v,p=v_t repeatedly. Keep
the equations of 575 throughout,

    □C = (1−C²−2|v|²) C,
    □v = (1−2C²−16|v|²) v.

The reader receives C² over space and
time. Prepare C=εf, C_t=0 for arbitrary
smooth positive real profiles f and
arbitrarily small ε>0. The initial
profile and spatial clock are known.
No masks or changes of coupling.

## Predictions

* For observation times 0<t<48 predict
  that equality of every C² response
  forces a single global orthogonal map
  taking one initial (v,p) to the other.
  Equivalently the entire kernel of dot
  products at pairs of sites is necessary
  as well as sufficient.
* Try to use only the ε² and ε⁴
  coefficients of C². Seek a counterexample
  if the ε⁴ coefficient is omitted.
  Distinguish these amplitude orders
  from derivatives in observation time.
* Proposed route. Use a weak receiver
  to recover the background carrier
  intensity and then its linear response
  to squared receiver waves. On one
  past cone, try to span arbitrary
  continuous sources by polarization
  and a Volterra integral inversion.
  At a first front the matrix wave
  kernel should expose dot products
  between two carrier values. Extend
  these equalities inside the front
  and back to both initial functions.
  Check zeros, antipodes and wraparound.
  State the cost of preparation, observation
  and conditioning. Try to bound the
  minimum sufficient time from both sides.

## Exact finite diagnostics

The proofs concern the continuous
equations. Test two of their algebraic
steps separately on finite arrays.
Use integers and fractions. No
convergence claim for these arrays.

**Product inversion.** Use n initial
values f₀,…,fₙ₋₁. For j≤i set

    r(i,j) = fᵢ+fⱼ + Σ w(a,b) r(a,b),
    j<b≤a<i.

The sum uses strict interior sites.
From all r² form the matrix acting on
products fᵢ fⱼ in increasing length
i−j then increasing j. Predict a
triangular matrix with diagonal 4 on
singletons and 2 otherwise. Challenge
this using only positive f and recover
signed matrices by combinations of
those queries. A single uniform shape
should fail for n≥2.

In tests.csv loop over n=2,…,13 then
mode 0,1,2 for weights 0,1 and
((3a+2b) mod 5)−2. In 36 rows store

    n,mode,size,rank,determinant,largest,inverse,uniform

with largest absolute entry, largest
absolute entry of the inverse times
eight, and rank for uniform shape alone.

**First front.** Use a 9×9 grid with
coordinates i,j=0,…,8. Put V(i,j)
equal to the vector at index i mod 4
for wave A or j mod 4 for B in
[(5,0),(3,4),(−4,3),(0,−5)]. For
the scaled matrix response set

    K(i,j) = Id − Σ V(a,b) V(a,b)ᵀ K(a,b)/100
    0≤a<i,  0≤b<j.

Predict K=Id along either leading
front but a change to at least one
interior dot product. For both waves
compare V(i,j)·V(0,0) with
V(i,j)ᵀ K(i,j) V(0,0). In controls.csv
use 81 rows in increasing i then j,
scale only the latter readings by
100^min(i,j) and give

    i,j,dotA,dotB,scaledA,scaledB

Run an independent default and --details
checker for the tables and predictions.
