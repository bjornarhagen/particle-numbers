# 620 · Can the receiver keep a permanent answer?

Use the uniform finite Hamiltonian
families in [614](../614-relay/)
and [617](../617-distance/).
The inputs start near the resting
square-root launch. Output intensity
is y_d². A readout separated from
the blank by η>0 must have
st(y_d²−1)≥η. Count both signs.

## Predictions before any calculations

* For any bounded positive-volume
  ensemble initially inside the blank
  band |y_d²−1|<η, expect the subset
  staying correct after any finite
  settling time to have zero volume.
  Include a bound on the fraction
  correct for N successive samples
  after a prescribed delay. Try to
  prove it directly by disjoint sets.
* Distinguish open balls at the
  blank, the zero-margin case, and
  fixed preparations at rest. Explain
  time reversal and the limits of
  the volume argument. Give a counter
  example to overextending it.
* Expect large finite bounds, with
  explicit costs of reducing launch
  error or changing dimension. Avoid
  inferring lifetimes from these bounds.

## Tests

For n real fields assume G has
unit diagonal, smallest eigenvalue
at least 1/4 and no direct input
link. This includes 614's main
choice and 617's small inner band
designs with c≤.62. Use coordinates

    z = G^(1/2)(y²−1)/2,  w = y′/√2.

Consider balls of radius r about
each nominal launch in z,w,
restricted to the central slab
of half-width η/4 along the unit
normal to the output plane. Use
the positive well. Prove every
launch has the prescribed input
signs and starts inside the band.

In tests.csv take n=4,5,8,10,
a=10^(−p) for p=2,4,6 and
r=a/2^q for q=2,4,8,16, in this
order. Set η=a²/4. Store 48 rows

    n,p,q,clipped,bound

where clipped is 1 if η/4<r
and bound is an integer B such
that at most B/N of each ensemble
can be correct at all N samples
L,2L,…,NL for any fixed L>0.
Use uniform canonical volume.
For reproducible conservative
rounding take R=1.415a+r, Jacobian
ratio ≤((1+4R)/(1−4R))^ceil(n/2).
Bound cap and slab volumes by
slicing 2n-balls, using exponents
n−1 and n respectively in place
of n−1/2 on 1−u² for a normalized
slice position u. Round B upward.
Verify by two exact rational methods.

## Counterexample and controls

Use G with two fields and one
off-diagonal entry −1/2 and its
transpose. Hold the second at zero
by its initial data. Start the
first at √(1+δ) at rest. Expect
the blank δ=0 to give an exact
sech(t/√2) orbit settling below
any threshold between 0 and 1.
For either sign of small δ≠0
expect a finite intensity return,
growing logarithmically as δ→0.

In controls.csv use q in
4,8,12,16,24,32,40,52 then s=−1,1,
with δ=s·2^(−q). Store 16 rows

    q,s,period,ratio

where period is the first positive
return of the intensity to its
initial value and ratio divides it
by √2 log(16/|δ|). Expect ratio
approaching one. Round these two
columns in units of 10⁻¹⁰. Compute
the elliptic integral by the
arithmetic-geometric mean. Verify
by direct quadrature at two
resolutions, seeking absolute
agreement within 10⁻⁸ throughout.
Keep any misses. Use standard
Python throughout.
