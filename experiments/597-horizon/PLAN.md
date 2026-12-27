# 597 · Can a receiver halve the wait?

Follow [595](../595-kernel/).
The same model allows both waves
to be complex. Write □=∂t²−∂x²,
I=|v|² and U=|C|². Keep

    □C = (1−U−2I) C,
    □v = (1−2U−16I) v

on the ring of length 96. Supply
smooth initial profiles ε(f+i g)
for C at rest. Repeat the same
unknown smooth v and v_t for every
profile and amplitude. Read U
alone at every position.

## Predictions

* The coefficients of ε², ε⁴ and
  ε⁶ in U over 0<t<24 suffice to
  identify the entire carrier state
  up to one global orthogonal map.
  This is the finite propagation
  lower bound even for full responses.
  The first two coefficients alone
  require twice as long.
* Try to prove this at zeros too.
  Use a finite set of profiles with
  no common zero of the leading
  field, products of polynomials
  in their weights and a time integral
  estimate. Seek the fourth order
  response of I from U.
* Use causal dot products from 595
  to remove second interactions
  along one path. Two independent
  real components of C should let
  us compare two disturbances when
  their leading edges meet. Check
  antipodal points and recovering
  both initial velocities.
* Test whether simple polarization
  of one real quartic response could
  suffice for a general pairing.
  Distinguish this from using extra
  wave constraints as proposed for
  a separate follow-up.

## Finite diagnostic

For n=2 through 6, then mode 0,1,
use the triangular array of 595,

    r(i,j) = fᵢ+fⱼ + Σ w(a,b) r(a,b),
    j<b≤a<i.

Use w=0 in mode 0 and
((3a+2b) mod 5)−2 in mode 1.
Let Y(f) be the array of r² with
m=n(n+1)/2 entries. For an unknown
symmetric m by m matrix D write
Q(y)=yᵀ D y. Measure

    Q(Y(f)),
    Q(Y(f)+Y(g))−Q(Y(f))−Q(Y(g)).

In the first line use f equal to
all ones plus any nonnegative integer
vector summing to four. In the second
line take all unordered pairs of
profiles made this way using sums
of two, including repeats. Predict
rank binom(n+3,4) for line one and
m(m+1)/2 for line two. Test modulo
101 as an exact lower bound over
the rationals. In tests.csv store
ten rows with

    n,mode,sites,unknowns,real,pair

where sites=m, unknowns=m(m+1)/2
and the last two columns are ranks.

As a concrete challenge even at
rank two or less, use

    A(f) = (f₀²−f₁², 2f₀f₁),
    B(f) = (f₀²+f₁², 0).

Predict identical individual norms
but distinct norms of sums for
nonparallel f and g. In controls.csv
use the lexicographic 81 choices
of four entries from 1,2,3. Record
the four entries, |A(f)|², |B(f)|²,
|A(f)+A(g)|² and |B(f)+B(g)|² as

    f0,f1,g0,g1,a,b,sumA,sumB

Check both tables independently
with default and --details options.
These tests isolate a recovery step.
They cannot prove an obstruction
under all the constraints of the
wave equations.
