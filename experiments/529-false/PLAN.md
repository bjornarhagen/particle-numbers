# 529 · One arbitrary height after the camera counts

Keep [515's smooth wave and camera](../515-stride/)
with R=5/2, k=n/R and n≥10⁸ with no ceiling.
Observe continuously under an order-preserving
clock with raw brightness error ≤n^(−3/2)
and the .04 and .10 gates. The quarter marker
is F=exp(−5π/8), T=πR/2. Keep b₀, the maximum
immediately after the first maximum strictly
below F. From this stored value compute

    m=floor(20√[π/(1−b₀/F)]).

## Error model and predictions

Every selected peak is a genuine measurement
at the specified return. The counter works
perfectly and peak selection is unchanged.
After all heights are acquired, allow one
of them to be replaced by any real number,
including b₀. The reader sees only the
ordered reports and the fixed settings.
In particular m is unavailable.

Predict recovery for all these counts with
**four** reports. Use H=3000 and offsets in
returns from b₀

    pᵢ(m)=i m+i(i−1)H/2,    i=0,…,3.

The first wait is unchanged. The later
waits increase by H each. The reason is to
let the later heights identify m if b₀ is
unreliable.

Predict failure with three reports for
any protocol beginning with this same b₀,
even if the camera can choose two later
returns by any deterministic rule. Assume
each allowed launch produces three genuine
reports. If the four-height proof fails,
try five by adding p₄ and using successive
differences of three correct reports to
identify m.

Predict failure of this four-height rule
if a single replacement can instead change
b₀ **before** the computation of m. In
this test b₀ has already been selected by
the ordinary gates. Only the saved value
changes. Choose a replacement giving a
valid but fixed m=40000.

## Any two correct positions should suffice

For each pair i<j put xᵢ=−2 log(bᵢ/F)
and similarly xⱼ. Reject nonpositive
heights or xⱼ≤xᵢ. If i=0 use the floor
formula directly, rejecting a nonpositive
denominator. Otherwise put

    D=(xⱼ−xᵢ)/(j−i),      d=(i+j−1)H/2,
    U(s)=xᵢ−iD+ijHD/[2(s+d)].

Keep the unique integer s, if there is one,
satisfying

    s≥100000,     1200≤sD≤2800,
    |U(s)−800π/s²| < 700000/s³.                            (1)

This extrapolates the measured gap back to
the second low as if phase were linear. At
s=m use [522's bounds](../522-many/README.md)
on m and [515's log estimate](../515-stride/README.md)
on each x. Bound the curvature in time by
the phase curvature ≤.25 divided by minimum
phase speed. Compare x₀ with 800π/m² using
the exact interval from the floor. Seek
strict separation of consecutive trial values
by differentiating the residual in (1).

Set s=m once identified. Put

    r=π[pⱼ(m)−pᵢ(m)]/(xⱼ−xᵢ).

Try to prove

    |r−k−Δ′(T)|<.14,
    dist(rxᵢ+nπ/2+Δ(T), πℤ)<.01.

Here Δ is the phase shift in 515. Check
that the last swing ends before time four.
Apply [514's joint bound](../514-tolerance/README.md#a-short-inequality-for-the-ripple)
using candidates N≥10⁸ with

    |r−N/R|<.4,
    dist(rxᵢ+Nπ/2, πℤ)+1.18 |r−N/R| < π/4+.236.

Accept a pair only with a unique (m,N).
Find any three positions whose three
pair results agree. Two such triples
overlap in at least two positions, forcing
a unique answer. No identification of
the corrupted position is required.

## Constructed reports

Take n=10⁸,10⁸+1,10¹⁰,10¹⁰+1. At angular
zero take no ripple, then ±.26 sin(2θ),
then ±.2 sin θ as cases 0 through 4. Put
L=floor(n/2)+2 except for even n in case 4
where it is one earlier. Use exact peaks
before L. For σ=−1,+1 construct each report
from return J=L+pᵢ(m) by

    z=π(J−n/2)/k,
    xᵢ=z−Δ(T+z)/k+3σ(−1)ⁱ/k^(3/2),
    bᵢ=F exp(−xᵢ/2).

At i=0 no knowledge of m is needed. Verify
that these heights including the selection
of the second low are admissible. In turn
replace each of the four stored heights by

    F exp[−(xᵢ+π/k)/2]

after measurement. Predict recovery of m
and n in every case, including all six
pairs before replacement.

## Necessity and timing

For the three-height lower bound use two
unperturbed launches at even n and n+2.
Give both the same b₀ by a small allowed
continuous error. Then splice their later
heights, changing only one per launch.

To test a replacement before setting m,
use the same two pure launches at much
larger counts. Force the stored first
height to F(1−400π/40000²). Then all
three later offsets are fixed. Try using
the lower count's center damping at each
later index as the common report. Verify
feasibility with 510's peak bound through
time four and continuous realization of
the remaining errors.

## Checks before calculation

Use rational or guarded standard Python
calculations with two independent routes.
Check the analytic margins, signs, floors,
peak costs and all answers. Replay all rows
by default with additional output under
`--details`. Keep misses and label comparisons
with insufficient precision as open.

In tests.csv give 160 rows in order n, case,
sign, replaced position 0 through 3. Use

    n,case,sign,index,m,b0,b1,b2,b3,wait,answer

with the four transmitted heights after
replacement rounded down in units of 10⁻³⁰.
Give the recovered wait and count last.
Use unrounded values for all decisions.

In controls.csv give four rows at even
n=10¹⁴,10¹⁶,10¹⁸,10²⁰. Write

    n,anchor,cost0,cost1,cost2,cost3

Use the center damping F exp(−π/k)
of the lower center as the common b₀ for
the three-height argument. Round down in
units of 10⁻³⁰. Column cost0 uses this
anchor. The other three costs use the later
fixed offsets in the premature replacement
argument. For each offset p and launch
N=n,n+2 set A=F exp[−π(2+p)/(2(N/R))].
Use the maximum of

    N^(3/2)(|A−report|+2A/(N/R)²)

over both launches, rounded up in units of
10⁻⁹. Predict all these costs below one.
