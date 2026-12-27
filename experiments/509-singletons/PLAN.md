# 509 · Can more markers replace a second peak?

Use the [490 ring and launch](../490-ripples/PLAN.md)
with R=5/2, smooth periodic starting angle error
ψ and its unit phase exp(iψ) having first four
physical derivatives bounded in magnitude by 1/4.
Fix one camera, taken as angular zero, and any
finite panel of **distinct** reference times

    0 < T₁ < ... < Tᵣ < πR,     βᵢ=Tᵢ/R,    Fᵢ=exp(−Tᵢ/2).

At each mark Fᵢ skip launch and take either
the last peak before the first low one, or
the first peak strictly below the mark. Use
**exact raw brightness**. Only one height per
mark reaches the reader, with no count of
returns, times or intervening events. The
entire fixed panel may be supplied in advance.

Predict that these reports can be identical
on two different counts, one Fibonacci and
one outside the list, for arbitrarily large
starting counts. Allow a different ripple on
each launch. The proof will even allow choosing
the retained side from earlier reports, provided
each mark is queried at most once.

## Assign the phase at each mark

Use odd angle ripples in angular coordinate v.
Then the phase shift at the camera at time t
is Δ(t)=ψ(t/R). To prescribe values dᵢ at Tᵢ
use the interpolation formula

    ψ(v) = Σᵢ dᵢ sin v / sin βᵢ · ∏_{j≠i} (cos v−cos βⱼ)/(cos βᵢ−cos βⱼ).

This is a sine polynomial through frequency r.
The sum of the absolute complex Fourier coefficients
is at most A max|dᵢ|, where

    A=Σᵢ 2^(r−1) / [sin βᵢ · ∏_{j≠i} |cos βᵢ−cos βⱼ|].

Indeed a sine or cosine costs one in that norm,
each shifted cosine costs at most two and
products cost at most the product of the norms.
The denominators are nonzero for these times.
Choose δ positive with

    δ≤.001,     6δ A max(1,r/R)⁴ < .01.                    (1)

For |dᵢ|≤6δ the first four physical derivatives
of ψ are therefore below .01 in magnitude.
Differentiating exp(iψ) gives bounds .01,
.01+.01², .01+3·.01²+.01³ and
.01+7·.01²+6·.01³+.01⁴, all below 1/4.

Choose an integer q>0 and integers pᵢ with

    |eᵢ|≤δ,     eᵢ=qβᵢ−pᵢπ.

For existence take integer M>π/δ. Partition the
unit r-cube into Mʳ equal boxes. Two of the
Mʳ+1 vectors of fractional parts of hβᵢ/π
for h=0,...,Mʳ share a box. Subtract them.
Thus q may depend strongly on the panel,
but can be fixed before the count is chosen.

Let n be a sufficiently large Fibonacci term.
Require the next term to exceed n+q, n≥10⁷,
nβ₁≥π and n(π−βᵣ)≥π. Put k=n/R and require

    E=(440100+2q)/k < δ/4.                                   (2)

For each i write nβᵢ=jᵢπ+xᵢ with 0≤xᵢ<π.
Clip xᵢ to the interval [4δ,π−4δ] to obtain τᵢ.
For each of the counts N=n+s q, s=0,1, let
w vary in [−δ,δ]ʳ. Interpolate the data

    dᵢ=τᵢ−xᵢ−s eᵢ+wᵢ.

These obey |dᵢ|≤6δ. With K=N/R and z=Kt+Δ(t),

    z(Tᵢ)=(jᵢ+s pᵢ)π+τᵢ+wᵢ.

The last term is in [3δ,π−3δ]. Thus we aim to
keep returns jᵢ+s pᵢ+bᵢ with bᵢ=0 for high and
bᵢ=1 for low. These indices lie between 1 and N
since 0≤pᵢ≤q.

## Exact matching of the maxima

Write H for the true maximum at one such return
and t* for its center, given by z(t*) equal
to that return number times π. By [490's estimates
through (5)](../490-ripples/PLAN.md#heights-near-the-marker)
there is exactly one maximum per swing, and

    |H exp(t*/2)−1| < 220000/K².

Up through the needed returns the peak heights
decrease strictly. The ratio of successive
center heights is at most exp(−π/[2(K+.25)]).
The two logarithmic errors total at most
440000/[K²(1−220000/K²)]<π/[2(K+.25)].
Here K≥4·10⁶. Only these initial swings matter.

With X=τᵢ+wᵢ−bᵢπ the shift bound |Δ′|≤.25
gives |Tᵢ−t*|≤π/(K−.25) and
|K(Tᵢ−t*)−X|≤.25π/(K−.25). Therefore

    |2k log(H/Fᵢ) − X| < E.                                  (3)

Indeed at scale K the two errors cost less
than (440001+.79)/K. Changing to scale k
adds at most |X|q/(RK)≤2q/k after multiplying
that approximation by k/K. Since E<δ/4, the
high peak is strictly above the mark and the
next strictly below for every w. This proves
the selection rule independently of the choice
of side.

Prescribe the following **exact** reported height
for each retained side:

    hᵢ(bᵢ)=Fᵢ exp[(τᵢ−bᵢπ)/(2k)].

Fix a side at each mark and fix s. The vector
of errors Gᵢ(w)=2k log(H/hᵢ(bᵢ)) is continuous
in the box. The initial data depend continuously
on w. The [wave integral](../490-ripples/PLAN.md#bound-the-smooth-part-of-the-moving-wave)
with bounded solution gives continuity by the
same local contraction on successive short
intervals. The windows |z−return·π|≤π/8
have continuously varying endpoints by strict
phase speed. A maximum over these windows
is continuous by rescaling each window to [0,1].
By (3), |Gᵢ(w)−wᵢ|<E. Thus w↦w−G(w) maps
the box continuously into itself. A fixed
point gives all the required equalities for
that launch. Apply the argument separately
for s=0,1.

### Why a fixed point exists

Here is a proof for this box. Surround it by
the simplex wᵢ≥−δ, Σwᵢ≤rδ. Extend the map
to the simplex by first clipping each input
to the box. Any fixed point lies in the box.
Write λ₀,...,λᵣ for barycentric coordinates
and P for the extended map. If there is no
fixed point, label each vertex v of any
subdivision by one i with λᵢ(v)>λᵢ(P(v)).
Such an index exists since both coordinate
sums are one. A label cannot occur on the
opposite face.

Subdivide repeatedly by barycenters, making
one smaller simplex per chain of nested faces
of dimensions 0 through r. These fit together
on common faces. Indeed, sorting the barycentric
coordinates expresses each point as a convex
combination of the centers of the successive
sets of largest coordinates, with weights
given by successive differences times the set
sizes. Ties give shared boundaries. The mesh
shrinks by a factor at most r/(r+1) per round
since centers of nested faces differ by at
most this fraction of the parent diameter.

The number of small simplices carrying all
labels is odd. Induct from a single vertex
in dimension zero. Count incidences with facets
carrying precisely 0,...,r−1. Interior facets
count twice. Boundary facets with those labels
are on the face opposite r, where the count
is odd by induction. A small simplex contributes
one if fully labeled, two if it has just those
r labels, and zero otherwise. This proves
the parity claim. Take a fully labeled simplex
at each refinement and a convergent subsequence
of its vertices labeled zero. All its other
vertices have the same limit. Continuity gives
λᵢ(v)≥λᵢ(P(v)) for all i at the limit. The
sums force equality, contradicting the assumption.

### Choosing which side to keep

The targets depend only on the mark and the
chosen side once n is fixed. Run a deterministic
selection rule on these proposed answers first.
Complete any unqueried sides arbitrarily, then
apply the construction. Both launches realize
that transcript. This covers changing query
order or sides based on earlier retained heights,
with replays if needed. It does not cover using
both heights at a mark, choosing a side by
inspecting other events, recording earlier
peaks or using additional timing information.

## Checks before running

Use the panels below in order. Index their
marks starting at one. In panel 0 take the
golden and reflected ratios βᵢ/π=α,1−α with
α=(3−√5)/2. Take p₁=6765 and p₂=q−6765.
In every other panel the panel number r is
its size. Take βᵢ/π=i/(r+1), q=r+1, pᵢ=i.

| Panel | δ | q | Predicted first index |
| ---: | ---: | ---: | ---: |
| 0 | 10⁻⁴ | 17711 | 53 |
| 1 | 10⁻³ | 2 | 48 |
| 2 | 10⁻⁴ | 3 | 53 |
| 3 | 10⁻⁵ | 4 | 58 |
| 4 | 10⁻⁶ | 5 | 63 |
| 6 | 10⁻⁸ | 7 | 72 |
| 8 | 10⁻¹⁰ | 9 | 82 |

For each panel take n at Fibonacci indices
90,91 in order. For each mark and b=0,1 write
104 rows in all in `tests.csv`

    panel,index,mark,b,n,q,return0,return1,target,report

Give the two selected return indices. Give
τᵢ rounded to nearest in units of 10⁻¹² and
hᵢ(b) rounded down in units of 10⁻⁶⁰. These
roundings are for display only. Predict all
panels meet the bounds and both sides have
the stated strict sign relative to the mark.
In panel 0 predict lower clipping at the
golden mark for even index, upper clipping
for odd index, reversed at the other mark.

For each panel take the predicted first index
in the table **minus one**, then that index.
Write 14 rows in `controls.csv`

    panel,index,n,q,derivative,phase,error,certified

Give 6δA max(1,r/R)⁴, max|eᵢ|/δ and E/δ,
each rounded to nearest in units of 10⁻⁹.
Round ties upward. Give 1 if all hypotheses
hold and 0 otherwise. Predict the first row
in each pair fails only (2) and the second
passes all tests. Failure of this bound leaves
the actual ambiguity open at that index.

Use standard Python and two independent routes.
Compute the interpolation cost from pairwise
cosine differences and independently from the
roots of the sine polynomial for regular grids.
Use rational enclosures or integer bounds for
all comparisons and rounded entries. Check
each row, allow `--details` and preserve all
failed forecasts. Leave inadequate precision
open. The tables check inputs and analytic
inequalities. Existence of the exact launches
comes from the argument above.
