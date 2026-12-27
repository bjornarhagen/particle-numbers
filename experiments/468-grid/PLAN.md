# 468 · How many equally spaced sites for a single sine?

[461](../461-sixsites/) uses six sites in opposite pairs.
Try **five**, so we lose all the pairs. Can we still
recognize Fibonacci? Can four or fewer do as well?

## Claims

Keep [457's nonlinear ring and observation](../457-nodes/PLAN.md).
Use R=5/2, θ=x/R, γ=π(3−√5)/2, T=Rγ and initial
angle nθ+δ sin(θ+φ), with unknown 0≤δ≤1/4 and arbitrary
φ. Read J=exp(T/2)|u(T,x)|² at exact sites θ=2πi/L,
i=0,…,L−1. A common rotation can be absorbed in φ.

* Predict five sites suffice for every 10⁶≤n≤N, allowing
  independent absolute errors ≤1/(8N²) in J.
* Predict **exactly identical** readings on each smaller
  uniform grid L=1,2,3,4 for some launches at each pair
  n=Fⱼ≥10⁶ and 2n. The latter count lies between Fⱼ₊₁
  and Fⱼ₊₂. Allow different ripples at the two counts
  and on different grids.

Thus five should be the minimum for equally spaced sites
with a uniform guarantee over all such count ranges.
This does not give a minimum for arbitrary placements,
other measurements or a particular narrow range.

## Five sites

1. Reject if any reading lies outside [.93,1.07].
2. Apply [461's polynomial P](../461-sixsites/PLAN.md#remove-the-main-distortion)
   to each measured deficit 1−J. Call the five results Yᵢ.
3. With bars denoting a mean over the five readings, put

       μ=mean(Y)−2 |mean(Y exp(2iθ))|.

   Say Fibonacci if μ<0. All arithmetic after reading is
   exact. As in 461 one can compare squares if the mean
   is nonnegative.

### Why the first harmonic no longer hurts

Put k=n/R, Q=nγ reduced once modulo π to [−π/2,π/2],
a=δ sin γ, r=a cos(θ+φ), S=2r cot(γ)/R. From 457 use
A=exp(−T/2), c=−1+17T/32−3(1−A)/4,
B=1+5(1−A)/16. Define b=Q−c/k, w=b+r and z=Q+r.
By [457's camera formula](../457-nodes/PLAN.md#what-the-camera-sees),

    J=cos²w+(H+E)/k²,         |E|≤81001/k≤.20251,
    H=B cos²z−A sin²z cos²z/4−c S sin z cos z.

Indeed shifting cos² by −c/k absorbs both the first
correction and −c²cos(2z)/k², with error <1/k³.
Here .222<A<.224, 1.242<B<1.244, 0<c<1/64,
|S|≤.1 and |H|<1.262. The scaled reading error
is at most .02. By [452](../452-native/PLAN.md#why-fibonacci),
k|b|<.582 on Fibonacci counts and k|b|>2.18 otherwise.
Thus Fibonacci counts pass the gate since
|w|≤.25+.582/k and |1−J| including errors is below .063.

Under the gate sin²w<.071 and |w|<.27 since |w|<1.83
before gating and sin²(.27)>.071. Thus sin²z<.072,
|H−B|<.095. Use the function f of 461, with
f(sin²w)=w² also on this interval. Its derivative differs
from one by less than .06 on |d|≤.071, since the
coefficients beyond the first are ≤1/3. Truncate only
at the measured inputs |d|≤.07, using the same degree
as 461. The scaled tail there is at most .02. Hence

    |k²(Yᵢ−wᵢ²)+B|
      ≤ .06·1.244+1.06(.095+.20251+.02)+.02 < .44.

The square of b+a cos(θ+φ) has only the constant and
the first two harmonics. Five sites separate frequencies
−2,…,2 exactly. The constant is b²+a²/2. The second
harmonic has amplitude a²/2. The first harmonic,
which mixes b and the ripple, drops out of the score.

The score is the minimum over β of
mean(Yᵢ[1+2 cos(2θᵢ−β)]). For each β the weights inside
the mean have mean square three. By Cauchy–Schwarz,

    |k²μ−(k²b²−B)| ≤ .44√3 < .763.

This gives k²μ<−.14 for Fibonacci and k²μ>2.74
otherwise whenever the gate passes.

## Exact matches on smaller grids

Use n=Fⱼ≥10⁶ and 2n. Keep k=n/R for the smaller count.
Let p=kπ(nγ/π−Fⱼ₋₂), s=sign(p), and set

    a=|p−c|,       b=|2p−c/2|,       H=3B/4+b²−a².

These letters are local to the smaller grids.
The unit norm in [452](../452-native/PLAN.md#why-fibonacci)
gives .55<|p|<.566. Then .534<a<.582,
1.092<b<1.14 and 1.78<H<1.95.

At sites indexed by a value t below, choose the ripple
offsets Δₙ=sxt/k and Δ₂ₙ=syt/k. Let the scaled actual
brightness difference be Lₜ=k²(Jₙ−J₂ₙ). We use

    |Lₜ−[H−(x²−y²)t²−2(ax−by)t]| ≤ E,
    E=(9/8)81001/k < .228.                                    (1)

Indeed the incoming phases modulo π are (p+sxt)/k
and (4p+2syt)/(2k). Both numerators have magnitude
below five on the rectangles below. Extend [463's
small-angle estimate](../463-masking/PLAN.md#what-shift-is-needed)
to |q|≤5. For K=k or 2k the square replacement costs
≤2(5+c)(125/6+25c/2)/K², the B, c² and A terms
cost <33/K² and the slope term ≤5/(128K).
These fit within 1/K in addition to 81000/K.
Subtracting the two estimates gives (1).

### Four sites

Use t=√2 cos(θ+π/4), hence t=1,−1,−1,1 in order.
Use the signed heights s√2 x/(k sin γ) and s√2 y/(k sin γ)
with φ=π/4. A negative height can be absorbed in φ.
Reflection θ↦−2φ−θ transforms the initial field into
its conjugate times a constant unit phase and preserves
the relation to its velocity. Uniqueness gives equal
brightness at reflected sites for the whole evolution.
Thus there are only two distinct readings to match.

Use 1.2≤x≤2, .4≤y≤1.2. Form

    C=(L₁+L₋₁)/2        within E of H−x²+y²,
    D=(L₋₁−L₁)/4        within E/2 of ax−by.

Then C is strictly positive on the left edge x=1.2
and negative on the right x=2. The smallest center
on the left exceeds .50 and the largest on the right
is below −.61. D is positive at the bottom y=.4 and
negative at the top y=1.2 since
1.2·.534−.4·1.14>.18 and 2·.582−1.2·1.092<−.14.

### Three sites

Take t=−cos θ, so t=−1,1/2,1/2. Use φ=0 and
heights −sx/(k sin γ), −sy/(k sin γ). Again the repeated
readings are identical by reflection. Use
1.5≤x≤2.35 and −.5≤y≤.8. Form

    C=(L₋₁+2L_{1/2})/3     within E of H−(x²−y²)/2,
    D=(L₋₁−4L_{1/2})/6     within 5E/6 of ax−by−H/2.

The center of C is above .65 at the left and below
−.49 at the right. The center of D exceeds .37 at
the bottom and is below −.39 at the top. Thus all
four signs persist with the full error in (1).
All heights in either construction are below 1/4
since sin γ>.9 and k≥400000.

### Why both differences vanish somewhere

The maps (x,y)↦(C,D) are continuous by the bounded
force comparison in [456](../456-ripple/). Suppose a
map avoids zero. Its length has positive minimum.
Subdivide the rectangle into cells small enough by
uniform continuity that the images of all points of
each cell lie in one open half-plane through the origin.
Thus the signed shortest angle changes around its four
corners sum to zero. Add over the cells. Interior edges
cancel, so the sum on the outer boundary is also zero.

But starting at the lower left and walking counterclockwise,
the four sides force the image angles successively into
(0,π), (π/2,3π/2), (π,2π) and (3π/2,5π/2). The corner
signs put them in the overlaps. The final angle at
the starting corner is larger by 2π, a contradiction.
Hence a zero exists. Each pair of linear combinations
is invertible, so both actual brightness differences
vanish there. A subset of the four-site example gives
the one- and two-site results.

## Finite checks

Use j=31,32,39, then m=1,2, then h=0,2,10, then
l=0,1,2. Take n=mFⱼ, N=2Fⱼ, δ=0 for h=0 and
δ=2⁻ʰ otherwise, φ=lπ/10. Save 54 rows in order
to `tests.csv`.

    j,m,h,l,n,degree,score,raw,call,linear

Use the centers J from 457 before shifting the phase.
Check the five-site gate with all errors included.
Give k²μ for the polynomial and then for the raw
deficits in place of Y. Round down in units of 10⁻⁹.
For the raw score allow 1.733(81000/k+.02) in each
direction. For the polynomial multiply that allowance
by 1.06. Before rounding, call a certified yes +1,
a certified no −1 and an unresolved result zero.
Predict all signs resolved, call correct everywhere
and linear positive only for m=1 with h=0 or with h=10
and j≤32, positive in all those cases.

In `controls.csv` take j=31,…,40 and within each
j take L=3,4. Give 20 rows

    j,L,x,y,slack

Give the positive-x solution of the two **center**
equations for C=D=0 on the given rectangle. Also give
the smallest of the four signed edge margins for the
centers after subtracting each stated error allowance.
Round down in units of 10⁻⁹. Predict

* 1.9<x<2 and .08<y<.20 on three sites,
* 1.5<x<1.7 and .7<y<.9 on four,
* slack above .2 and .1 respectively.

The center solution need not give exact agreement.
The edge signs and continuity address the true wave.

Use two standalone standard Python calculations.
Check scalar inequalities by rational bounds. The
driver uses Machin's formula, integer square root,
exponential series, direct phase reduction, Taylor
series, the squared speed from 457, P as a power sum
and Fourier weights. Solve the center equations by
substitution and quadratic roots. The checker uses
arctangents of 1/2 and 1/3, root bisection, alternating
Fibonacci error, reciprocal exponential, angle addition,
the expanded brightness, Horner evaluation and a real
quadratic form in the five deficits for the harmonic
length. Bisect the center equations independently.
Check all guards, signs and integer rounding cells.
Retain misses. Leave insufficient precision or any
disagreement open. Verify every row by default with
additional reporting under `--details`.
