# 516 · How much does keeping a block of peaks help?

Keep the [510 camera and launch](../510-quarter/PLAN.md#predictions-and-rule),
R=5/2, k=n/R, T=πR/2 and F=exp(−T/2).
Write

    C=3π/80,      e*=F R² C.

[514](../514-tolerance/) gives the limiting
error e*/n² for the two peaks immediately
around the marker. Try to extend this to
**any short block of consecutive peaks**.

## Observation and predictions

At the first reported maximum below F,
keep m peaks before it, that first low peak
and the next m−1 peaks. Give the reader
their heights in order. The distance between
the first and last in returns is w=2m−1.
The reader knows m. There is no starting
peak index, clock reading or prior count
ceiling. Assume m is fixed for the experiment
and shared by any counts being compared.

Permit continuous additive errors at most
bw/n². Predict the following finite statements
for n≥10⁸, 1≤w≤k/1000. Put

    x=w/k,      a=4x+7600/(wk).

1. Recovery of every count if b≤F R²(C−a).
2. Ambiguity between **every odd n and n+2**
   if b≥F R²(C+a). Use n in a and each
   launch's own count in its error denominator.

Thus for w=o(n), predict **the same limiting
coefficient e*** per return of span, even for
bounded w. The negative result must use one
common block size on the two launches. A
choice of m that itself discloses information
about n is outside that comparison. Leave
equality at the limiting coefficient open.

## Recover the count

For the first and last heights h,l and the
last high peak p use

    d=log(h/l)/w,     r=π/(2d),     P=2r log(p/F).

Use [514's two cuts](../514-tolerance/README.md#reader)
with P in place of πf. Show the true count
passes and that no two integers can pass.

Use the [510 peak estimate](../510-quarter/README.md#a-smaller-error-through-time-four)
for returns through time four. For a phase
center t with true peak H this gives

    |H exp(t/2)−1−κ(t)/k²| ≤ 7486/k³,
    κ(t)=9/4−17t/64−11 exp(−t/2)/16.

Check the gates, the location of the retained
peaks and signs relative to F under the new
noise budget. The plan is to use |t−T|≤6x
for the endpoints and |t−T|≤5.71/k for p.
For any of those reports u seek

    k²|log u+t/2−κ(t)/k²| ≤ 7487/k+(1+4x)w(C−a).

If ρ is half the mean interval between the
endpoint centers, this gives

    |d−ρ| ≤ 2Y/k²,
    Y=(1+4x)(C−a)+(7487/w+1)/k.

Prove |r−k−D|<.15 as in 514, using 1.5x
for variation of the local slope about
D=Δ′(T). Bound the error in P modulo π
relative to nπ/2+Δ(T) by .0004. The
[spatial inequality](../514-tolerance/README.md#a-short-inequality-for-the-ripple)
allows this much. It is important to use a
peak close to F for P even when w is large.

## Match all the peaks

At count n+2s for s=0,1 put σ=(−1)ˢ,
K=k+.8s. In angular position θ relative to
the camera take

    ψₛ(θ)=σ[−(1−4δ)(5/16) sin(2θ) + δ sin θ].

For odd n use δ=0, as in 514. Index the
block by i=0,…,w starting at (n−w)/2+s.
Then Xᵢ=π(w/2−i) is the phase distance
from that return to the mark before any
ripple. Give both launches **all** the reports

    Mᵢ=F exp[Xᵢ/(2(k+.4))+κ(T)/k²].

Also try the following construction for even n.
Start at n/2+s, put Xᵢ=−πi and
δ=.075πw/k. Now w can be any positive integer
up to k/1000. The same formula gives one high
report M₀ and w lows. This will serve as the
adaptive example below. The true peak at i=0
may lie on the other side of F. Only the
reported comparison determines the crossing.

Verify the derivative bounds for exp(iψₛ).
For the true center offset y=T−t use

    |(k+.4−σ(.15+δ))y−Xᵢ−σδ| ≤ y²/8.

Predict both constructions have costs at most

    (n+2s)² |Hₛᵢ−Mᵢ| ≤ F R² w(C+a).

The central estimate should be

    |y−Xᵢ/(k+.4)| ≤ w(.075π+2.2x)/k².

In the even case the angle correction δ
centers the discrepancy in the middle of
the block. In both cases check peak selection
and continuous realization. This must cover
all intervening heights, including those an
adaptive reader might elect to keep.

## Adaptive distance

Use [515's rule](../515-stride/PLAN.md#prediction).
To avoid a conflict with m in the symmetric
block, call its gap g. The second low peak b₂
sets

    g=floor(40000 [π/(4·10⁶ (1−b₂/F))]^γ).

For each fixed γ in [0,1) predict a limiting
multiplier on 515's error ε of

    c*=40000 e*/√10⁷.

For multipliers below c* use the same
measurement as 515 with 514's cuts and the
logarithmic estimates above. For multipliers
above c* seek identical pairs at arbitrarily
large n and n+2. Both launches must use
exactly the same stored b₂ and hence g.

For 0<γ<1 try the even construction with
w=g+2, b₂=M₂. This choice is well-defined
because M₂ does not depend on w. For γ=0,
g=40000 stays fixed. Try odd n with peak
numbers floor(n/2)+s+2+i, i=0,…,g. Use
Xᵢ=−π(1.5+i) and δ=.075π(g+3)/k to center
the error on this shorter block. Only the
two saved reports are needed in this case.
Exclude γ=1 and leave equality open.

## Checks before calculation

Use standard Python with rational or integer
bounds and two separate implementations.
Check the scalar bounds, the tables and
the endpoint examples against the peak
estimate. For at least one route bracket
the phase centers directly. Use unrounded
numbers throughout decisions. Keep missed
forecasts and leave insufficiently resolved
comparisons open.

In tests.csv use odd n at Fibonacci indices
40, 50, 61, 70 in order, with F₁=F₂=1.
For each use m=1, floor(√n), floor(n/5000)
in order. Give

    n,m,w,first,last,lower,upper

with first and last the common reports M₀
and M_w rounded down in units of 10⁻⁴⁰.
Give F R²(C−a) rounded down and F R²(C+a)
rounded up in units of 10⁻¹². Predict both
strictly between .099 and .108 with e*
strictly between them. Predict the last
square-root row has width below 10⁻⁵.

In controls.csv use even n at Fibonacci indices
51, 60, 69, 78 and γ=1/2. Give

    n,g,second,last,limit,upper,plain

with second and last the common M₂ and M_w
rounded as above. Give c* rounded down and
F R² w(C+a)/√n rounded up in units of
10⁻¹². Predict these straddle 1.307 to
1.33 in the sense 1.307<c*<upper<1.33,
with width below .0001 on the last row.
Try to prove 1.33 sufficient for ambiguity
for every even n≥10¹⁰ at this γ.

To isolate the role of the small phase
adjustment, keep these return indices but
use δ=0. At the last peak put Aₛ=exp(−tₛ/2)
at each new center and bound Hₛ by

    Aₛ[1+κ(tₛ)/K² ± 7486/K³].

Write L₁ for the lower end at n+2 and U₀
for the upper at n. Give as plain the value

    (L₁−U₀) / [n^(−3/2)+(n+2)^(−3/2)]

rounded down in units of 10⁻¹². Predict
this exceeds 2.5 on every row, making a
shared final report impossible at 1.33
for these unadjusted profiles and indices.

Replay every row by default. Support extra
output with `--details`.
