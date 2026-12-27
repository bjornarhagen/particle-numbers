# 539 · Can the camera choose between just two starts?

Keep [537's setup](../537-choice/PLAN.md)
but allow only the first two starts.
Use n≥10⁷, R=5/2, k=n/R, T=πR/2,
F=exp(−T/2), full smooth waves and
continuous brightness error n^(−3/2).
Use 531's gates, accurate local counting
and any first eligible maximum with

    −.12 ≤ x₀ ≤ .019998,    xᵢ=−2 log(bᵢ/F),

before the first x>.019998. Number the
maxima bᵢ here by their offset from this
first eligible choice. Assume it is given
to the camera without any absolute index.
The reader receives only one unmodified
pair bᵢ,bᵢ₊ₘ with i=0 or 1. No time,
offset, index or bit accompanies it.

## Prediction

The camera can always transmit the count n,
the absolute index of its selected starting
peak, and its wait m. It need not recover
the discarded start or say which offset
it used. Use more widely separated wait
choices than 531. A factor of three should
turn a single step at the true wait into
an odd step under a competing interpretation.

### Measure

Define for j=0,1,…

    uⱼ=2010·3ʲ−10,    mⱼ=330·2010·3ʲ.

From the first two reports compute
P=√[π/(x₁−x₀)]. Choose the largest j with
uⱼ≤P, or zero if none. Set m=mⱼ. Obtain
the two last reports at offsets m and
m+1. Run the following reader on both
pairs and send the earliest pair for
which the reader selects this true j.
Use the original stored reports unchanged.

### Read one pair

For first coordinate x and last coordinate
x′ test all nonnegative h with

    uₕ−2 < √r < uₕ₊₁+2,    r=πmₕ/(x′−x).

At each h retain integers N≥10⁷ satisfying

    |r−N/R| < w,
    dist(rx+Nπ/2, πℤ)+λ|r−N/R| < B,

where λ=1.2772585. Use (w,B)=(.35,.99)
if h=0 and (.31,.92) otherwise. Compute
the nearest integer I to (rx+Nπ/2)/π
for the candidate absolute index. If just
one hypothesis survives return it. If two
survive, return the larger h when **its**
I is even. Otherwise return the smaller h.

### Why this should work

Predict 110√k<m<332√k and completion by
time 4.5. Use [534's extension](../534-timing/)
and [512's joint bound](../512-window/).
For each true pair seek frequency error
from k+Δ′(T) below .1 and phase error
below .017. At j≥1 the true gap is much
shorter in time, under .175. Seek sharper
bounds .054 and .0091 respectively.

Check that across both pairs together
there are at most two adjacent wait labels.
A single viable label for either pair
already gives an option to the camera.
If both pairs are ambiguous and the true
label is higher, its actual starting index
changes by one. If the true label is lower,
the false higher interpretations multiply
the frequency estimates by three. Use the
short gap implied by this higher candidate
to seek a change in the false frequency
below .14 and a difference of 3π within
.029 in the products rx. Prove both higher
counts then coincide using the joint cut
and both higher indices differ by three.
This should force a successful choice.

## Test reports

Take n=10⁷,10⁷+1,Ru₁²,Ru₂²,102334155 in
order. For each use [531's five profiles](../531-pilot/PLAN.md#test-reports)
and its offsets a=−119,−60,0,19. Set the
first absolute peak index H to the nearest
integer to n/2+ka/(1000π), with ties down.
Finally use σ=−1,1. At offsets l=0,1,m,m+1
in that order use

    z=π(H+l−n/2)/k,    y=z−Δ(T+z)/k,
    report=F exp(−y/2)+sign·.9/n^(3/2)

with signs σ,−σ,−σ,σ respectively. Choose
the wait from the first two reports before
generating the others. Check all four
against actual peak bounds. Predict
changing σ changes j at every profile
and offset when n=Ru₁² or Ru₂². Give 200
rows in tests.csv with columns

    n,case,a,sign,H,j,m,c0,c1,d0,d1,i,b,far,decoded,count,index

Give c0,c1 as numbers of viable hypotheses
on the two pairs, d0,d1 as the two reader
decisions for the wait label and i as the
selected offset. Give b,far as the actual
transmitted pair and the last three fields
as its decoded label, count and index.

## Ambiguous controls

For each g=0,1,2,5,10 in order set
p=50·3ᵍ. For each a=0,1 compare labels
j=g and g+1 in that order. Use pure
counts n=p mⱼ and take the first absolute
index H=n/2+a·3^(j−g). Prescribe exact
center damping

    F exp[−πR(H+l−n/2)/(2n)]

at all four offsets. Predict the first two
reports select j. The first possible pair
is identical for both counts and forces the
same decision, so one of the two cameras
must use its second pair. Predict success
with both starts and both choices of i,
including cases where the higher count
has a single viable label at offset one.
Try extending to all g. Give 20 rows in
controls.csv with columns

    g,a,n,H,j,m,c0,c1,d0,d1,i,b,far,decoded,count,index

## Checks

Use guarded standard Python arithmetic
and independent verification of all rows,
including the pilot, both reader decisions,
the selected pair, analytic margins and
peak bounds. Display heights rounded down
in units of 10⁻³⁰. All decisions use
unrounded values. Check the exact control
identities algebraically. Replay all rows
by default, with extra output on --details.
Keep missed predictions and mark unresolved
comparisons as open.
