# 531 · Start at an unknown peak

Can a camera recover the count without
knowing the rank of the first peak it saves,
even relative to the marker? Keep [515's
smooth wave, gates and clock](../515-stride/PLAN.md).
Use n≥10⁷ with no ceiling, k=n/R, R=5/2,
T=πR/2, F=exp(−T/2) and continuous brightness
error up to n^(−3/2).

## Measurement

From launch use the .04, .10, .04 gates.
For each reported maximum b put x=−2 log(b/F).
Allow **any** first saved peak b₀ with

    −.12 ≤ x₀ ≤ .02

before the first x>.02. No pre-marker return
count or index is known. Predict this window
contains more than .044k genuine peaks. Keep
b₀ and measure the very next peak b₁. Use
that short interval to choose a longer wait.
Define

    r=9/8,      uⱼ=2000 rʲ,     j=0,1,…
    mⱼ=floor(30uⱼ)+1500,
    P=√[π/(x₁−x₀)].

Use the largest j with uⱼ≤P, or zero if none.
Record its parity and discard b₁. Save the
height b₂ at mⱼ returns **after b₀**. Thus
there are mⱼ−1 further returns after b₁.
This study assumes an accurate counter
after b₀ and genuine reported peaks. Use
the exact same stored b₀ for the initial
calculation and at the reader.

Predict b₀,b₂ and that one bit suffice to
recover n and the index of the first stored
peak for every allowed launch and rank.
Also predict the two endpoints without the
bit can coincide at different counts under
this particular rule.

## Reader

Write D=x₂−x₀. Among nonnegative j of the
reported parity keep those satisfying

    uⱼ−2 < √(πmⱼ/D) < r uⱼ+2.

Predict exactly one candidate. Put s=πmⱼ/D,
and as in [514](../514-tolerance/README.md#reader)
keep N≥10⁷ satisfying both

    |s−N/R| < .4,
    dist(sx₀+Nπ/2, πℤ)+1.18 |s−N/R| < π/4+.236.

Round N/2+Nx₀/(πR) to obtain the first
saved peak index.

Use [515's log estimate](../515-stride/README.md#find-the-second-low-return)
through time four. Seek |P−√k|<1.5,
26.6√k<mⱼ<30.8√k, |s−k−Δ′(T)|<.127
and phase error below .0191. Verify the
last required swing ends before time four.
For the phase estimate use Taylor expansion
between T and the first saved center. Use
the joint ripple bound of 514.

For each j the reader test allows an
interval of D values. Show any two with
the same parity are disjoint. In particular
try the uniform inequality

    (30u+1499)(r²u−2)² > (30r²u+1500)(ru+2)²

for every u≥2000. The positive constant in
the wait is intended to separate intervals
that would otherwise touch.

## Test reports

Take n=10⁷,10⁷+1,12656250,102334155,
1134903170 in order. Use the five
[profiles of 515](../515-stride/PLAN.md#test-reports)
in order. For each take a=−119,−60,0,19
in order and choose the first peak index
i nearest to n/2+ka/(1000π), breaking
ties downward. Finally use σ=−1,1.

For peak numbers l=i,i+1,i+mⱼ set

    z=π(l−n/2)/k,    y=z−Δ(T+z)/k,
    b=F exp(−y/2)+sign·.9/n^(3/2),

with respective signs σ,−σ,σ. Set mⱼ from
the first two reports before computing the
last. Verify all three against the true
peak bounds. We predict at n=12656250
that changing only the sensor errors changes
the selected j at every profile and a.

In tests.csv give 200 rows in that nesting

    n,case,a,sign,i,j,m,b0,b1,b2,bit,decoded_j,count,index

Use only b₀,b₂ and the parity bit for the
three decoded quantities. Other columns
are for verification.

## Controls with equal endpoints

For each j=0,1,2,4,6,10,20,40 in that
order put p=2 floor(96rʲ). Compare even
counts n₀=p mⱼ and n₁=p mⱼ₊₁, with no
angle ripple. For each count n take i=n/2
and prescribe

    b₀=F,    b₁=F exp[−π/(2k)],    b₂=F exp[−πR/(2p)].

Predict both launches can realize the
reports. The first and last heights match
exactly. The middle reports should select
the corresponding two waits with opposite
parity. Try proving these claims for
every j≥0.

Use controls.csv with 16 rows, smaller
count first in each pair, and fields

    pair,n,j,m,b0,b1,b2,bit,decoded_j,count,index

Give pair as the smaller exponent in the
pair and j as the actual exponent.

## Verification

Use standard Python with guarded arithmetic.
Display heights rounded down in units of
10⁻³⁰ and use unrounded data throughout
decisions. Replay all rows by default,
including analytic bounds and independent
peak checks. Use --details for extra output.
Keep missed forecasts and mark unresolved
comparisons as open.
