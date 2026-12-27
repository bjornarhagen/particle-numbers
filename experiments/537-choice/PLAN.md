# 537 · Can the camera choose which pair to send?

With a fixed first peak, [535](../535-limits/)
finds an obstruction even if the camera
can inspect every candidate last peak.
Change one feature. Give the camera three
successive starting peaks and let it choose
which one to send together with its own
distant peak. Does this remove the need
to send the extra bit of [531](../531-pilot/)?

## Prediction

Use 531's smooth launches, n≥10⁷ without
a ceiling, k=n/R, R=5/2, T=πR/2, and
F=exp(−T/2). Observe the .04, .10, .04
gates under an order-preserving clock with
continuous brightness error ≤n^(−3/2).
Use genuine measured peaks and a correct
local counter throughout.

Write xᵢ=−2 log(bᵢ/F) at the ith offset
from the first available peak b₀. Accept
any b₀ with

    −.12 ≤ x₀ ≤ .019998

before the first x>.019998. This reserves
room for two extra starting peaks in 531's
window. Predict more than .044k choices.
Use b₀ and the next peak b₁ to set 531's
wait from the short gap. Put

    r=9/8,    uⱼ=2000 rʲ,    P=√[π/(x₁−x₀)].

Choose the largest j≥0 with uⱼ≤P, or
zero if none. Put m=floor(30uⱼ)+1500.
Measure all six heights needed for the
pairs bᵢ,bᵢ₊ₘ at i=0,1,2. Use exactly
the same b₀,b₁ as in the short gap.

For each i compute

    Dᵢ=xᵢ₊ₘ−xᵢ,      Aᵢ=630π xᵢ / Dᵢ².

Take the earliest i with floor(Aᵢ) and j
of the same parity. Floor means round down
even for negative values. Send only that
pair, in order, unchanged. No index, wait,
label or other message accompanies it.

From the pair alone compute Aᵢ and use
floor(Aᵢ) mod 2 as the bit in [531's
reader](../531-pilot/PLAN.md#reader).
Predict recovery of j, n and the absolute
index of the selected starting peak.
The index of b₀ itself is not requested.

Show the bounds of 531 including time,
spacing, phase and identification of j
hold for each shifted pair at the common
wait, even though b₀,b₁ set it. With
sᵢ=mπ/Dᵢ and Δ the phase shift as in 531,
seek |sᵢ−k−Δ′(T)|<.127. Use

    Aᵢ = 630 sᵢ² xᵢ/(πm²)

to prove .64<Aᵢ₊₁−Aᵢ<.92. Predict all
three positions together always supply
both parities. Try breaking the same rule
when only i=0,1 are allowed. This last
test concerns this specific label and
the prescribed wait.

## Test reports

Take all 200 trials of [531](../531-pilot/PLAN.md#test-reports)
with the same n, case, a, sign σ and
initial index h in that order. Construct
each pair by the same one-step center
correction and raw bias magnitude .9/n^(3/2).
Use sign σ(−1)ⁱ for bᵢ and the opposite
sign for bᵢ₊ₘ. Check all six heights are
feasible and the reader succeeds using
only the transmitted pair. Predict all
three choices of i occur, both signs
of the floor occur and every pair in
the trial respects the increment bounds.

In tests.csv use 200 rows in that order

    n,case,a,sign,h,j,m,L0,L1,L2,i,b,far,decoded_j,count,index

with L0,L1,L2 the three signed floors,
b,far the heights actually sent and index
the recovered selected index h+i.

## Pure controls

Take j=0,1,2,3,10,11,20,21,40,41. Set
p=2 floor(96 rʲ) and n=p mⱼ, using the
wait at that j. Take a pure wave starting
at h=n/2 and use exact center dampings
F exp(−πl/(2k)) at all six offsets l.
Check realizability. Predict these give
the stated j, L0=L1=0, L2=1, and i=0
for even j or i=2 for odd j. Thus for odd
j the first two starts do not suffice.
Seek this behavior for every j≥0.

In controls.csv use ten rows in that order

    n,h,j,m,L0,L1,L2,i,b,far,decoded_j,count,index

Use unrounded data for every decision and
round the two heights down in units of
10⁻³⁰ on output. Check exact integer cases
algebraically. Use two guarded standard
Python routes with independent arithmetic
as in 531. Verify all bounds and all rows
by default and support `--details`. Retain
missed forecasts. Label uncertified
comparisons open.
