# 542 · Rounding after the choice

[537's selector](../537-choice/) computes
a signed floor from a pair of heights and
chooses a pair using that floor's parity.
An extra rounding step **after** this choice
can change the parity. Can we protect the
choice while keeping the same three starts?

## Prediction and rule

Keep all of [537's camera settings](../537-choice/PLAN.md#prediction),
including n≥10⁷ and the permitted window
−.12≤x₀≤.019998, where x=−2 log(b/F),
F=exp(−5π/8), R=5/2, k=n/R. For ε=n^(−3/2),
allow any fixed 0≤λ≤1. Use continuous sensor
error ≤λε, then let each delivered height
differ from the chosen measurement by at
most (1−λ)ε. These final changes are arbitrary
and need not agree in sign. They do not
affect the wait or which heights the camera
selects. Keep a correct local count.

Use b₀,b₁ at the camera to set j and m as
in 537. For i=0,1,2 compute on the original
measurements

    Aᵢ=630π xᵢ/(xᵢ₊ₘ−xᵢ)².

Choose the earliest i with floor(Aᵢ) of
the same parity as j **and**

    dist(Aᵢ, integers) ≥ .03.

Send just bᵢ,bᵢ₊ₘ. The reader receives
the possibly altered pair, recomputes A
and uses its floor parity as in [531](../531-pilot/PLAN.md#reader).
Use the original phase and spacing tests,
with no window check on the delivered
height. The camera alone enforces the window.

Predict that the camera always has a choice
and the reader recovers j, n and the absolute
index of the selected start. Use 537's
bounds .64<Aᵢ₊₁−Aᵢ<.92 to check both
parities with the margin. For the measured
gap and the delivered gap, compare speeds
s=mπ/gap at the unchanged m. Seek a
difference below .254, giving a change
in A below .02 with the log error bound.
Use the original start height to bound
the true center time even when delivery
takes x outside the window.

## Trials

Take all 200 trials of [537](../537-choice/PLAN.md#test-reports)
with the same indices and bias signs but
raw bias magnitude .45ε. Use λ=.5. Apply
five changes after selection in this order.

| Code | Delivery change |
| ---: | --- |
| 0 | Round both to nearest at 16 decimal places, ties up |
| 1 | Add (−1,−1) ε/2 |
| 2 | Add (−1,+1) ε/2 |
| 3 | Add (+1,−1) ε/2 |
| 4 | Add (+1,+1) ε/2 |

Predict that all six original heights are
feasible, all deliveries fit and every
decision works. Seek all three selected
starts and at least one change from 537's
original selection on the same measurements.

In tests.csv give 1000 rows in that order,
delivery innermost, with

    n,case,a,sign,h,j,m,old,i,mode,L,after,b,far,decoded_j,count,index

where old is the start 537 would use on
these measurements. Give the new i and
its floor before and after delivery. Send
the delivered heights b,far to the reader.

## Try to defeat the old rule

For n=11808000 and 13248000 start at h=n/2
on pure waves and prescribe the center
dampings

    F exp(−πR l/(2n))

at the six offsets l. At the larger count
increase only b₀ by 10⁻¹⁸. Use λ=.5 and
delivery code 0. Predict j=0 and 1 with
m=n/192 respectively. Predict both launches
select i=0 under 537 and their delivered
pairs agree exactly. Predict the reader
returns the larger count for both. Try
also to establish failure under arbitrarily
small delivery errors. Under the new rule
predict i=1 and 2, respectively, with both
counts recovered.

## Lower window edge

Look for the least even n in [10⁷,11·10⁶]
with

    l=round(.12n/(πR)),    |l−.12n/(πR)| < .1/√n.

Also require that at h=n/2−l, j=0, m=61500,
pure center dampings with b₀ replaced by
F exp(.06) give floor(A₀) even and
dist(A₀, integers)>.10. Predict a hit. Use
these six measurements, λ=.5 and delivery
code 3. Predict the new rule selects i=0,
x after delivery falls below −.12 and the
reader still succeeds.

In controls.csv give five rows. In increasing
order of n for the first two pure examples,
use rule 0 for the original then 1 for the
new selector. End with the window edge under
rule 1. Use

    n,h,j,m,rule,i,mode,L,after,b,far,decoded_j,count,index

as in tests.csv. Keep any failed predictions
and mark an unavailable control as open.

## Checks before scoring

Use the unrounded numbers for all decisions
except the specified delivery operation.
For display only, round delivered heights
down at 10⁻³⁰. Use exact arithmetic to
handle any equality (including a 16-place
decimal on the display grid). Verify
the margins, all reports and decisions
by two guarded standard Python methods.
Test the edge with a reader that does not
impose an open window. Replay every row
by default, with --details for additional
output. Label unresolved comparisons open.
