# 526 · Is a 73rd net error enough to hide a count?

Keep [522's early third measurement](../522-many/PLAN.md).
At every n≥10⁷ that reader corrects at least
72 net errors of either sign separately on
each part. Test the smallest possible change
in a fixed integer guarantee. Can two counts
produce the same three stored heights if
the limit on **each** net error becomes 73?

## Prediction

Take R=5/2, T=πR/2, F=exp(−T/2) and the
same smooth launches as 510. Use its gates
and raw brightness error at most the actual
count to power −3/2. No errors occur in
selecting the second low b₀. For the two
nominal waits compute m=floor(20√[π/(1−b₀/F)])
and q=floor√m. As in 522, allow missed and
extra increments subject to the net limits
on each part. All three saved maxima must
measure genuine returns in order.

Predict that at m=40068, q=200 the following
pair can be indistinguishable.

| Count | First actual wait | Second actual wait | Net errors |
| ---: | ---: | ---: | --- |
| n=10000150 | 272 | 39795 | +72, −73 |
| N=10036838 | 273 | 39941 | +73, +73 |

Let w=40067, W=40214, k=n/R and K=N/R.
Use a camera at angular zero. Give the
higher count no phase ripple. At the lower
count use ψ(θ)=α sin θ where

    α=π[2(1−n/N)−d].

Try d=.001045 as the primary prediction.
Also try to prove ambiguity over the entire
interval .001000≤d≤.001090.

## Three common reports

Start each launch at its return two after
half its count. For i=0,1,2 use the
respective offsets

    u=0,272,w,           U=0,273,W.

Define ideal center displacements

    yᵢ=[π(2+u)−α]/k,   Yᵢ=π(2+U)/K.

Use bᵢ=F exp[−(yᵢ+Yᵢ)/4] for the common
reported heights. We predict b₀ gives the
required integer floors. The counts were
chosen so 147n−36688w=146. Check

    k(yᵢ−Yᵢ)/π = d+u−Un/N.

The displacement of the middle peak relative
to the other two should have the opposite sign.
We need a small mismatch in all three.

Let Aᵢ=F exp(−yᵢ/2), Bᵢ=F exp(−Yᵢ/2).
At the lower count bound the difference
between true center time and T+yᵢ by

    βᵢ=α yᵢ²/[2R²(k−.25)].

At the higher count center times are exact.
Use 510's peak estimate to bound the errors
in Aᵢ,Bᵢ relative to true peaks by

    aᵢ=2/k²+βᵢ/2,      cᵢ=2/K².

Verify admissibility, marker selection and
continuous realization. With ε(j)=j^(−3/2),
bound the required fractions of the budgets by

    Cᵢ=max((|bᵢ−Aᵢ|+aᵢ)/ε(n), (|bᵢ−Bᵢ|+cᵢ)/ε(N)).

Predict Cᵢ<.95 at the primary value and
Cᵢ<.98 throughout the interval. Seek a
uniform analytic bound independent of the
sampled rows.

## Failure controls

Keep the counts and return indices fixed.
Try d=0,.000900,.001200,.002090. In cases
where the suggested b₀ changes the nominal
wait, continue comparing those same physical
returns. These controls test the proposed
height matching at those indices. They do
not exclude other choices.

Use as a lower bound on the required
common error multiplier

    Gᵢ=(|Aᵢ−Bᵢ|−aᵢ−cᵢ)/(ε(n)+ε(N)).

Predict max Gᵢ>1 on all four controls.
The second peak should obstruct matching
for d below the target interval. The first
should obstruct it for d above the interval.

## Verification

Use standard Python with guarded comparisons.
Check the independent implementation against
the actual peak bounds by bracketing phase
centers. Use unrounded reports for decisions,
retain failed forecasts and mark inadequate
precision as open. Replay all rows by default
with extra reporting under --details.

In tests.csv give one row for each
d=.001000,.001045,.001090 in that order.
Write

    d,m,q,b0,b1,b2,cost0,cost1,cost2,shared

Give d in millionths. Round the three heights
down in units of 10⁻³⁰ and Cᵢ up in units
of 10⁻⁹. Set shared to 1 only if both floors
and all error checks succeed.

In controls.csv follow the stated order with

    d,m,q,lower0,lower1,lower2,blocked

Use the same units for d and compute the
two floors from the proposed b₀. Give Gᵢ
rounded down in units of 10⁻⁹ and flag
blocked if any Gᵢ>1.
