# 522 · Many counting errors with three saved heights

Keep [519's square-root wait](../519-split/PLAN.md)
and its observation model. Let n≥10⁷ have
no ceiling. Keep R=5/2, k=n/R, T=πR/2,
F=exp(−T/2), smooth ripples as in 510 and
continuous sensor error at most n^(−3/2).
From launch use the .04, .10, .04 gates
of 515. After the first measured maximum
strictly below F, keep the next one b₀.

## Change where we sample

From b₀ compute the same total nominal wait
but save the middle reading much earlier.

    m=floor(20√[π/(1−b₀/F)]),    q=floor(√m).

Use nominal waits q and m−q to the next
two stored heights b₁,b₂. Allow independent
**net counting errors** e₁,e₂ on the two
parts. Actual waits in genuine returns are

    a=q+e₁,    b=m−q+e₂,   w=a+b.

A missed increment contributes +1, an extra
increment −1. Only the net discrepancy on
each part is bounded. We still need all
three saved maxima to be genuine, in order,
and no change in how b₀ is selected.
Use identical stored b₀ at detector and
reader. No clock reading or return tally
is provided.

Predict recovery of n,e₁,e₂ whenever

    |eᵢ|≤.362√m.                                               (1)

This should cover **72 in either direction
on each part** even at ten million turns.
To read, put xᵢ=−2 log(bᵢ/F). Round to
nearest integers in this order.

    U=(x₁−x₀)/(x₂−x₁),    a=round((m−q)U),
    b=round(a/U).

Subtract the nominal waits to get the net
errors. With w=a+b, use 519's count rule
from the two outer heights.

Also seek the sharp limiting constant in
place of .362. Predict that for

    c₀=(√3−1)/2

every fixed 0≤c<c₀ works at every sufficiently
large count for this choice of q. Predict
ambiguity at c=c₀ itself for arbitrarily
large counts, hence also for larger c.

## Why two rounds might work

Use 515's deficit bound to sharpen the
range of m when γ=1/2. Try

    19.98√k<m<28.32√k,     19.90√k<w<28.44√k.

The count proof should still have its .132
and .002 margins. With

    h = w (x₁−x₀)/(x₂−x₀) − a

use 519's interpolation to get |h|<2.45/√k.
Since U=(a+h)/(b−h), the two errors before
rounding, using the true a in the second,
are

    (m−q)U−a = [−a e₂ + (m+e₁)h]/(b−h),
    a/U−b    = −w h/(a+h).

Predict absolute values <.499 and <.47
respectively under (1). At large counts
the first is bounded by c(1+c)+o(1) and
the second tends uniformly to zero.

## Try to defeat any reader at the limit

For every integer t≥100 set

    u=floor(√3 t−.5),   A=2t+u,
    q=t+u+1,            m=A(2t+1)+1.

Check q=floor√m and t≤c₀√m. Choose N
the nearest multiple of 2(A+1) to
(m+.5)²/160, breaking ties upward. Put
n=NA/(A+1), k=n/R and K=N/R. Compare

| Count | Added angle | Actual waits |
| --- | --- | --- |
| n | 2π sin θ/(A+1) | A, 2At |
| N | none | A+1, 2(A+1)t |

Use angular zero at the camera. The net
errors are (t−1,−t) and (t,t). Both counts
are even. For i=0,1,2 respectively use

    lᵢ=0,A+1,(A+1)(2t+1),
    yᵢ=π(2+lᵢ)/K,      bᵢ=F exp(−yᵢ/2).

Verify that these reports produce (m,q)
as above, and that the first strict low
under either launch precedes b₀. The larger
count has exact center times T+yᵢ. For
the smaller count the sine compensates
the two returns before b₀. Bound the shift
in each center by

    βᵢ=π yᵢ²/[(A+1)R²(k−.25)].

Use 510's peak bounds to verify that these
identical reports fit both sensor budgets.

## Checks

In tests.csv use the same n, profile cases,
starting indices and sign triples in the
same order as [519](../519-split/PLAN.md#constructed-reports).
For each n, case and then pattern, compute
b₀ by 519, and m, q as above. Write
H=floor(.362√m). Test errors, in order,

    (H,H), (H,−H), (−H,H), (−H,−H), (0,0).

For the two actual waits use 519's report
formula at returns j+a and j+w. Verify
admissibility and decode all 400 rows.
Write

    n,case,pattern,m,q,e1,e2,b0,b1,b2,first,second,d1,d2,answer

Give first and second as the signed errors
before rounding above, rounded down in
units of 10⁻⁹. Give d1,d2 as the inferred
net errors. Use unrounded data in decisions.
Give all heights in both tables rounded
down in units of 10⁻⁴⁰.

In controls.csv use t=74,100,1000,10000,
100000 in order. The first is an extra
stretch prediction outside the general
construction range. Predict success there
too, but check that the wait really equals
the target m. Keep any miss. Give

    t,n,N,m,q,actual,b0,b1,b2,ratio,cost,shared

Write actual for the nominal wait selected
from b₀ and ratio for t/√m rounded down
in units of 10⁻⁹. Give cost as

    N^(3/2) (2/k²+β₂/2)

rounded up in units of 10⁻⁹. Predict <.015
and shared=1 on each row. Give a shared
flag only for a verified construction
including actual=m.

Use standard Python with guarded calculations.
Check the scalar bounds and verify the peak
enclosures independently. Replay all rows by
default with extra reporting under --details.
Keep missed predictions and mark insufficient
precision as open.
