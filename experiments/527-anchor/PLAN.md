# 527 · What if we start counting one peak off?

Keep [515's smooth wave and detector](../515-stride/PLAN.md)
with n≥10⁷, R=5/2, k=n/R, T=πR/2, F=exp(−T/2)
and continuous brightness error up to n^(−3/2).
Use the same .04, .10, .04 gates. Write ℓ for
the first reported peak strictly below F,
counting returns from launch. This notation
is for analysis. The detector has no pre-marker
counter.

## Protocol and predictions

Suppose the intended second low return is
selected with an error s in {−1,0,1}, always
a genuine peak. Advance one further return
before storing b. Equivalently aim for the
third low with the same error. Thus

    j=ℓ+2+s

is the index of b. At this point compute

    m=floor(30√[π/(1−b/F)]).

Keep b′ exactly m returns later. There is
no further counting error. Use only b,b′,
with identical stored b at detector and reader
and the known settings. No timestamps or
indices reach the reader. Predict universal
recovery of n **and j** by setting

    x=−2 log(b/F),   x′=−2 log(b′/F),
    r=mπ/(x′−x),

and using [515's two cuts](../515-stride/PLAN.md#prediction)
followed by rounding n/2+kx/π to get j.
Use exact operations on the stored reports.

Predict the two heights also identify s
for odd n, but cannot always do so for
even n. Try a one-bit diagnostic. Let h
be the reported height at ℓ. Temporarily
retain it until b is measured, then keep
just the bit

    B = 1 if 6 log(F/h) < log(F/b), else 0.

Predict that this bit added to b,b′ suffices
for s in all cases. Equality gives zero.

## Why the offset matters

Write J=floor(n/2). Use [515's log bound](../515-stride/README.md#find-the-second-low-return)
for each required peak through time four,
with tolerance 3.78/(k√k). Check

    ℓ=J+1 for odd n,    ℓ=J or J+1 for even n,
    3.139 < k(tⱼ−T) < 12.569,
    1.568 < k(1−b/F) < 6.286,
    21.1√k < m < 42.5√k,

where tⱼ is the phase center. Verify that
all required swings finish by time four
and that the .132 spacing and .002 phase
margins of 515 hold. Use |Δ(T)|≤T/4 to
justify rounding the absolute index.

For even n, after recovering j use the
constraints j−ℓ∈{1,2,3}. If only one ℓ
is possible, take it. Otherwise j must be
J+2 or J+3. Predict B=1 identifies ℓ=J
and B=0 identifies ℓ=J+1 in these cases.
Also try identifying ℓ without the bit
if the recovered signed phase

    Z=π(j−n/2)−kx

exceeds .004 in magnitude. Predict ℓ=J
for Z<−.004 and ℓ=J+1 for Z>.004. When
the index and phase tests leave two choices,
mark the result unresolved without the bit.

## Test reports

Take n=10⁷,10⁷+1,102334155,1134903170.
Use the five [profiles of 515](../515-stride/PLAN.md#test-reports)
in order, s=−1,0,1 in order and finally
σ=−1,1 in order. Use ℓ=J+1 except at even n
and case 4, where ℓ=J. Use true peaks before
ℓ and verify the choice. For i=ℓ,j,j+m set

    z=π(i−n/2)/k,    y=z−Δ(T+z)/k,
    report = F exp(−y/2) + sign·.9/n^(3/2),

with signs σ,−σ,σ respectively. Compute m
from the first saved b before constructing
the last peak.

In tests.csv use 120 rows in that nested
order, with

    n,case,s,sign,first,j,m,h,b,later,bit,count,index,plain,decoded

Give first=ℓ. Mark the inferred selection
error without the bit as plain=9 when
unresolved. Predict all other answers correct
and at least one unresolved row. Use decoded
for the result with the bit.

## Ambiguous histories and a failed early start

Take p=1,2,10,100, n=10⁷p² and no ripple.
Use j=J+2 and J+3 in order. Compare the
following two histories at each j.

* Use h=F(1−π/k⁴) at J as the first low.
* Keep the true peak at J and use
  h=F exp(−π/(2k)) at J+1 as the first low.

Before the first low the reported maxima
are the true peaks. In both histories set

    b=F exp[−π(j−J)/(2k)],
    b′=F exp[−π(j+m−J)/(2k)].

Predict both histories are feasible. They
share exactly the same b,b′ for different s.
Also check what happens if we try 515's
original m directly on the first low in
the first history. It asks for 20k² returns
by identity. Use [489's pure envelope](../489-order/PLAN.md#the-landmarks-of-a-pure-wave)
to show the .10 gate is permanently out of
reach before then.

In controls.csv give 16 rows with

    n,j,first,s,h,b,later,m,bit,count,index,plain,decoded

Use the stated order, with the two histories
innermost. Predict plain=9 in every control.

## Verification

Use standard Python and independent guarded
checks including the true peak bounds and
all comparisons. In both tables display
heights rounded down in units of 10⁻⁵⁵.
Use the original values for decisions.
Replay all rows by default with extra
output under --details. Retain missed
forecasts and mark insufficient precision
as open.
