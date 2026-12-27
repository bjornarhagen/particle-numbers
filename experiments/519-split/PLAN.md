# 519 · Can a third peak correct a counting error?

Use [515's square-root rule](../515-stride/PLAN.md)
at γ=1/2. Keep the same smooth launch,
R=5/2, k=n/R, n≥10⁷ with no ceiling, quarter
lap T=πR/2, marker F=exp(−T/2), and continuous
brightness error at most n^(−3/2). Observe
continuously under a strictly increasing
continuous clock. Use 515's .04 and .10
gates until the first maximum strictly below
the marker. Keep the **next** maximum b₀,
the second low.

## Prediction

Retain one more peak than 515. With
the same total nominal wait

    m=floor(20√[π/(1−b₀/F)]),

keep b₁ after q=floor(m/3) returns and
b₂ after a further m−q. Allow a counting
error of one in **either direction** on
at most one part. The actual waits are

    a=q+e₁,    w−a=m−q+e₂,    w=m+e₁+e₂,

where |e₁|+|e₂|≤1 for integers e₁,e₂.
A missed increment gives +1 and a duplicated
increment gives −1. The three saved values
must be measured maxima from genuine swings.
No counting error occurs before b₀. This
does not cover arbitrary replacement of
a height or corruption during storage.

Predict that b₀,b₁,b₂ suffice to recover
the original count, the direction of the
error and the affected part. The individual
missed or duplicated swing within a part
need not be identified. Use only these
heights and the fixed settings. Recompute
m and q from the very same b₀. Put

    xᵢ=−2 log(bᵢ/F),
    L=m(x₁−x₀)/(x₂−x₀)−q.

Predict

    |L−(2e₁−e₂)/3| < .0013.                                  (1)

Round 3L to the nearest integer. The five
possible values −2,−1,0,1,2 identify the
two errors uniquely. Set

    r=π w/(x₂−x₀).

Use [515's two cuts](../515-stride/PLAN.md#prediction)
with x=x₀ and this r. Also examine a literal
half split q=floor(m/2). If we know only
missed increments are possible, predict
rounding 2L identifies the affected part
or no error. Try to break this method when
the error direction is unknown.

## Route to a guarantee

Use 515's bounds (3) and (4) with δ=1/√k.
Changing the wait by one should preserve

    19.79√k < w < 40.51√k,

the time limit four and the margins .132
and .002 in (5) of that study. Write tᵢ for
the centers of the retained peaks and
τ=t₂−t₀. The phase at t₁ lies the fraction
a/w between the two other phases. Estimate

    |t₁−t₀−(a/w)τ| ≤ τ²/[32(k−.25)]

by linear interpolation using the phase
curvature bound. Combine this with (3) of
515 to bound |L−(ma/w−q)| and check (1),
including the effect of both floors.
If ignoring the error, use r with m in
place of w. Predict the list will then
exclude the true count in every nonzero case.

## Constructed reports

Use n=10⁷,10⁷+1,102334155,1134903170 in
order. The last two are Fibonacci counts.
For each n take cases 0 through 4 from
[515](../515-stride/PLAN.md#test-reports)
in order with the same j for b₀. Use

    (e₁,e₂) = (0,0), (1,0), (−1,0), (0,1), (0,−1)

and then sign triples

    (−,+,−), (+,−,+), (−,+,+), (+,−,−).

For i=j,j+a,j+w respectively put

    z=π(i−n/2)/k,   y=z−Δ(T+z)/k,
    report = F exp(−y/2) + sign·.9/n^(3/2).

Recompute m from the first report before
constructing the other two. Verify the
reports against the true peak bounds and
the choice of j. In tests.csv give the
400 rows in the stated nesting, with

    n,case,e1,e2,pattern,j,m,b0,b1,b2,L,code,answer,uncorrected

Number patterns starting at zero. Give L
rounded down in units of 10⁻⁹, code the
nearest integer to 3L, and uncorrected the
absolute error of Rr using the nominal wait,
rounded down to an integer. Give all heights
in both tables rounded down in units of
10⁻³⁰. Use unrounded numbers for decisions.

## Equal ratios at a half split

Take the unperturbed wave at n=10⁷p⁴,
p=1,2,3,10. As in 515 put j=n/2+2 and

    b₀=F(1−π/k),    m=40000p²,    q=m/2.

For σ=−1,1 try both (e₁,e₂)=(σ,0),(0,−σ)
in order. Take

    x₀=−2 log(b₀/F),    x₂=π(w+2)/k,
    x₁=x₀+(.5+σ/(2m))(x₂−x₀),
    bᵢ=F exp(−xᵢ/2) for i=1,2.

The two cases at fixed σ have the same L
exactly. This control compares the ratio
alone. It does not require common triples.
Predict admissibility and recovery when
the sign of the nonzero error is known.

In controls.csv give 16 rows in the stated
order with

    n,e1,e2,m,b0,b1,b2,twiceL,cost,answer

Use twiceL=2L by identity. For offsets
u=0,a,w at i=0,1,2 take Aᵢ=F exp(−π(2+u)/(2k)).
Report the maximum of

    n^(3/2) (|bᵢ−Aᵢ|+2Aᵢ/k²)

rounded up in units of 10⁻⁹. Predict each
below .025.

Use standard Python and independent replay
of all rows by default. Support --details
for additional reporting. Retain all missed
forecasts and mark any unresolved rounding.
