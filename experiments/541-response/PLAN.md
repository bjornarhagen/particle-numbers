# 541 · Does the high perturbation change the slow response?

Test the averaging step of [540](../540-tail/)
on its pure carrier at ξ=0. This is a
numerical check of the exact first variation
for finite n. Keep the physical clock.

## Equations

Use U=exp(t/4)u and R=5/2. At zero tuning
the solution has only mode n with real
coefficient Y. For l=−2,0,2, changing αₗ
in 540 gives exactly two modes l and 2n−l
in the first variation. Call their real
coefficients A,B. Put

    a=exp(−t/2),    Ωⱼ²=j²/R²−17/16,
    λ²=17/16−l²/R²,      ω=l/R.

Use positive λ and solve from time zero

    Y″+Ωₙ²Y=−aY³,
    A″−λ²A=−aY²(2A+B),
    B″+Ω₂ₙ₋ₗ²B=−aY²(2B+A).

Take Y=A=1 and Y′=A′=−1 initially.
For the true variation take B=−1, B′=1.
For a negative control omit the high
component at launch, B=B′=0. Still allow
the equation to generate B. This control
changes the direction being varied.

Compare at the **same finite time** T
with the scalar solution

    w″−λ²w=−a w+ρ a cos(ωt),   w(0)=1, w′(0)=−1.

For any f compare

    response(f)=exp(−λT)(f′(T)+λ f(T)).

Predict ρ=1/4 for the full perturbation
and ρ=0 for the changed launch. Explain
the averaging mechanism and relate this
test to 540's order of limits.

## Tests and controls

Use T=2,6 then l=−2,0,2 then the even
counts n=64,256,1024,4096. Use full
initial data in tests.csv, changed data
in controls.csv, 24 rows each in that
order with columns

    T,l,n,finite,scalar,other,error

Give the finite carrier response for A,
the predicted scalar response for w,
the scalar response using the other ρ,
and the absolute difference between the
first two. Round each separately to
nearest in units of 10⁻⁶. Use unrounded
quantities for all predictions.

At both times for every l, predict the
finite response at n=4096 is within .001
of the scalar with the prescribed ρ and
over .01 away from the alternative.
Predict the maximum error over both times
and all three l at n=4096 is less than
one eighth the corresponding maximum at
n=64, separately for each table. Give
the observed changes with n. Do not
assume monotone convergence in every row.

## Verification

Use standard Python and two numerical routes.
Try a rotating-frame fourth-order Runge–Kutta
method and an independent two-node Gauss
method treating the low mode directly.
For both resolve each π in carrier phase
with at least 24 steps, then at least twice
as many, reaching each T exactly. Seek
agreement between resolutions within
2·10⁻⁷ on each response and between finer
methods in all printed columns. Check the
scalar values independently, for example
by numerical integration and the shifted
exponential series as in 540. Replay all
rows by default with --details for extra
output. Keep missed forecasts and mark
unresolved comparisons open. No rigorous
error certification or direct late-time
test of tuned waves is planned.
