# 521 · Which third peaks can hide a counting mistake?

Keep [519's measurement](../519-split/PLAN.md)
at γ=1/2 from [515](../515-stride/). The
camera at the quarter lap starts with the
second low peak b₀. Use n≥10⁷, k=n/R,
R=5/2, F=exp(−5π/8), continuous errors
≤n^(−3/2) and the identical stored b₀ in

    m=floor(20√[π/(1−b₀/F)]).

For fixed 0<α<1 choose q=floor(αm).
Store two more genuine peaks b₁,b₂ after
actual waits q+e₁ and m−q+e₂, both positive.
The allowed pairs form any known nonempty
subset E of the 25 integer pairs with
|e₁|,|e₂|≤2. Here +1 adds a return after
a missed increment, −1 removes one after a
duplicate. Only b₀,b₁,b₂ reach the reader.

## Sharp criterion to test

Predict recovery of **all sufficiently large
counts and both errors if and only if** the
numbers

    s(e) = e₁−α(e₁+e₂)

are distinct on E. In particular predict

* For |e₁|+|e₂|≤1, the only bad split is 1/2.
* For |e₁|,|e₂|≤1 simultaneously, 1/3 can
  hide a turn-count change, but 1/4 works.
* For |e₁|+|e₂|≤2, the bad splits are the
  reduced fractions with denominator 2,3,4.
  Try 1/5 for a positive example.
* For the full square a split in lowest
  terms a/b fails exactly when a≤4 and
  b−a≤4. Irrational splits always work
  eventually.

For the positive result use [519's L](../519-split/PLAN.md#prediction)
and predict |L−s(e)|<3.3/√k, including the
effect of rounding q and the signed changes
in both waits. Choose the nearest allowed s.
Recover n by [515's cuts](../515-stride/PLAN.md#prediction)
using total wait m+e₁+e₂. Check the actual
spacing, phase estimates, gates and time
limit. Give an explicit floor in terms of
the minimum nonzero separation. For the
fractions below predict recovery already
at n≥10⁷ whenever the values are distinct.

## Identical triples on different counts

If two distinct pairs share s, the split
must be rational a/b. Use any m divisible
by 320b, m≥80000, and put

    q=αm,     k₀=m²/400,     g=e₁+e₂,
    n=m(m+g)/160,           k=n/R.

Take the pure launch at each of the two
counts. They are even, so try the second
low at n/2+2. Give both launches the reports

    b₀=F(1−π/k₀),
    b₁=F exp[−π(2+q+s)/(2k₀)],
    b₂=F exp[−π(2+m)/(2k₀)].

The first report sets the counter by exact
identity. Verify all costs against n^(−3/2)
using the true peak bounds and continuity.
This would show a failure of all readers
using those three heights.

As a separate control replace q by 1. Try
no counting mistake against a missed increment
in the long wait. Use the same construction
with s=0 in b₁ and m divisible by 320.
This does not have fixed α.

## Checks before calculation

Use all reduced a/b with b=2,…,10 then
a=1,…,b−1 in increasing order. In tests.csv
use fields

    a,b,set,size,distinct,gap,recover

Number the four sets from 1 in the listed
order. Give the number of allowed patterns
and distinct s values. Give the smallest
difference over distinct patterns times b,
including zero for ties. Report recover=1
for a verified guarantee at the stated floor,
zero otherwise.

In controls.csv write one row per colliding
pair from the full square, ordered by a/b as
above then lexicographically by the two
patterns, smaller pattern first. Take m=81920b.
Append the q=1 control with a=0,b=1,m=81920.
Use fields

    a,b,u,v,r,t,m,n0,n1,b0,b1,b2,cost0,cost1

Here (u,v),(r,t) are the two error patterns.
Round the heights down in units of 10⁻³⁰.
At each count give the maximum of

    n^(3/2) [ |bᵢ−Aᵢ| + 2Aᵢ/k² ]

over i=0,1,2, rounded up in units of 10⁻⁹.
Aᵢ is the true center damping exp(−tᵢ/2).
Predict each cost below one. Use exact
counter identities and unrounded reports.

Use standard Python and rigorous arithmetic
for the decisions. Check all rows and the
analytic constants two ways. Support default
replay and additional output with `--details`.
Retain all misses and label open comparisons.
