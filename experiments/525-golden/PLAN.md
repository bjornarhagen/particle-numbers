# 525 · How well does a fixed golden split tolerate mistakes?

Use [519's three heights](../519-split/),
γ=1/2, n≥10⁷, k=n/R, R=5/2 and continuous
error n^(−3/2). Keep the second low b₀ and
compute m exactly as in 519. Fix

    α=(3−√5)/2,   q=floor(αm),    M=m^(1/3).

Keep b₁ after q+e₁ genuine returns, b₂
after a further m−q+e₂. Only these heights
reach the reader. Both net errors are integers
bounded separately by K. Earlier counts,
the marker and the camera follow 519.

## Predictions

The exponent 1/3 should be sharp. As a
stretch goal seek the sharp constant

    µ=α(1−α),    ρ=√5 µ/2,    c*=3µ/(2 ρ^(1/3)).

* For every fixed 0≤c<c*, expect recovery
  of the count and both errors from all
  sufficiently large counts when K=cM.
* Try the finite guarantee K≤c*M−3−240/M.
  Predict this allows at least eight in
  either direction on each leg from n≥10⁷.
* At c=c* itself predict indistinguishable
  triples at arbitrarily large distinct
  counts with **zero measurement error**,
  using Fibonacci approximations to α.
* For every other fixed irrational fraction
  expect an upper bound of order M infinitely
  often. Try 3M as a sufficient allowance for
  ambiguity. No optimality claim among fixed
  fractions or adaptive choices.

The Fibonacci sequence enters because of
the chosen split. It is not supplied by the
wave or read from the starting count.

## Reader and separation

Let xⱼ=−2 log(bⱼ/F), f=(x₁−x₀)/(x₂−x₀).
For each integer pair within bounds use
a=q+e₁, w=m+e₁+e₂. Keep the pair when
|wf−a|<71/m. Use [515's cuts](../515-stride/PLAN.md#prediction)
on the outer heights with the recovered w.
Verify the bounds from [522](../522-many/PLAN.md)
for these errors. Two surviving pairs would
have determinant |a′w−aw′|<150.

If w′>w put h=w′−w, u=a′−a, v=h−u,
δ=u−αh. The determinant with sign is

    mδ+h(αm−q)+u e₂−v e₁.

Try proving |δ|<.38 and u,v positive. Since
both patterns obey the bound, use the
midpoint of their error vectors to see that

    |u e₂−v e₁| ≤ Kh−uv.

The conjugate root of the golden quadratic
gives |δ|≥1/(√5 h+|δ|). Combine these
estimates and try h>.65M for the finite
case. Seek a necessary condition near

    K ≥ m/(√5 h²)+µh−O(1).

Minimizing the first two terms over positive
real h gives c*M. Treat h=0 separately.

## A matching family

Take h=Fⱼ, u=Fⱼ₋₂, v=h−u for indices with
u<αh, where F₁=F₂=1. Put d₀=floor(ρh²).
For d=d₀,d₀+h try m=dh+v. Choose the
larger fractional part of αm, breaking
ties toward d₀. Try actual waits

    d(u,v),    (d+1)(u,v).

The choices of d move the fractional part
by about 1/√5. Expect worst error q−du,
with the floor of αm saving enough to make
it strictly below c*M. Use the analytic
construction in [523](../523-ceiling/PLAN.md)
with t=√m. Check its extension to nonsquare
m, including all integer requirements.
For a general irrational split replace u/h
by arbitrarily good approximations within
1/h² and try m=h³.

## Checks before calculation

Use two independent rational or integer
checks for the bounds and all rows. Keep
any misses and unresolved cases. Replay
by default and give extra output under
`--details`.

In tests.csv take m=39600,40000,10⁵,10⁶,10⁹
in that order. Write

    m,q,K,minimum

Give q as above, K=floor(c*M−3−240/M) and
the minimum absolute determinant over distinct
allowed patterns. Predict each minimum above
150. Check by enumerating differences and
extremal base errors or by ordered ratios.

In controls.csv take the first six successive
eligible Fibonacci indices with h≥1000.
Write

    j,h,u,d,m,q,change,n0,n1,frac,ratio

Use the selected d and actual maximum
absolute change across both patterns, and
the two starting counts from 523. Give the
fractional part of αm rounded down and
change/M rounded up, both in units of
10⁻¹². Predict each fractional part above
.39, the change below c*M and the two
distinct counts supporting an exact common
triple. Use unrounded quantities throughout.
