# 621 · Is the blind instrument unique?

Fix a stationary pair from
[619](../619-movie/) with nonzero
ωj and nonconstant G>0. Keep the
carrier launches unchanged in every
trial. Vary the smooth real receiver's
initial position B and velocity D.
Write U=C² and S=B².

## Predictions

* At rest the only positive blind
  profile is G. A nonconstant change
  in S from G² should be visible
  in the seventh time derivative
  of U. A nonzero constant offset
  should be invisible through eight
  but visible at nine. Test this
  using the spatial extrema of G.
* Allow zeros and changes of sign
  at rest. Expect exactly B=0 and
  B=±G to stay blind. For uniform
  matched G predict all and only
  constant B. Address ωj=0 separately.
* With B>0 allow any D. Expect
  only B=G,D=0 to stay blind in
  the nonconstant case. Try to prove
  order ten suffices by computing
  the first varying coefficient of
  f−f_old, f=1−2U−16|v|². Do not
  infer a global need for order ten
  from a cancellation at one point.

## Exact tests

Use local spatial data satisfying
the stationary ordinary equations.
At x=0 let v=1/2, v_x=q+i b,
v_t=±iωv, G=1/2 and G′=m.
Take m=−1/2,1/2 then b=−1,1 and
ω=2. Impose S=G²+δ+αx and
2BD=d+βx locally, B>0. For
each pair m,b test these six cases.

| Case | B(0) | α | d | β | q | Predicted first order |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 0 | 0 | 0 | 7 |
| 2 | 1 | 0 | 0 | 1 | 0 | 8 |
| 3 | 1 | 0 | 0 | 0 | 0 | 9 |
| 4 | 1/4 | 0 | 0 | 0 | 0 | 9 |
| 5 | 1 | 0 | 1 | 0 | 0 | 9 |
| 6 | 1 | 0 | 1 | 0 | −17m/108 | 10 |

Case 6 attempts to cancel f₂′
at x=0. Expect for n=order−7

    ΔU_(n+7) = −128 S ωj ∂x(f−f_old)_n

where Δ denotes plus minus minus
and subscripts count ordinary time
derivatives. In tests.csv write
24 rows with integer columns

    twice_m b case first numerator denominator

giving the first nonzero derivative
difference as a reduced fraction
(0/1 and first=0 for no difference
through ten).

In controls.csv write 16 rows with
the same schema. Take the same m,b
and case 1, then vary as follows.
1 replaces B with G, 2 takes B=0,
3 replaces b with zero, 4 replaces
ω with zero. All are at rest.
Keep the original b as row label.
Expect no difference through ten.

Use standard Python rational
arithmetic and independent checks.
These are local algebraic tests.
They need not be periodic or on
619's global branch. Theorems
on the ring require separate
proofs. Report all misses.
