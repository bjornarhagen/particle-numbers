# 524 · A small label in place of a middle height

Keep the [519 measurement](../519-split/PLAN.md)
with [515's square-root rule](../515-stride/),
n≥10⁷ and continuous brightness error at
most n^(−3/2). The quarter-lap mark is
F=exp(−T/2), T=πR/2 and R=5/2. After the
first strictly low peak take the next peak
as b₀. Compute

    m=floor(20√[π/(1−b₀/F)]),    q=floor(m/3).

Take b₁ and b₂ after successive waits q+e₁
and m−q+e₂. The integer discrepancies satisfy
|e₁|+|e₂|≤1. Each measurement is a genuine
peak. The clock and gate assumptions of 519
continue to apply.

Transmit b₀,b₂ and **one label** computed
when b₁ arrives, before b₂ is available.
After that discard b₁. The stored endpoint
heights are unchanged and used as measured.
A label comes from a fixed alphabet, with
no other timing or memory channel. The
question is the number of whole bits for
a fixed-length label. This does not count
temporary computation, local counters or
the two heights.

## Predictions

* Three bits are sufficient and necessary
  to recover n and both e₁,e₂.
* Two bits are sufficient and necessary
  to recover just n.

Try to prove both upper bounds for the
full 519 model, and both lower bounds even
without sensor error. The exact minimum
alphabet sizes need not be settled.

## Form and read the label

Use xᵢ=−2 log(bᵢ/F) and choose one row.

| Goal | c | M |
| --- | --- | --- |
| Count and errors | 18/5 | 6 |
| Count only | 4 | 4 |

At b₁ compute A and keep just r.

    A=cq log((x₁−x₀)/x₀),     r=floor(A) mod M.

At b₂ compute

    B=cq log(q(x₂−x₀)/(m x₀)).

Pick z minimizing

    dist(r+.5−B−cz/3, Mℤ).

Use z=−2,−1,0,1,2 for M=6. Here z should
equal 2e₁−e₂, determining both errors. For
M=4 use just z=−1,0,1. This time z should
represent 2e₁−e₂ modulo 3. Since that is
−(e₁+e₂) modulo 3, either label yields
the actual total wait w=m+e₁+e₂. Recover
n by 519's two cuts using w.

Use 519's estimate

    L=m(x₁−x₀)/(x₂−x₀)−q,    |L−(2e₁−e₂)/3| < .0013.

Then A−B=cq log(1+L/q). Prove the winning
distance is below .506 and different target
codes are at least 1.2 apart. This should
include all possible label boundaries and
both integer floors, with no assumption
about the fractional part of B.

## Why the endpoint heights alone cannot decide

For each even p≥178, prescribe

    m=639p/2,      Nₛ=p(m+s),     s=−1,0,1,
    Kₛ=Nₛ/R,        d=πR/p,
    b₀=F(1−400π/(m+.5)²),
    u=−2 log(b₀/F),     b₂=b₀ exp(−d/2).

These heights give exactly m and
(m+s)π/d=Kₛ on all three launches. Try
to prove

    .004 < Kₛ u−π < .0052.

Adapt [520's interpolation box](../520-slip/PLAN.md#an-exact-collision)
with A=π and phase slope target zero.
Use two independent small corrections to
the phase at T+u and T+u+d, with box radius
8/Kₛ. Verify the first two lows, the gates,
the launch and peak bounds. Show a starting
ripple exists on each launch that gives these
**exact** endpoint maxima at returns
Nₛ/2+1 and Nₛ/2+1+m+s.

At each s=±1, either leg can carry the error.
At s=0 neither has an error. Thus at fixed
endpoints there are five possible full
answers and three count answers. The reader
can distinguish these only by the label.

## Checks before calculation

Use two independent standard Python routes
with rational or integer error bounds. Verify
the analytic constants, labels, reader cuts,
lower-bound examples and every row. Keep
missed forecasts and leave insufficient
precision open. Support extra output under
`--details`.

Use n=10⁷,10⁷+1,14930352,24157817,10¹⁰
in order. The third and fourth are Fibonacci.
Use no ripple. Take (e₁,e₂) in order
(0,0),(1,0),(−1,0),(0,1),(0,−1). At each
take four patterns of signs on b₀,b₁,b₂
in order (−,+,−),(+,−,+),(−,+,+),(+,−,−),
numbered from zero. Retain exact earlier
peaks. With k=n/R and J=floor(n/2)+2 set

    bᵢ=F exp[−π(jᵢ−n/2)/(2k)] ± .9/n^(3/2),

where jᵢ=J,J+q+e₁,J+m+e₁+e₂ respectively.
Use b₀ to set m first. Check admissibility
and the true index J. In tests.csv give

    n,e1,e2,case,m,b0,b1,b2,r6,z6,n6,r4,z4,n4

with r,z and the decoded count for each
rule. Predict 100 correct answers for each
goal. Use unrounded reports for decisions.
In both tables give heights rounded down
in units of 10⁻³⁰.

In controls.csv take p=178,180,1000,10000
then s=−1,0,1 in order. Give

    p,s,n,m,b0,b2,phase,patterns

where n=Nₛ, phase is Kₛu−π rounded down in
units of 10⁻¹² and patterns counts possible
error pairs with sum s. Predict all twelve
cases certified, with identical endpoint
reports across all s at each fixed p.
