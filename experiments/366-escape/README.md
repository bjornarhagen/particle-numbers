# 366 · How long before the inward kick loses a turn?

**The first zero takes a time proportional to the
logarithm of the inverse kick size, up to a bounded
error.** This holds for the inward kick of
[359](../359-kicks/) at every fixed positive
damping. There is a leading coefficient, the
reciprocal of the one exponential growth rate
at the stationary dip.

Write ε for the kick size and τ for the first
time an arrow anywhere on the ring reaches zero.
For sufficiently small positive ε,

    τ = log(1/ε)/λ + O(1).

Here log is natural. The error stays bounded
as ε shrinks. We have no numerical bound on
it. At damping 1/2 the [coefficient 1/λ](rates.csv)
is between 2.02439 and 4.51062.

## What halving the kick tells us

Halve the kick many times. The **average** extra
wait per halving tends to log(2)/λ. Indeed after
n halvings the leading term grows by n log(2)/λ
and the difference of the two endpoint errors
stays bounded. Divide by n.

We cannot yet show that the extra wait from
one halving to the next converges. A bounded
error could still vary by a fixed amount.
The result concerns the first zero. It gives
no count of later zeros or exact settling time.

## Which part of the launch matters?

The starting wave Q has one turn and a single
dip in arrow length. A special displacement p
grows like exp(λt) in the linear equation.
Choose its sign to point outward at the shortest
arrow and its L² norm to be one.

For a perturbed starting shape Q+w and velocity v,
take two inner products with p. Each integrates
the pointwise dot product around the ring. The
initial size in the growing motion is

    α = (⟨v,p⟩ + (γ+λ)⟨w,p⟩)/(γ+2λ),

where γ is the damping. Allow changes in both
shape and velocity that together have size at
most a fixed multiple of ε in the [state norm](PLAN.md#predictions).
Require |α| to be at least a fixed positive
multiple of ε. All such sufficiently small
changes obey the same sign rule.

* **Positive α** keeps one turn forever without
  a zero.
* **Negative α** leads to the first zero at
  the time estimated above and eventually to
  a unit constant with no turns.

The directions can change as ε decreases. The
rule leaves motions with too little projection
onto the growing direction open.

## Why the error stays bounded

The other linear motions stay bounded. The
[nonlinear estimate](PLAN.md#follow-the-departure-from-the-dip)
tracks the wave until the growing part reaches
a small fixed size. At that checkpoint the
energy has already fallen below the critical
energy of [355](../355-dip/). The shortest
arrow is now longer than the critical length
for a positive change and shorter for a negative
change. The winding is still +1 in both cases.

For the negative sign the extra wait for a zero
must be bounded. Otherwise take a sequence of
ever smaller kicks with extra waits tending to
infinity. The [compactness argument](PLAN.md#why-the-extra-wait-is-bounded)
gives a limiting wave at the checkpoint, still
strictly on the side that must lose its turn.
At some finite later time it has winding zero
and all its arrows are long. By continuity the
nearby waves must have lost their turn by then
too.

There is also a common motion to compare with.
Reset the clock to zero at log(1/|α|)/λ. On
any fixed interval of this new clock the waves
approach [one of two limiting solutions](PLAN.md#two-limiting-motions-with-a-common-clock),
chosen by the sign. The error in state norm is
O(ε log(1/ε)). Even this agreement could miss
a first contact if the limiting wave just touches
zero and the nearby waves pass it by.

## The checks

The [rate table](rates.csv) tests 13 damping
values from 1/64 through 64. A positive scalar
function of the squared arrow length improves
the upper bound on the magnitude of the
negative eigenvalue from 1 to .491. This more
than doubles the lower bound on 1/λ at the
tested damping values from 8 upward.

The [checkpoint table](exits.csv) tests sizes
2⁻ᵐ of the growing motion for the kicks in 359.
At damping 1/2 the first passing exponent was
65 with ε≤2⁻¹⁴⁶. This checkpoint lies
65 log(2)/λ before the new clock reads zero.
It improves the sufficient size allowance in
359 while giving a checkpoint that depends on
the kick. The smallest exponent was 64 at
damping one. All predictions passed.

Run `python run.py 366` from the project root or
`python -B experiments/366-escape/check.py --details`
for the independent check. It uses quadratic
signs for the rate bounds and five inequalities
for every checkpoint. The tables test estimates
in the proof. They contain no simulated crossing
times.
