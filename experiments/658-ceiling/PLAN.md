# 658 · How fast can the law change before all history is useless?

The project suggested an exact
odds ceiling after [653](../653-switching/).
Test the strongest possible history,
then ask how often the evidence is
strong enough to improve decisions.
Use [650](../650-evidence/) A and B
only, with fresh independent draws
given the law, initially equally
likely. After each draw flip the
hidden law independently with known
probability H in [0,1/2].

## Evidence and decisions

Use every past d exactly (code 0),
or only its parity (code 1). Use
the entire current d in either case.
Exclude knowledge of change times,
past labels and any extra cue about
the law. Measure accuracy in excess
of 7/12, the best memoryless score.
With prior odds z of A against B,
the maximum next prior is

    F(z) = [H+(1−H)Lz]/[1−H+HLz].

The largest likelihood ratio L is
17/8 from |d|=2 or 3/2 from even d.
The next largest K is 19/16 or 2/3.
Use F_K for the same formula with K.

Predict strict gain from n past
observations iff Fⁿ(1)>2. Verify
that one comparison helps only
below H=1/27 for full evidence
and never for parity alone. Try
to disprove the predicted complete
cutoffs H=3/13 and H=1/6 respectively,
including equality and arbitrarily
long histories. State what a wave
can observe for these bounds to apply.

## How rare is enough evidence?

Where gain is possible, let n be
the first strictly successful length.
Let aⱼ,bⱼ be probabilities of a run
of j strongest observations just
before the fresh query, conditional
on the current law A,B respectively.
Routing to policy A exactly on this
event earns gain (aⱼ−2bⱼ)/8. Compute
that gain at n and n+1. These are
achievable by ignoring all earlier
observations.

For H>0 use U=F^128((1−H)/H)
as a rational invariant upper bound.
Find the least r≥0 with
Fʳ(F_K(U))>2. Then any history
earning a gain should end in at
least r consecutive strongest
observations. Check r≤n and bound
the optimal gain by

    aᵣ (1−2/U)/8.

At H=0 use r=0 and upper bound 1/8.
Also check the optimal total gain
by direct all-history calculation
at length eight. Compare it with
the applicable bounds. Investigate
the asymptotic rate at which gain
vanishes approaching the cutoff.

## Tables and verification

In tests.csv take codes 0,1 then
each H in this order

    0,1/50,1/27,1/10,1/6,1/5,23/100,3/13,1/4,1/2.

In controls.csv take codes 0,1 then
H equal to the appropriate complete
cutoff minus 10^(−p) in order
p=2,4,8,12,16. Keep all rows, 20
and 10 respectively, with columns

    code num den n r run next upper eight

Use reduced fractions H=num/den.
When strict gain is impossible set
n,r and all gains to zero. Store
run and next at n,n+1, upper for
the uniform bound and eight for the
optimal length-eight gain. Scale by
10^80, rounding gains down except
upper up. Keep exact integer or
rational arithmetic and check all
cells independently. Report any
failed predictions or required
adjustments.
