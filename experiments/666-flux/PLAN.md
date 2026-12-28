# 666 · What does each extra state buy?

The random bit proposed in [663](../663-coin/)
suggests replacing a run of evens
by a probabilistic count. Can
any other randomized parity rule
work at a higher switching rate?
The project asked for a sharp
cutoff and the cost of seeing
the rare event that makes it
possible. The following predictions
come from algebra before trials.

## Task

Use the hidden laws A,B, d=s−q,
initial equal mixture, symmetric
switch probability r∈[0,.5] and
long-run expected accuracy from
663. Always predict using the
old state and full d. Then update
one of k states using only the
old state, parity of d and fresh
independent randomness. Rules
are fixed across time. No clock,
shared seed or external record.
Start independently of the law.

Try a counter from zero to m=k−1.
Odd resets to zero. Even advances
one place with probability p up
to saturation, otherwise holds.
Predict with 663's high policy at
saturation and low everywhere else.
For stationary conditional top
probabilities a,b under A,B expect
signed gain (a−2b)/8 over 7/12.
At p=1 this counts ordinary
consecutive evens.

## Predictions

For k≥2 predict **some** positive
gain iff r is below the unique
root of f applied m times to
1 giving 2, where

    f(z) = ((9−3r)z+10r)/(15rz+4+2r).

Try to prove necessity by sorting
the A-to-B odds of states at
positive switching rates and
bounding the flow across every
cut. Check ties, endpoint cases,
periodic and reducible machines.
At zero switching only need
existence for k≥2 and the usual
one-state impossibility. For
sufficiency expect top odds tending
to this bound as p tends to zero
from above. The top probability
then vanishes as p to the m.
Expect the mean wait for a first
activation to grow as p to the
minus m. Check a practical time
window explicitly.

Expect cutoffs increasing from
1/27 at k=2 towards 1/6 with
gap asymptotic to

    (49/288) (3/8)^m.

At k=3,4 expect strict extension
over the deterministic bounds
in [662](../662-cutoff/). Seek
cases where ordinary counting
already suffices, and cases where
rare activation makes a gain
negligible. Do not assume optimal
gain for this counter.

## Exact tables

Write tests.csv with 450 rows
in nested order

    k = 2,3,4,5,6
    r = 0,1/50,3/100,1/10,3/25,1/8,7/50,3/20,4/25,1/6
    s = 0,1,2,3,4,5,6,8,12  with p=2^(-s)

Here s denotes a coin exponent
in the table only. Use columns

    k rn rd s an ad bn bd gn gd wn wd hit128

Store r,a,b, signed gain and mean
waiting time as reduced pairs.
Wait counts updates from zero
through first reaching the top.
Use equal initial laws and record
the probability of hitting it by
128 updates rounded down in units
of 10⁻²⁰. First possible use of
the high policy is a query later.

Write controls.csv with columns

    k random run

for k=2 through 10 and 16,24,32,
48,64. Give the predicted random
cutoff and the cutoff for p=1,
rounded down in units 10⁻⁴⁸.
Use zero where no positive gain
exists. No optimality claim for
the deterministic run beyond
the state counts covered in 662.

Use exact rational and integer
arithmetic with zero tolerance.
Independently check stationarity,
rewards, hitting times and both
sides of every threshold bracket.
Verify indexing including p=1,
one-step activation and the first
possible hit for larger k. Treat
any disagreement as a failure
and retain unfavorable results.
