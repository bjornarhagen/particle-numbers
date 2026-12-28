# 677 · How many answers can a visible zero hide?

[674](../674-closure/) suggests replacing the two side modes by
±k. It fails when k²t is a multiple of π. Before further trials
test the following repair. Use the same free equation as 674,
with no multiplier (equivalently B=1) and one fixed winding P.

## Proposed construction

For every t outside π times the integers and every band −K…K,
predict that **every integer** −K…K can appear at time t
starting at winding zero. A larger magnitude is impossible.
This is a reachability test. The target is chosen during
preparation. It is never provided to the reader.

For a nonzero target σk put a=|sin t|, h=|sin(k²t)|,
η=a/(400k) and set e=1/4 if h<a/(100k), zero otherwise.
Consider initial data whose free solution at time t is

    .5 + cos(kx) + e cos(x) + i σ η sin(kx).

Predict winding σk there with minimum radius at least η/4.
Expect radius at least η at launch. Before adding the sine
the backwards solution is even. For large h use the distance
to a rotated line. For small h use the imaginary part except
near cos(x)=0, where cos(kx) is close to an integer.
Compare with the broken rule e=0 in the latter case. For
target zero use the constant 1.

## Frozen trials and checks

In tests.csv, record integer columns

    p q target repair launch later

in this order. Use t=π p/q at 1/12,1/9,1/4,1/2,3/4,
50001/100000,11/12, and 0/0 to denote π(√2−1). Use all
targets from −8 through 8. Set repair=1 if e>0.
Require the target, zero launch, and the specified margins.
The case just above 1/2 tests a nonexact resonance. Check the
unrepaired example explicitly at k=2 and t=π/2.

In controls.csv record

    p q k sign fixed before after

for the exact resonances with nonzero targets in the same
rational list. Iterate by p,q order as listed, then increasing
k=1…8, sign=−1,1, fixed=0,1. Use e=fixed/4 with the same η.
Expect the unrepaired launch to have the target winding, and
the repair to restore zero. Also check the exceptional waits
0 and π by translation.

Use adaptive spatial intervals and argument increments in
the driver. The checker should propagate actual Fourier modes
and independently count enclosed polynomial roots or signed
ray crossings. Require exact integer agreement at every
readout. Guard against skipped zeros using derivative bounds.
Separate the continuum proof from numerical checks. Report
storage, preparation, energy and timing costs. A count of
possible answers by itself gives no fast way to predict one.

As a separate stress test of 675, bound the two-sine example
in [208](../208-leak/)'s weak cubic equation. Expect the same
answers at |t−π/2|≤1/32, cubic coefficient from 0 to .002
in the unnormalized equation and launch error at most .01
in the sum of absolute Fourier coefficients. Verify all
constants with rational inequalities. Do not assume this
extends to other arms, late times or arbitrary nonlinearities.
