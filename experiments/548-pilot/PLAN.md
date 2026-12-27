# 548 · Can any reader use a very short pilot?

[543](../543-causal/) commits at .99m.
Test a lower bound that allows arbitrary
selection and decoding algorithms. Keep the
wait rule from either [539](../539-adjacent/)
or 543, including selection by the initial
gap. The camera can inspect any or all
reported heights at local offsets 0 through
L. It must irrevocably choose i=0 or 1
using only those heights and positions.
Its entire message is the unchanged pair
at offsets i,m+i. Gates still operate
continuously from launch. There are no
earlier values, absolute peak numbers,
measurements within a swing or timestamps
available to the selector.

## Prediction

For g≥0 put

    N=99495000·9ᵍ,    L=floor(√N/300),    M=N−180.

No such pilot through L guarantees even
the count for all allowed launches. This
should include arbitrary memory, exact
arithmetic, adaptive inspection and
readers different from the one in 539.
The claim concerns the fixed wait policies,
not every conceivable timing mechanism.

### Construct two sets of histories

In coordinates x=−2 log(b/F), use synthetic
high and low pilots with step sizes

    d=πR/M,    e=3πR/N.

At target x consider high histories starting
at x or x−d with step d, and low histories
starting at x or x−e with step e. The
two candidates at each history are its
first and second entries. The higher wait
should be m_(g+1), three times the lower m_g.
For each x construct **one** high launch
and one low launch that allow these histories
and exactly the same later report when x
is sent.

Write α=−x/(πR) with 1/120≤α≤1/68.
Round to nearest with ties up, in order

    r=round(Nα/3),    q=round(r/(2α)).

Use n=6q on the high wave with target peak
J=3(q−r). Choose a single sine ripple so
that the phase at T+x is Jπ. Divide both
n and this ripple by three on the lower
wave. The target and last phase centers
then coincide exactly at both counts.
Test n within 180 of N and the absolute
phase adjustment divided by π at most
3/68. Bound all synthetic histories in the
original n^(−3/2) sensor budgets and use
the common center damping for the distant
report. A failed bound must be separated
from a refutation of the claim.

### Force a contradiction

At any x let Fₕ(x) be true if some high
history sends x. Define Fₗ(x) likewise.
They cannot both hold if the reader is
correct. Fₕ cannot be false at two points
d apart, since one high history must send
one of these two starts. Similarly Fₗ
cannot be false at two points e apart.

Use the four points x,x+d,x+e,x+d+e to
force Fₕ to change value on moving from
x by either d or e. Starting at x*=−πR/70
take M/180 steps of d or N/540 steps of e.
Predict that the paths end at exactly
the same x with opposite required values.
An assignment satisfying the constraints
on both paths would defeat this argument.

## Tests

Use g=0,1,2,5,10. For each report the
d path (axis 0) then the e path (axis 1).
For g=0 check every step of both paths.
For the others check step numbers
0,1,floor(steps/2),steps−2,steps−1,
starting with step zero. At every checked
step include all four points above, with
duplicates. Use exact rational comparisons
and exhaustive Boolean checks of the local
constraints. In tests.csv record ten rows
with columns

    g,N,L,axis,steps,points,min_n,max_n,max_phase,start,end

Give extrema of the high counts and the
maximum absolute phase adjustment divided
by π rounded **up** in billionths over the
checked points. Set the initial high value
to 0 for display and propagate to the path
end. Also verify that starting at 1 gives
the complementary contradiction.

## Controls

At x* the high wave should be pure. For
the same g in order and offsets l=L,10L
check the discrepancy between the synthetic
report and the true high peak. Predict
that the longer history fails here.
For a=floor(√n), D=n−M report the bounds

    .07·3.14R D l a/M,
    .075·3.15R D l (a+1)/M + 2R²/a

on this discrepancy in sensor allowances.
Round the first down, the second up, both
in millionths. Give ten rows in controls.csv
with columns

    g,N,n,L,l,lower,upper

Also set M=N as a negative control on the
logic alone. With the low step exactly
three high steps predict that alternating
colors can meet those local constraints.
This would not alone prove recoverability.

Independently reconstruct all rows and
check analytic bounds on the full families.
Use Python standard library arithmetic.
Replay all rows by default and add reports
on --details. Keep missed predictions.
