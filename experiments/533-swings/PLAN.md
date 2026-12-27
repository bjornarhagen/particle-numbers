# 533 · Follow the actual swings

[527](../527-anchor/) proves recovery for
n≥10⁷. Try its camera and reader at much
smaller counts by integrating a pure wave
all the way from launch. Keep [515's
settings](../515-stride/PLAN.md), with
R=5/2, k=n/R, T=πR/2, F=exp(−T/2).
Use the ordinary clock, no phase ripple.

## Trajectory and gates

Integrate [the pure oscillator](../489-order/PLAN.md#the-landmarks-of-a-pure-wave)

    f″+f′/2+(k²−1+f²)f=0,   f(0)=1,   f′(0)=−5/4.

Read the continuous noisy brightness

    f²+σ n^(−3/2) clip(f/.15,−1,1)

with σ=−1,1. This puts full opposite
errors on adjacent visible peaks. Reuse
one trajectory for both signs and all
three selection errors s=−1,0,1.

Advance from launch through the final
complete swing by about t=4.7. Use
u=t/q, q=1/√(k²−17/16), with dark
samples at (j+1/2)π in u. Find the
bright maximum near jπ using the local
state of the numerical solution. Apply
the .04, .10, .04 gates to the ordered
stream of dark samples and refined
maxima from launch. Check that the dark
samples are below .04 and that the gate
stops returning peaks before the end.
This tests the gate decisions at the two
extremes of each swing. It does not model
a specific camera's frame rate or solve
for the precise threshold crossing times.

## Measurements

Take the first reported maximum h strictly
below F. After 2+s more returns save b.
Keep the bit 1 if (h/F)⁶>b/F and 0 otherwise.
Set m=floor(30√[π/(1−b/F)]) and wait m
more returns for c. If available, read n,
the index j of b and s from only b,c and
the bit, with [527's reader](../527-anchor/README.md#the-rule).
For this small-count test remove the
lower cutoff at ten million, requiring
positive integer candidates instead.

Predict success for n=121393,121394
(Fibonacci and neighbor). For even n
the choice of σ should switch the first
low between n/2 and n/2+1. For odd n
it should always be (n+1)/2. Predict
that both smaller controls n=10000,10001
run out of returns at .10 before the
requested final height, in every case.

Give tests.csv and controls.csv with 12
rows each. Order by n, then σ=−1,1, then
s=−1,0,1 and use these columns

    n,sign,s,returns,first,j,m,bit,h,b,c,count,index,decoded

Give total returns through the simulated
horizon. The columns first and j are
one-based indices from launch for checking.
Round displayed h,b,c to nearest in units
of 10⁻⁷. Use unrounded data for decisions.
On exhaustion set c,count,index to 0
and decoded to 9. Use zeros for failed
count or index decisions and 9 for any
unresolved selection. Keep failed predictions.

## Numerical checks

Set Y=exp(t/4)f. In u integrate the
rotating coefficients of Y for

    Y″+Y=−q² exp(−qu/2)Y³.

Use fourth-order Runge–Kutta in the
driver and a separate Gauss quadrature
method in the checker. For each solve
use both 8 and 16 steps per π, through
the dark sample at (J+1/2)π with
J=floor(4.7/(πq)−1/2). Compare every
refined peak between resolutions, seeking
maximum change less than .01 n^(−3/2)
and unchanged discrete outputs. Check
the gate counts and reader independently,
including the expected negative controls.
Use all rows by default with --details
for extra output. These are numerical
tests without a rigorous error guarantee.
