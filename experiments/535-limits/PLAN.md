# 535 · Can the camera choose the last peak after seeing them all?

In [531](../531-pilot/) a camera that can
start at any peak in a window recovers the
count with two measured heights and one bit.
The lower bound there allowed early pilot
readings before choosing the last peak.
Here let it inspect **all** peaks, including
the possible last ones. Can it avoid the bit
by choosing which one to report?

## What the reader receives

Keep the launch, marker and gates of 531,
n≥10⁷, k=n/R, R=5/2, T=πR/2 and F=exp(−T/2).
The trace has continuous absolute measurement
error at most n^(−3/2). Let the first peak
be given anywhere in 531's permitted window.
Require success in particular when this is
return n/2 at even n and its measured value
is exactly F.

Report that first measured height and one
other unmodified measured height q returns
later. Allow any integer

    16√n ≤ q ≤ 20√n.

Give the selector even the true count, full
history and advance knowledge of all possible
later measurements if useful. The reader
gets the ordered pair, the fixed protocol
and the range of counts only. No wait,
timestamp, index, bit, altered value or other
signal is sent. The first peak is supplied,
so choosing its location to send information
is outside the question.

Predict that this is impossible even on

    10⁷ ≤ n ≤ 3·10⁷.

If proved, relate this to the exact waits
attained by the positive one-bit rule of 531.

## Use a continuous family of waves

For even n and real y in [n−d,n+d] give the
selector the following actual measured peaks
at every offset l=0 through floor(20√n)
from peak n/2.

    F exp(−c l/y),     c=πR/2.

Try d=.715. Clip ξ=y−n into [−D,D] with
D=.625. Use ψ(θ)=−(ξ/2) sin(2θ) in angular
position about the camera. Check all physical
derivative bounds on the unit phase, including
the endpoint, as in [514](../514-tolerance/README.md#two-indistinguishable-counts).
Use Δ(T+s)=(ξ/2)sin(2s/R) and the cubic
sine error to show that actual peak heights
are close to the synthetic ones at n+ξ. Use
[510's estimate](../510-quarter/README.md#a-smaller-error-through-time-four)
through time four, including the gates and
all intervening maxima. Charge the remaining
gap between y and n+ξ to the same sensor.

## Compare lengths on a log scale

For each y the last height represents only
h=y/q(y). Successful recovery would force
h to be injective between different counts.
Check that equality is impossible even within
one count for distinct y, since the wait is
an integer. For even endpoints N,M with
N≤n≤M compare

    L = d log(M/N),
    U = log[(20/16) √(M/N) (1+d/M)/(1−d/N)].

Predict the input log length is at least L
and all outputs lie in a log interval of
length U. A choice of q acts as translation
by −log q. Show L≤U is necessary even for
an arbitrary rule without measurability.
Try labeled points iδ+Σ eⱼ log j with i
integral and eⱼ from 1 to m for the finite
list of possible waits j. Subtract one
from the coordinate of the selected wait.
Compare sizes as δ decreases and m increases.

## Other powers

For 0<γ<1 give continuous errors up to
a n^(γ−2), a>0. Let b n^γ≤q≤B n^γ with
0<b<B. Predict the same impossibility on
arbitrarily large counts whenever

    γ > 1−D−a/(F c B).

Seek d<1 with 1−γ<d<D+a/(F c B).
If the inequalities reverse, report that
this test does not settle recovery. Leave
the boundary open.

## Checks before scoring

Use two standard Python routes with integer
or rational bounds. Verify constants, time,
measurement error, derivative budgets, gaps,
rounding and predictions. Keep misses and
open comparisons. Replay all rows by default
with extra output under `--details`.

In tests.csv take N=10⁷,10⁹,10¹², each
ratio r=M/N=2,3,6,10, and for each take
d=.500,.625,.715,.716 in order. Use

    N,r,d1000,cost,input,output,gap,forced

with d1000=1000d, input=L, output=U,
gap=L−U. With K=N/R, S=20πR√N/(N−D),
use the following bound on the cost of
all reports in units of the sensor budget.

    F N^(3/2) [ 2/K² + D S³/(3R³(K−.25))
                + 20 c √N max(d−D,0)/(N−d)² ].

Give cost and output rounded up, input
and gap down in units of 10⁻⁹. Set forced
to 1 for positive gap and cost below one,
otherwise 0. Predict cost below one through
d=.715, above one at .716. Predict positive
gap at r≥6 for d=.625 and at r≥3 for
d=.715 and .716, negative otherwise.

In controls.csv take B=20, a=.01,1 and
for each take γ=1/4,9/32,2/7,3/10,3/8,
1/2,3/4 in order. Give

    a100,num,den,margin,forced

where a100=100a, γ=num/den, margin is
γ−1+D+a/(F c B) rounded down in units of
10⁻⁹ and forced is 1 for a positive margin,
otherwise 0. Predict positive from 3/8 for
a=.01 and from 2/7 for a=1. All decisions
use unrounded values. A zero flag records
lack of a certificate.
