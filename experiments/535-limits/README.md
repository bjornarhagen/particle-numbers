# 535 · Seeing all the peaks still costs a bit

**Two reported heights cannot always identify
the count, even if the camera already knows
the answer and can choose its last peak
after inspecting every candidate.** The
first measured peak is supplied as in
[531](../531-pilot/). The camera must forward
both measurements unchanged. With the
extra bit, 531 succeeds.

The obstruction holds on the finite range

    10⁷ ≤ n ≤ 3·10⁷,     16√n ≤ q ≤ 20√n,

where q is the number of returns between
the two reports. The [extra argument](#after-the-tests-allow-every-shorter-wait)
below drops the minimum wait on a larger
range of counts.

### Why the square root matters

Around each even count we can make the
whole sequence of measured heights look as
though the count had a small fractional
part. Think of a ruler with marks every
two units for the even counts. Each mark
gets a band extending .715 units to either
side. These bands cover 71.5% of a long
stretch of the ruler.

If y is this apparent count and the first
height equals the marker, the last height
tells the reader only y/q. Dividing by
a wait of order √y leaves a value of
order √y. Its range grows half as fast
on a log scale. Each allowed division is
just a translation on that scale. The
bands still occupy about 71.5% there,
and they cannot fit without overlap into
a range growing at 50%. We prove below
why even two different inputs in the same
band cannot share the same output.

## What can be measured simultaneously?

Keep [the camera and sensor in the plan](PLAN.md).
Use even n, k=n/R, R=5/2, T=c=πR/2,
F=exp(−T/2) and D=.625. Take a real y
in [n−d,n+d], with 0<d<1. Let ξ be y−n
clipped into [−D,D]. Use the launch ripple

    ψ(θ)=−(ξ/2) sin(2θ)

in angular position from the camera.
This gives the phase shift

    Δ(T+s)=(ξ/2) sin(2s/R).

The full value D is allowed. For physical
slope v of ψ, |v|≤.25, |v′|≤.2,
v″=−.64v and v‴=−.64v′. Use [514's
derivative bounds](../514-tolerance/README.md#two-indistinguishable-counts).
For clarity, after removing the unit phase
factor the absolute component bounds on
the derivatives of exp(iψ) are

| Order | Real | Imaginary |
| ---: | ---: | ---: |
| 1 | 0 | .25 |
| 2 | .25² | .2 |
| 3 | 3·.25·.2 | .16+.25³ |
| 4 | max(.25⁴+4·.25·.16, 3·.2²) | .128+6·.25²·.2·.4 |

For order four use v⁴−4vv″−3(v′)² and
v‴−6v²v′. The product of squared cosine
and sine has magnitude ≤√(4/27)<.4.
Every row has length at most .25.

At T we have Δ(T)=0, so center n/2 is
exactly at the mark. At any integer offset
0≤l≤20√n write

    s=πR l/(n+ξ),    S=20πR√n/(n−D).

The center solves kt+Δ(t)=π(n/2+l).
At T+s the phase error is at most
2D s³/(3R³) by the sine remainder.
The true center is within

    2D S³/[3R³(k−.25)]

of T+s. It lies between T and T+S
by the lower speed bound k−.25. Every
required swing ends by T+S+2/k<4.

Use [510's peak bound](../510-quarter/README.md#a-smaller-error-through-time-four).
A true peak differs from the center damping
by at most 2F/k². The damping has slope
magnitude at most F/2 after T. Prescribe

    bₗ=F exp(−c l/y).

Using y instead of n+ξ costs at most
Fc l max(d−D,0)/(n−d)² by the exponential
slope bound. Therefore the error at each
peak, multiplied by n^(3/2), is at most

    F [ 2R²/√n + D(20π)³ R / (3n(1−D/n)⁴)
          +20 c max(d−D,0)/(1−d/n)² ].                        (1)

All terms are nonincreasing with n. At
n=10⁷ and d=.715 the bound is below
.994564. This covers every peak at once.
Choose the required error constant over
each peak and join continuously at low
brightness. The [gate argument](../510-quarter/PLAN.md#selection-with-continuous-error)
still applies, since the measured trace
stays within 2/k of the leading damped
squared cosine. The first supplied height F
is inside the permitted window. No earlier
report crosses its far edge by [531's log
spacing](../531-pilot/README.md#the-window-and-the-wait).

## Why the bands cannot fit

Let N,M be even. Use all bands with even
centers n from N through M. Suppose there
is a successful selector and reader. On
one realization above for each y, denote
the selected wait by q(y). Since the
first report is F, the pair conveys
exactly

    h(y)=y/q(y).

Different counts must give different h.
Two y values in one band also cannot give
the same h. Distinct waits would force
the two y values to differ by at least

    h ≥ (n−d)/(20√n)>2d.

Equal waits and equal h force equal y.
Thus h must be injective.

Measure lengths after taking logarithms.
Each band contributes

    log[(n+d)/(n−d)] ≥ 2d/n ≥ d log[(n+2)/n].

The input log length is therefore at least
L=d log(M/N). All outputs lie between
(N−d)/(20√N) and (M+d)/(16√M), hence
have available log length

    U=log[(20/16)√(M/N)(1+d/M)/(1−d/N)].

### A counting argument without regularity assumptions

Any injective assignment by these finitely
many translations requires L≤U. Here is
an elementary proof which works even if
the selector partitions the input into
nonmeasurable sets.

Let J be the number of possible waits and
list them as w₁,…,w_J.
Fix a spacing δ>0 and positive integer m.
Use all labeled points

    z=iδ+Σ eⱼ log wⱼ,    i an integer,    1≤eⱼ≤m integers,

lying in the input log bands. Count tuples
(i,e₁,…,e_J) separately even if their z
values agree. For each fixed vector e there
are at least L/δ−2P inputs where P is the
number of bands, by counting a shifted grid
in each interval.

For y=exp(z), subtract one from the coordinate
eⱼ of its chosen wait. This maps the tuple
to one representing log h(y). It is injective
on tuples. Indeed equal output tuples imply
equal h, hence the same y and chosen wait,
so we can restore the input tuples.

On the output side 0≤eⱼ≤m. For each vector
at most U/δ+2 points fit in the available
interval. Thus

    m^J (L/δ−2P) ≤ (m+1)^J (U/δ+2).

Multiply by δ/m^J, then take δ to zero and
m to infinity. This proves L≤U.

But at N=10⁷, M=3·10⁷ and d=.715 we
obtain L−U>.013057995. This contradiction
gives the claimed impossibility. The
selector may even know n and see the
future. It cannot find a universal way to
use this choice of q to signal the answer.

The wait of [531](../531-pilot/) lies between
26.6√k and 30.8√k, inside [16√n,20√n].
Sending one auxiliary bit there succeeds,
so the number of additional whole bits is
optimal in this model. Letting the camera
also select the first measurement changes
the question.

## Other growth rates

For continuous noise up to a n^(γ−2) with
a>0, 0<γ<1, and b n^γ≤q≤B n^γ for fixed
0<b<B, the same failure occurs whenever

    γ > 1−D−a/(F c B).                                        (2)

Take d<1 with 1−γ<d<D+a/(F c B).
The latest center is T+O(n^(γ−1)), so
the same estimates through time four hold
for all sufficiently large n. The allowed
noise is o(1/k). The three terms in the
error bound before scaling are now

    O(n⁻²),    O(n^(3γ−4)),    Fc B max(d−D,0) n^γ/(n−d)².

The first two are o(n^(γ−2)), and the last
has limiting coefficient below a. Thus all
reports are feasible. The ratio h grows
at least as a positive multiple of n^(1−γ),
so it eventually exceeds 2d. For M/N fixed
and N large the available log length is

    (1−γ) log(M/N)+log(B/b)+o(1).

Choose M/N sufficiently large to make
this smaller than d log(M/N). This works
arbitrarily far out. For a=1 and B=20,
(2) begins above about .28429205. The
inequality is sufficient. The reversed
inequality and equality leave recovery
unresolved by this test.

## Verification

All forecasts held. The [finite checks](tests.csv)
certified 15 of 48 rows. At d=.625, using
only the available slopes for the interval
of apparent counts, a ratio of six suffices.
At d=.715 the extra sensor allowance permits
a ratio of three. At .716 the bound (1)
exceeded one, leaving those rows open even
where the log lengths would force overlap.
The [power checks](controls.csv) certified
eight of fourteen rows. A zero flag in
either table simply means this certificate
did not settle the case.

The [driver](limits.py) uses Machin's
formula, exponential by nested evaluation
and log x by twice the inverse hyperbolic
tangent at (x−1)/(x+1). The [checker](check.py)
uses π from arctangents of 1/2 and 1/3,
reciprocal exponential, the simplified
cost (1) and twice the output length
before dividing by two. It reduces log
arguments by powers of two and sums the
series in 1−1/x on [1,2].

Grids have steps 10⁻⁹⁴ and 2⁻³⁴⁰. Each
arctangent and exponential tail is bounded
by one step by the alternating series or
factorial bound. Log tails are at most
7(9/11)¹¹⁴¹ and 2⁻³⁸⁵ respectively.
Roots use integer floors. Fewer than 600
series terms with trim propagation bounded
by exp(2) or a geometric sum of ratio at
most 9/11 allow 10⁸ grid units per function.
The remaining arithmetic uses fractions.
Even allowing a factor 10²⁴ from the
largest count to power 3/2 and the bounded
products leaves room for 10⁻⁴⁵ and
10⁻⁵¹ guards. All compared cells and
strict signs clear the guards. Costs,
lengths and margins are in billionths
with [the planned rounding directions](PLAN.md#checks-before-scoring).

    python run.py 535
    python -B experiments/535-limits/check.py --details

## After the tests allow every shorter wait

**Even 1≤q≤20√n fails on 10⁷≤n<10²⁴.**
The following separate deduction also
removes the lower wait bound in (2).

Fix a reader. With first height F, let Sₙ
be the set of second heights it decodes
as n. These sets are disjoint. For a
fixed launch and each q the whole interval
of radius n^(−3/2) about the true maximum
is available to the sensor. It can choose
a value in each interval independently by
the continuous construction above.

In one block of even counts X≤n<2X with
X≥10⁷ consider short waits q<.02√n.
All their available intervals for the
waves above lie inside

    [F−.02Fc/(√X(1−D/X))−X^(−3/2),
     F+2F R²/X²+X^(−3/2)].

Indeed the latest center is bounded by
T+.02πR/(√X(1−D/X)), and the true peak
lies above its center damping by [510](../510-quarter/README.md#a-smaller-error-through-time-four).
This range has length below .011081/√X
using Fc<.554 and F<.141.

Call n exceptional if Sₙ contains even
one entire such interval for some launch
in its band and some short wait. Each
interval has length at least 2/(2X)^(3/2).
Disjointness therefore gives fewer than
.016X exceptional counts. Removing their
bands loses less than

    .016X · 2d/(X−d) < .023

in log length with d=.715. For each
remaining count and each y, pick every
short-wait reading outside Sₙ. Keep F at
offset zero and the prescribed synthetic
readings at all longer waits. To succeed
the selector must choose a longer wait,
even with knowledge of these choices.

Use 56 consecutive doubling blocks starting
at 10⁷, so the upper endpoint 2⁵⁶·10⁷
is below 10²⁴. Each full block contributes
at least d log 2 before removal, using
the same sum up to 2X−2. Apply the tuple
argument on the remaining bands with
waits from .02√n to 20√n. The necessary
log-length inequality fails because

    56[(.715−.5) log 2−.023] > 7
       > log(20/.02)+.000001.

Here the log correction from the factors
1±d/n is below .000001. The crude bounds
log 2>.69 and log 1000<6.91 suffice,
for example from the same log series.

For (2), treat q<b n^γ as short for a
small fixed b>0. In a block [X,2X) the
range has length at most

    (Fc b+o(1)) X^(γ−1)

by the same center bound and noise scale.
Each available interval has length at least
2a(2X)^(γ−2). Thus the number of exceptional
counts is at most

    [2^(1−γ) Fc b/a+o(1)] X.

Choose b so small that the log loss per
block is strictly below half the positive
margin (d−1+γ) log 2 for sufficiently large
X. Then take enough blocks that the remaining
margin exceeds log(B/b) and the vanishing
endpoint corrections. This proves failure
for every wait from one through B n^γ.
