# 538 · Even choosing among all later visible peaks can fail

**Watching every peak through physical time
16 still does not guarantee the count from
two measured heights.** Fix the first peak
as in [531](../531-pilot/). Allow the camera
to know the count, see every possible later
measurement and choose any one of them.
Its only message is the first measured
height and its chosen later height, both
unchanged. There is no way to guarantee
success even on the even counts

    10¹² ≤ n < 2²⁸⁰ · 10¹² < 10⁹⁷.

This broad range serves an existence proof.
The argument does not identify the pair
that will fool any particular protocol.
With a shorter wait [535](../535-limits/)
has a much smaller explicit range. With one
extra bit and 531's shorter schedule the
camera can recover every count here.

The issue is how much room different answers
need among possible final heights. Noise
gives each peak a small interval of possible
measurements. To guarantee its answer the
reader must reserve at least one whole such
interval for the count. The camera can
change which peak it uses as we vary the
wave. Still, on a suitable scale, those
intervals must together occupy more room
than all available measurements allow.

## A list containing every possible report in the example

Use the same launches, gates and continuous
raw brightness error at most ε=n^(−3/2)
as in 531. Set R=5/2, k=n/R, T=πR/2,
F=exp(−T/2), D=.60. For |ξ|≤D take

    ψ(θ)=−(ξ/2) sin(2θ)

in angular position from the camera. This
is inside [535's derivative bounds](../535-limits/README.md#what-can-be-measured-simultaneously).
At time T+s the phase shift is
(ξ/2) sin(2s/R), with time derivative at
most D/R=.24 in magnitude. For even n the
center of peak n/2 is at T. The center
T+s of the peak q returns later solves

    k s+(ξ/2) sin(2s/R)=πq.                                  (1)

### Where the list ends

For all t≤16 write A=exp(−t/2) and
z=kt+Δ(t). By [490](../490-ripples/PLAN.md#the-extrema-of-the-raw-signal)
each swing from z=jπ−π/2 to jπ+π/2 has
one true peak near jπ and no other maximum.
The estimates there also give

    I(t) ≤ A (|cos z|+92/k)²,
    |Hⱼ/Aⱼ−1| < 220000/k²,

where Hⱼ is the true maximum and Aⱼ is
the damping at its phase center.

At 4.7≤t≤16 every possible reading is below

    exp(−4.7/2)(1+92/k)²+ε < .10.

The start of a swing at offset q>floor(n/10)
cannot occur before

    T+πR(.1−1/(2n))/(1+D/n) > 4.7.

Every swing at 0≤q≤floor(n/10) ends by

    T+πR(.1+1/(2n))/(1−D/n) < 5.

Thus the list covers even a peak that
crosses .10 before 4.7 and only finishes
later. No new crossing of .10 is available
after this list through time 16.

### Make all the measurements at once

At offset zero prescribe F. At each offset
q=1,…,floor(n/10), independently choose
any value from the open interval

    Iₙ,q(ξ)=(F exp(−s/2)−ε/2, F exp(−s/2)+ε/2),

with s from (1). We prescribe a maximum of
the **whole swing** at each offset. Some
will never reach .10. Giving the camera
all these maxima, even those missed by its
gates, only increases its options.

For every swing the constant error needed
at the peak has magnitude at most

    ε(.5+220000 F R²/√n) < ε.

Apply this constant across |z−jπ|≤π/3
and interpolate continuously between these
regions. Join to zero error before the
first region and after the last in the same
way. This is one continuous error with the
same uniform bound.

All these connecting regions have measured
brightness below .04. Indeed A<.141 from
the first swing's start and there |cos z|≤.5
on the connections. The upper bound is

    .141(.5+92/k)²+ε < .04.

Each constant region contains the true
maximum, with a strict rise and fall by
490. Thus a .10 trigger there gives exactly
the prescribed maximum and must reset by
the next connection. A missed trigger gives
no report. Even if a peak equals .10,
either convention can only include or omit
the same prescribed value. There is no
extra report near the boundary. The first
peak F is certainly detected and is in
531's window, since the earlier gates and
spacing obey [531](../531-pilot/README.md#the-window-and-the-wait).
Its log coordinate is zero.

## What every successful reader would require

Fix the reader and let Sₙ be the set of
last heights giving answer n with first
height F. These sets are disjoint.

For each n,ξ at least one **whole** interval
Iₙ,q(ξ) must lie in Sₙ. If none did, we
could pick a height outside Sₙ in every
interval simultaneously. The camera could
not choose any report giving the right
answer, even with advance knowledge of
that trace.

### Remove a few counts where a short wait might work

Put b=.002. Call n exceptional if Sₙ
contains a whole interval at q<b√n for
any ξ in our range. In each doubling block
X≤n<2X starting at X≥10¹² all such intervals
lie in one range of length at most

    [FT b/(1−D/X)+1/X]/√X.

Indeed 0<s≤πR b/[√X(1−D/X)] and the
slope of the damping after T is bounded
by F/2. Each interval has length at least
(2X)^(−3/2). By disjointness the number
of exceptional counts is at most

    2√2 X [FT b/(1−D/X)+1/X] < .0032 X.

All other counts require containment for
some q≥b√n at each ξ.

### A coordinate that measures the effect of the ripple

Each interval center is F exp(−s/2). This
determines s and thus the coordinate

    w=log tan(s/R).

Here 0<s/R≤π/[10(1−D/n)]<.315. Differentiate
(1) at fixed q. This gives

    ∂s/∂ξ = −R sin(2s/R)/[2(n+ξ cos(2s/R))],
    dw/ds = 2/[R sin(2s/R)].

The sine cancels exactly. Thus

    ∂w/∂ξ = −1/[n+ξ cos(2s/R)].                               (2)

In this coordinate changes in the ripple
have almost the same effect at every wait,
even a very late one.

For a nonexceptional n and each q≥b√n in
the list, take the set of ξ for which
the interval center lies in the interior
of Sₙ. These sets are relatively open
in [−D,D] by continuity. They cover this
segment, since containment of the open
interval puts its center inside the
interior. This avoids any measurability
assumption about the reader.

Partition [−D,D] into finitely many pieces
each assigned to one such q. For example,
choose for every point a small interval
around it inside a covering set. Take a
finite subcover by compactness and split
at its endpoints. Ignoring the finitely
many endpoints costs no length.

Within each piece (2) gives at least
1/(n+D) times its length in w. These
lengths add without overlap.

* For different n the interval centers
  lie in disjoint sets Sₙ. The map from
  centers to w is one-to-one.
* For the same n and q, (2) gives strict
  monotonicity. For the same n and different
  q, equal s would give π|q−q′|≤D by (1),
  which is impossible.

Consequently each nonexceptional even n
requires at least 2D/(n+D) of length in w.

## Comparing the lengths

Start at any even N≥10¹². Take J consecutive
doubling blocks, stopping before M=2ᴶ N.
With all even counts included each block
contributes at least D log(2)/(1+D/N)
to the sum of 2D/(n+D), since

    2/n ≥ log[(n+2)/n].

Deleting exceptional counts costs less than
2D·.0032 per block. Thus the required
length is at least

    L=J[D log(2)/(1+D/N)−2D·.0032].

On the other hand

    π b/[√M(1+D/N)] ≤ s/R ≤ tan(s/R)
          ≤ .315/(1−.315²/2) < .333.

The lower bound uses q≥b√n. The total
available length is therefore at most

    U=.5 log M+log[.333(1+D/N)/(π b)].

At N=10¹² and J=280 the lower bound exceeds
the upper bound by more than .547145074.
This contradiction proves the claim.
For any larger starting count the gain
in L per block exceeds the gain in U by
more than .06. Enough blocks therefore
give the same contradiction.

The estimates here stop at time 16. They
do not determine whether the original
sine ripple can become visible again.
[540](../540-tail/) separately addresses
the infinite horizon using adjusted launches.

## Verification

Seven of the 18 [ranges](tests.csv) gave
a contradiction. Three of the five
[controls](controls.csv) certified both
the measurement budget and the .10 cutoff.
At n=10¹² the bounds rounded up were
.693004519 of the noise budget and .095369163
for measured brightness from 4.7 through 16.
The failed bounds leave those cases open.
All forecasts matched.

The first run stopped before writing any
rows. Both programs had assumed that every
control count was a perfect square, which
fails at 10¹¹. The [driver](horizon.py) now
brackets √n and the [replay](check.py)
brackets its reciprocal by squaring rational
bounds. The control grid is unchanged.

Both routes check the derivative, sensor,
gate and length estimates with fractions.
The driver uses Machin's formula for π,
exponential by nested evaluation and log
by twice the inverse hyperbolic tangent
after reduction to [1,2]. The replay uses
arctangents of 1/2 and 1/3, reciprocal
exponential and log of the squared range
by a series in 1−1/x after binary reduction.

Grid steps are 10⁻⁹⁷ and 2⁻³⁴² respectively.
Arctangent tails and exponential tails
through the chosen degrees are each below
one grid unit, using the alternating series
and 21·3ʲ/j! at first omitted degree j.
The two log tails are bounded by 4/3²³⁵
and 2⁻³⁹⁴. Series trims amplify by at most
exp(3) or the geometric factor two. Even
allowing 10⁸ grid units per function leaves
room for the factors below 500 from reducing
the logarithms and the factor 1,375,000 on
the reciprocal root. The driver and replay
guard comparisons at 10⁻⁵⁶ and 10⁻⁵⁵.
Lengths and cost bounds in the tables use
billionths with [the planned rounding](PLAN.md#checks-before-scoring).

    python run.py 538
    python -B experiments/538-horizon/check.py --details
