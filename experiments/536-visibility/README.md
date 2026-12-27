# 536 · The last missing return

**All pure waves from 97,153 turns have
enough visible peaks** for [527's camera](../527-anchor/)
at the .10 gate. Among odd counts this
already holds from 64,721. In each parity
the preceding count can fall short by
exactly one peak.

This covers every continuous brightness
error of size at most n^(−3/2) and all
three allowed selection errors. It proves
that both requested heights are available.
For the subsequent step of recovering the
count, [527's universal guarantee](../527-anchor/)
still starts at ten million. Here we also
tested the reader numerically at eight
smaller counts near the visibility changes.

| Sensor error | Last failing even count | Last failing odd count |
| --- | ---: | ---: |
| Any allowed error | 97,152 | 64,719 |
| Alternating, σ=−1 | 97,152 | 64,719 |
| Alternating, σ=+1 | 97,150 | 64,705 |

Both alternating traces come from [533](../533-swings/).
Each is σ n^(−3/2) clip(f/.15,−1,1) added
to the brightness f². In these two examples
the negative sign attains the worst possible
last failure in both parities. The table
does not imply that every smaller count fails.

## Why parity changes the boundary

Use R=5/2, k=n/R, C=πR/2 and F=exp(−C/2).
Watch from launch with the .04, .10, .04
gates. Count return indices from one for
analysis. At ℓ, the first return strictly
below F, the camera aims to wait two more.
With selection error s=−1,0,1 it saves
height b at j=ℓ+2+s and waits

    m=floor(30√[π/(1−b/F)])

additional returns. The final return j+m
must still reach .10.

The marker sits near index n/2. Put
d=j−n/2. Ignoring small errors and rounding,
the damping envelope gives

    b/F ≈ exp(−Cd/n),    m ≈ 30√[2n/(R d)].
    Visible returns left ≈ β n,    β=log(10)/C−1/2.

The smallest d gives the longest wait.
When n is even, the sensor can make a peak
at n/2 the first low. The earliest saved
peak is one return later, giving d=1.
When n is odd the first low must fall half
a return after n/2. Then d is at least 1.5.
Equating the two estimates predicts

    n ≈ 1800/(R d β²),

about 96,566 and 64,377, respectively.
Sensor errors shift the boundary by
hundreds of counts. A positive error at
the saved peak makes the deficit smaller
and the timer longer. In the alternating
traces the sign there is σ(−1)ʲ. Moving
n by two can reverse the sign at the same
relative index. This is why the trajectory
checks include each last failure plus four.

At the even boundary n=97,152 and s=−1
the choice σ=−1 gives ℓ=48,576 and
j=48,577. The camera asks for 8,388 more
returns but only 8,387 remain. Switching
to σ=+1 delays the first low by one peak.
The requested wait drops to 5,922.

## A bound accurate enough to decide integer waits

Let n≥60,000 and q=1/√(k²−17/16)<1/20000.
For the true height Pᵢ of peak i and
Eᵢ=exp(−πqi/2) we prove

    |Pᵢ/Eᵢ−1−q²(9/4−11Eᵢ/16)| ≤ 30q³.                       (1)

Use [489's pure oscillator](../489-order/PLAN.md#the-landmarks-of-a-pure-wave)
with u=t/q, a=exp(−qu/2), Y=exp(t/4)f.
The following bounds justify using this
oscillator estimate at lower counts.
Derivatives in u give

    Y″+Y=−q²aY³,    Y(0)=1,     Y′(0)=−q.
    ρ=Y²+Y′²,      W=ρ+q²aY⁴/2,
    W(0)=1+1.5q²,  W′=−q³aY⁴/4.

Hence |Y|≤M=1.001, and 1≤ρ≤1+1.5q².
Indeed W loses at most M⁴q²/2, and the
fourth-power term uses at most that much
again. Variation of constants gives

    |Y−cos u| ≤ q+q² M³ ∫₀ᵘ a < 3.01q.

Write Y=√ρ cos θ, Y′=−√ρ sin θ with a
continuous angle starting at atan q. Then

    θ′=1+q²aY⁴/ρ.

Between successive zeros of Y there is
one bright peak because θ increases and
the condition Y′=qY/4 occurs once there,
at θ=iπ−atan(q/4). Before the first zero
the brightness decreases from launch. Thus
the two sides of each peak are monotone.
The true peaks decrease strictly by the
energy argument in 489, since the original
oscillator energy decreases between its
turning points.

### The two averages

For either X=Y⁴ or X=Y⁴/ρ,

    |X−cos⁴u| ≤ 4M³·3.01q+1.5M⁴q² < 12.1q.
    |∫₀ᵘ aX − 3(1−a)/(4q)| < 25.

For the second line the first error after
integration is at most 24.2. The remaining
terms in cos⁴u beyond its mean 3/8 are
cos(2u)/2 and cos(4u)/8. Integration by
parts bounds |∫₀ᵘ a cos(lu)| by 1/l, so
the two terms cost at most 9/32.

Evaluate at the ith peak and abbreviate
E=Eᵢ. Put D=iπ−u. From the angle integral,

    D=atan q+atan(q/4)+q²∫₀ᵘ aY⁴/ρ,
    |D−q(2−3a/4)| < 26q².

Here the arctangent errors sum to less
than q³. Thus 0<D<2.1q. Using a/E=exp(qD/2)
gives |a/E−1|≤1.1q² and

    |a/E−1−q²(1−3E/8)| < 14q³.                               (2)

Indeed the angle error costs at most 13q³.
The exponential tail and the replacement
of a by E cost less than 2q⁴ together.

At the peak Y²=ρ/(1+q²/16). In particular
|Y⁴−1|≤4q². Integrate W′ and subtract
q²aY⁴/2 to get

    |ρ−1−q²(21−5E)/16| < 7q³.

The integral estimate costs 25q³/4 and
replacing Y⁴ by one and a by E costs at
most 3q⁴. Division by 1+q²/16 yields

    |Y²−1−q²(20−5E)/16| < 8q³.

Multiply by (2). The cross term costs
less than 2q⁴. This proves (1).

## From peak bounds to visibility

The broader consequence needed outside
the narrow transition range is

    |Pᵢ/exp(−Ci/n)−1| < 26/n²,      1≤i≤n.                  (3)

Indeed 1<kq<1+4/n² by squaring with
(kq)²=1/(1−425/(64n²)). Equation (1)
gives 1<Pᵢ/Eᵢ<1+4q², where 4q²<26/n².
Replacing kq by one in the exponent can
cost at most 4C/n² in the lower ratio.

### What the gates can see

Each trough has true brightness zero. On
a rising half swing the measured brightness
can fall by at most 2ε, with ε=n^(−3/2).
The same bound applies to rises during a
falling half. Since 2ε<.10−.04, a swing
reaching .10 produces one report and the
gate captures its maximum. No swing can
produce two. Each noisy maximum differs
from the true one by at most ε.

By (3), through floor(.586n) even the
lowest reports exceed .10. At ceil(.587n)
even the highest report is below .10.
Every subsequent swing stays too dark by
true peak monotonicity. Indeed subtracting
26/n²+ε from exp(−.586C) still leaves more
than .10, and adding it to exp(−.587C)
gives less than .10. The measured maxima
decrease strictly up to this cutoff. For
adjacent returns the envelope gap is at
least .099C/n since exp(−.588C)>.099.
This exceeds 52/n²+2ε. Thus the detector
records exactly the first v returns for
some v between the bounds.

The same argument over half a return
locates the first low at F. For odd n
we have ℓ=(n+1)/2. For even n the maximum
at n/2 differs from F by at most 26/n²<ε,
so either ℓ=n/2 or ℓ=n/2+1 is possible.
At the alternating errors the choice is
fixed by the sign at n/2. Indeed on these
bright parts |f|>.15 and the trace shifts
each true peak by exactly σ(−1)ⁱε.

### Exclude the long tail without a sweep

In all cases d≤4. If n≥N and d≥d₀, put
z=Cd₀. From (3), F>.14 and 1−exp(−v)≥v−v²/2
at v=z/n,

    n(1−b/F) ≥ B = z−z²/(2N)−26/N−1/(.14√N),
    m ≤ 30√(πn/B).

For (N,d₀) equal to (60000,2), (67000,1.5)
or (100000,1), the scripts check

    4+30√(πN/B) < .086N.

The same inequality holds for all larger n
in place of N because the left side divided
by n decreases. Therefore j+m≤floor(.586n).
This covers all sufficiently large counts.
It also covers all d≥2 from 60,000 onward,
leaving only s=−1 and the smallest d in
each parity in the finite search.

## Finite checks and trajectory tests

For each error model in the [controls](controls.csv)
start just below the relevant ceiling and
step down by two until a failure. For the
alternating traces use their actual peak
shifts. For arbitrary continuous errors
(mode 0) use the earliest possible crossing
and the largest possible b, so the wait
is as long as possible at the smallest d.
Use negative errors near the .10 cutoff,
minimizing v. These extreme errors can
be realized together. Hold the chosen
error constant around each measured peak
and join at low brightness. All other
choices either have d≥2 or cannot extend
the wait or reduce v any further.

The [driver](visibility.py) uses (1) at
the two ends of each peak interval to
check the floor and both sides of the
cutoff. The [checker](check.py) verifies
each last failure by substitution and
works upward through every remaining case
with d<2 to the uniform ceiling. It rounds
an upper bound on the squared wait down,
takes the integer square root and checks
that even that return reaches .10.
All six last failures miss one return.

The analytic calculations use 82 decimal
digits in the driver and fractions with a
255-bit grid in the checker. The two π
series use Machin's identity and the sum of
arctangents of 1/2 and 1/3. Their truncation
errors are below 10⁻⁸⁴. The checker uses
reciprocal exponentials at arguments below
three, with omitted tails below 2·3¹⁰¹/101!.
Grid errors through 100 steps, even with
amplification exp(3), are below 10⁻⁷¹.
Root floors cost one grid unit. Peak and
noise errors in the finite sweep are below
10⁻⁶³ including the multiplication by the
return index, always below 10⁵. Deficits
exceed 10⁻⁵, so even squaring the unrounded
wait costs less than a factor of 10¹⁵ in
sensitivity. The 10⁻⁴² guards cover those
errors. The driver's log estimate merely
starts the search for v.

For the [48 trajectory tests](tests.csv)
we used [533's separate rotating-frame
integrations](../533-swings/README.md#two-integrations).
Each solver ran from launch to about t=4.7
at 8 and 16 steps per π. The maximum change
in peak brightness between stepsizes stayed
below .01ε for both solvers. The first low,
wait and number of visible peaks agreed
with the analytic bounds in every row.
The four predicted failures ran out of
returns. The 44 other rows recovered n,
j and s. Each corresponding trial at four
counts above a last failure used the very
last visible return. At n=64,709 with
σ=+1 and s=−1 that height rounded to
.1000002.

The trajectories test the detector and
reader numerically. The all-count visibility
claim relies on the bounds and the guarded
finite checks. We have not extended that
claim to waves with a spatial ripple.

Use the neighboring 533 folder or the
staged source533.py and replay533.py files.
From this folder run

    python -B visibility.py
    python -B check.py --details
