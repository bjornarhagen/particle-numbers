# 520 · Two heights cannot correct a missed return

**Even perfect measurements can give exactly
the same two heights at 10,000,000 turns
and at 10,000,176.** The second launch waits
one extra return. Both use the same camera,
mark, first retained height and programmed
wait. They can use different smooth starting
ripples. Here is one [example](tests.csv)
with the heights rounded for display.

| | Launch 1 | Launch 2 |
| --- | ---: | ---: |
| Turns | 10,000,000 | 10,000,176 |
| Second low b | .14036686748444 | .14036686748444 |
| Programmed wait | 56,523 | 56,523 |
| Actual wait | 56,523 | 56,524 |
| Final height b′ | .13728553389715 | .13728553389715 |

This [ambiguity](#how-to-hit-both-heights-exactly)
works for every n≥10⁷ paired with a larger
count. It also works with one return too
few on the first launch and the programmed
wait on the second. The two heights alone
cannot guarantee even the count. For
example, 14,930,352 is Fibonacci and
14,930,568 is outside the list. They too
can share both heights.

Two extra assumptions give contrasting results.

* With a known count interval of **width
  175** or less, the count and the error
  are recoverable even at the full
  [515](../515-stride/) noise allowance.
  The example above rules out a uniform
  guarantee for width 176.
* With zero starting ripple and exact peak
  heights they are recoverable without any
  prior interval.

Here width means the largest count minus
the smallest. The camera watches continuously
as in [515](../515-stride/README.md#rule-and-tradeoff).
A counting error can change the wait
**after** b by one in either direction.
Both retained peaks are genuine. No other
observations or clock times reach the reader.

## How to hit both heights exactly

The starting count sets the main frequency.
Raising the count by about n/m fits one more
return in a wait of m returns. Choosing an
even increase keeps the phase at a quarter
lap unchanged modulo π. The small remaining
frequency mismatch can be shared between
the launch ripples.

Use [the plan](PLAN.md#an-exact-collision),
k=n/R, R=5/2 and T=πR/2. The common targets
are exp(−(T+u)/2) and exp(−(T+u+d)/2).
They determine m before we choose any
ripples. The first launch waits g=m or m−1.
The extra turn count q is the nearest even
integer to n/g. For s=0,1 put K=(n+sq)/R.
The desired adjustment in apparent frequency
over d is

    Dₛ=(g+s)π/d−K=(−1)ˢ(gq−n)/[R(2g+1)].

Since |gq−n|≤g, both slopes have magnitude
below .2. Our aim is to match the **peak
heights** near the two target times, accounting
for the small difference between an actual
maximum and its phase center.

### A box of admissible ripples

In the notation of the plan, applying
z−z²/2≤1−exp(−z)≤z at z=u/2 gives

    1.568 < k(1−b/F) < 3.145.

This and the floor give 19.8√k<g<28.32√k+1.
Thus 0<q/n≤1/g+1/n<.000026. By the formula
for d, kd>120000 and u+d<.045. In fact
kd=(g+.5)π/(1+q/(2n)). All required swings
end before time four, including a margin
2/k beyond the target times.

Let v,w vary independently from −8/k to
8/k. At physical time T+y the two harmonics
give a phase adjustment

    Δ(T+y)=α C(y)+β S(y),
    C(y)=cos(.4y),     S(y)=1.25 sin(.8y).

Set the value at y=u to A−Ku+v and the
change over d to Dₛd+w−v. The first value
has magnitude below .0052 since ku≤4.72,
|A−ku|≤.005 and q/n<.000026. The first
row of this two-by-two system has C(u)>.999999
and 0<S(u)≤u. In the difference row divided
by d the coefficients lie in [−.0072,0]
and [.9993,1] by differentiation. Thus its
determinant exceeds .999 and

    |β| < (.2+16/120000+.0072·.0052)/.999 < .201,
    |α| < (.0052+.201·4.72/k)/.999999 < .006.

For orders j=1,…,4 the physical derivatives
of ψ are bounded by .006/Rʲ+.201(2/R)ʲ⁻¹.
Call these bounds p,r,t,z in order.
For exp(iψ) the first three lengths are at
most p, p²+r and 3pr+t+p³. The square of
the fourth length is at most

    (p⁴+4pt+3r²)²+(z+6p²r)².

All four lengths are below 1/4.

### Which peaks are measured?

At T the phase adjustment is α. By the
derivative bound,

    |α−(A−Ku)| ≤ 8/k+.25u < .001.

At the first target return jₛ the phase
distance from the mark, ignoring the ripple,
is A. Thus at the previous return it is
A−π. With the ripple, the actual remaining
phase there is A−π−α. For even n it exceeds
.004 because A=π and Ku≥π+.005. For odd n
it is near π/2. In both cases the return
before that has negative remaining phase.
Hence the previous return's center is later
than T by at least .004/(K+.25). All earlier
centers are before T.

For a center t and true peak H we have
[510's bound as in 515](../515-stride/README.md#find-the-second-low-return)

    .55 < K²[H exp(t/2)−1] < 2.

Since .004/(K+.25)>4/K², jₛ−1 is strictly
low, and so is jₛ. All earlier peaks are
high. The gates capture these maxima and
the later one by the same proof through
time four. These statements hold throughout
the box.

### From centers to maxima

At each target time Y=T+u or T+u+d, the
phase exceeds the intended multiple of π
by exactly l=v or w, respectively. For that
center t we therefore have

    |K(Y−t)−l| ≤ .25|l|/(K−.25).

Put G=2K log(H exp(Y/2)). By the peak bound,

    |G−l| ≤ .25·8/[k(K−.25)]+4/K < 5/k.

In particular G has the required opposite
signs at the faces l=±8/k. The two maxima
vary continuously with v,w. The wave integral
gives continuous dependence on the launch
and each swing has continuously moving
endpoints, as in [509](../509-singletons/PLAN.md#exact-matching-of-the-maxima).
Thus subtracting the two G values from
(v,w) maps the closed box continuously into
itself. The [fixed point proof](../509-singletons/PLAN.md#why-a-fixed-point-exists)
there gives simultaneous equality of both
maxima with their targets. Apply this on
each launch separately.

The box argument uses two fixed return
indices. Only at the solution do we need
the counter computed from the first height
to be m. There it is m by construction.
No continuity of the integer floor is used.

## When the pair suffices

Suppose the count is known to lie in an
interval. Recompute m from b. Try all three
gaps m−1,m,m+1 with the two cuts in
[515](../515-stride/PLAN.md#prediction),
keeping only counts in the interval.

With continuous errors at most n^(−3/2),
515 gives 1.568<k(1−b/F)<3.145 and
x=−2 log(b/F)<6.288/k. Thus every trial
gap g satisfies 19.8√k<g<28.32√k+1, even
after allowing for the floor and one
counter error. The [spacing proof](../515-stride/README.md#recover-spacing-and-phase)
uses only the broader 19.8√k<g<40.5√k.
It still applies at the true gap. The cuts
retain n there and allow at most one count
per gap.

Write x′=−2 log(b′/F) and r=gπ/(x′−x).
The first cut requires |Rr−N|≤.955 at any
candidate N. Adjacent gap choices move Rr
by the same amount. Evaluating at the true
gap shows this amount exceeds

    (n−.955)/(28.32√k+1) > 176.5.

The lower bound increases with n and holds
already at 10⁷. Thus counts on different
branches differ by at least 175. Suppose
two differ by exactly 175. Their associated
r values differ by more than 176.5/R and
at most 175/R+.764=70.764. Consequently

    |r₁−N₁/R|+|r₂−N₂/R| > 1.5/R = .6.

In the angular cut put vᵢ=max(0,|rᵢ−Nᵢ/R|−.132).
The mean of the two vᵢ exceeds .168. By
concavity the sum of the allowed angular
distances is at most

    2[T/4−2(.25+.168)²+.002] < 1.3.

But the counts differ by an odd integer.
The sum of the two distances to πℤ for
rᵢx+Nᵢπ/2 is at least π/2−70.764x>1.3.
They cannot both pass. Thus **different
passing counts are at least 176 apart**.

### If there is no ripple and no sensor error

A second way to decide uses a known pure
launch. Its second low is floor(N/2)+2.
For even N the center at T is still high
by the positive peak correction. For odd N
the marker lies safely between two centers.
Thus b belongs to [L(N),U(N)] from
[the plan](PLAN.md#guarantees-to-try-to-break).

For equal parity compare K=N/R and K+.8.
The log increase of Z is .4B/[K(K+.8)].
The lower correction at K+.8 adds at least
.54/K² in log by log(1+y)≥y/(1+y).
Together they exceed 2/K² since B≥3π/2.
Thus L(N+2)>U(N). All same-parity intervals
are disjoint.

For different parities each surviving
candidate differs from the true count by
a fraction below .0001. Indeed changing g
by at most two changes Rr by a fraction
below 2/39600, and each cut adds at most
.955 turns of uncertainty. Thus any two
candidate counts have ratio below 1.001
in either order. Yet a shared b would force
|Kx−B|≤4/K at both, impossible for B=2π
and B=3π/2 at such close frequencies.
Filtering by the intervals leaves just one.

## Verification

All 12 [collision examples](tests.csv) and
12 [controls](controls.csv) passed. Applying
the reader at the two intended waits gave
the two predicted counts in every case.
Removing the ripples separates the first
heights by more than .056/n^(3/2) in all
12 comparisons. The examples are existence
proofs. The programs do not locate the fixed
points or simulate millions of returns.

[The driver](slip.py) evaluates the harmonic
system at all four vertices of each box.
[The checker](check.py) uses secant bounds.
Both check the uniform estimates, index
selection, signs, floors, slopes and readouts.
For the prescribed targets x=u and x′=u+d
by identity. The slope is rational and its
rounding is exact.

The driver uses Machin's formula and a
decimal grid in units of 10⁻¹³⁰. The checker
uses the arctangents of 1/2 and 1/3 with
units of 2⁻⁴³⁰. Series tails are below one
grid unit and accumulated trims below 10⁸
units per function by the factorial bounds.
The tabulated counts are below 2·10¹².
Allowing 10⁴⁰ amplification covers squared
counter comparisons, determinants, angular
products and scaled height differences.
The guards of 10⁻⁶⁸ and 10⁻⁶⁴ cover these
errors. The tables use 40 places for heights
and 12 for slopes and scaled differences.

Run from this directory with standard Python.
The first command writes the tables. The
second checks them without writing.

    python3 -B slip.py
    python3 -B check.py --details
