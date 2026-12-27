# 548 · Many short readings cannot replace a long enough pilot

**No reader can guarantee recovery from
a pilot of sub-square-root span under
either of the two wait rules.** This is
a limit on those measurement protocols.
The proof lets the camera store every
peak in its pilot and change the decision
algorithm completely. It also lets the
reader use any rule on the pair.

The starting position is unknown. The
camera can choose the first or the second
peak near that position. A possible choice
on one wave rules out sending the same
start on another wave with a different
count. Over a small interval of brightness
values these restrictions force decisions
to alternate. Two paths across that interval
have lengths of opposite parity and the
same endpoint.

## What is limited

Keep either [539's timer](../539-adjacent/)
or [543's timer](../543-causal/). Keep the
smooth waves, continuous raw brightness
error n^(−3/2), gates from launch, unknown
first index H in the specified window and
accurate local counting. A history gives
the measured peak heights at offsets 0
through L. The selector may adaptively
sample any subset of this history. Its
entire input consists of these measured
heights and their local offsets. The
first gap fixes m as in the chosen timer.
Before seeing anything after L the camera
commits to i=0 or 1. Its entire message
is the two unchanged heights at i and m+i.

For every integer g≥0 set

    N=99495000·9ᵍ,    M=N−180,    L=floor(√N/300).

There is a failure to recover even the
count using only counts n in [N−180,N+180]
and their thirds. In particular the very
first example uses L=33, counting the start
as offset zero. The low wait there is
663,300 and the high wait is 1,989,900.
The proof gives a lower bound on span,
not a sharp threshold. Over this family
any uniform o(√n) limit on the largest
offset eventually lies below L for every
count involved. Together with [543's upper
bound](../543-causal/) this determines the
order of the worst required span for that
timer.

The conclusion concerns a guarantee on
every allowed input. It does not estimate
typical performance. Other wait policies,
earlier observations, an absolute index,
timing or within-swing data would need
separate arguments.

## Two kinds of history

Use R=5/2, T=πR/2, F=exp(−T/2). Represent a
height b by x=−2 log(b/F), so x corresponds
to the report exp[−(T+x)/2]. Define

    d=πR/M,    e=3πR/N.

At a position y consider the high history
y+l d and the low history y+l e for all
local offsets l=0,…,L. These are complete
lists of measured **coordinates**, which
specify complete lists of measured heights.
The high timer input is √(M/R), between
6308·3ᵍ and 6309·3ᵍ. The low timer input
is √[N/(3R)], between 3642·3ᵍ and 3643·3ᵍ.
For both timers the labels are therefore
g+1 and g. In both cases mₕ=663300·3ʰ.

At target x put α=−x/(πR) and require
1/120≤α≤1/68. We will realize

| Wave | Available histories at this target | Selected coordinate of interest |
| --- | --- | --- |
| High | High from x, high from x−d | x at offset 0 or 1 |
| Low | Low from x, low from x−e | x at offset 0 or 1 |

For each row the two histories are
adjacent windows of one possible list of
observations. If x is selected, the later
report can be **exactly the same** on both
waves. This construction works separately
for each target. It does not require a
single wave to realize the whole interval.

### Put the two target peaks at the same time

With ties rounded up set

    r=round(Nα/3),    q=round(r/(2α)),    n=6q,    J=3(q−r).

Then |q−N/6|≤1/(4α)+.5≤30.5. Both
q and N/6 are integers, so |n−N|≤180.
Also |nα−3r|≤3α. Choose the high launch
with winding n and the following ripple,
where y is physical distance from the camera.

    ψ(y)=β sin(y/R),    β=π(nα−3r)/cos(πα).

We have |β|<.14 and the first four physical
derivatives of ψ have magnitude ≤.056.
The product rule bounds the corresponding
derivatives of exp(iψ) by
.056+7·.056²+6·.056³+.056⁴<.25.

The high center phase at time t is

    Φ(t)=nt/R+β sin(t/R).

By construction Φ(T+x)=Jπ. On the low
wave divide the winding and ripple by
three. Its phase at **every time** is
Φ(t)/3, so both centers at the target
coincide. The original fields obey the
nonlinear wave equation. This identity is
about the phase centers in the peak bound.
The actual maxima need not be equal.

Denote the high center at index J+s by tₛ.
When s is divisible by three the low center
at index (J+s)/3 is exactly tₛ. When x is
sent the later index is J+m_(g+1) on the
high wave and J/3+m_g on the low wave.
Hence the same tₛ is used. Report
exp(−tₛ/2) on both. By [534's peak bound](../534-timing/README.md#peak-heights-through-time-45)
at winding w either true maximum differs
from this center damping by at most
2R²/w²<w^(−3/2). The pair of **reports**
coincides exactly, without quantization.

### Put the early readings inside the sensor budget

The required first coordinates lie in
[−.12,0]. For each wave all earlier centers
precede T by over .06, so the peak and gate
estimates also ensure the required start
precedes the first x>.019998. The preceding
center is later than 3.8. Since |Φ′−n/R|≤.25,
even the last low swing for the common
report finishes by

    T + πR·1989900/(99495000−181) + 6R/(99495000−180) < 4.5.

The g=0 term bounds all g because the wait
grows by three and N by nine. The pilot
finishes earlier.

Write P=M on high histories and P=N on
low histories. Use s from −1 through L on
the high wave and multiples of three from
−3 through 3L on the low wave. Prescribe
the synthetic coordinate x+πR s/P. As
t₀=T+x, the phase speed bound gives

    |tₛ−(T+x+πR s/P)| ≤ πR |s|·361/[P(n−.625)].

Indeed |n−P|≤360 and .25R=.625.
The absolute slope of exp(−t/2) is below
.075 at these times. Multiplying the
resulting brightness error by n^(3/2)
costs less than 214|s|/√N for nonzero s,
and zero at s=0. For example put ε=.000002.
The coefficient is bounded by
.075πR·361(1+ε)²/(1−ε)²<214.

Include the true peak correction and use
the proper sensor allowance on each wave.
On the low wave the coordinate contribution
is divided by 3√3>5. The total costs in
units of the respective allowances are
below

    high    [214(L+3)+13]/√N < 1,
    low     [214·3L/5+22]/√N < 1.

The correction terms use 2R²/√w at the
actual winding w. These inequalities already
hold with √N≥9974. An offset held constant
over each peak can give the prescribed
maximum. Join the offsets continuously
near the troughs as in 531. No particular
sensor randomness or independence is assumed.

## Why no selector and reader can always succeed

For each fixed list starting at y, the
decision is a single bit. Even a selector
which adaptively queries different local
offsets sees identical answers at every
step on identical lists. Thus a high
history starting at y has the same decision
when used in the construction at y or at
y+d. Likewise one low history is used at
both y and y+e. The launch generating the
list may differ between those constructions.

Define A(x) to be one if the high history
from x selects its first entry **or** the
one from x−d selects its second entry.
Define B(x) the same way on the low side,
using e. These indicate whether each
kind of history can send x.

* A(x) and B(x) cannot both be one for
  a correct reader. The construction at
  x would supply exactly the same pair
  with different counts.
* A(x) and A(x+d) cannot both be zero.
  The high history from x must select
  one of those entries. Likewise B(x)
  and B(x+e) cannot both be zero.

Consider the four points x,x+d,x+e,x+d+e
inside the permitted interval. The two
rows of spacing d each require at least
one A. The two columns of spacing e each
require at least one B. Four points must
hold four marks without overlap, so each
point gets exactly one and the marks must
alternate on rows and columns. In particular

    A(x+d)=A(x+e)=1−A(x).

This is a discrete argument. No continuity
or measurability of the decision is needed.

Start at x*=−πR/70 and take either of the
following paths.

| Step | Number of steps | Parity |
| --- | ---: | --- |
| d | M/180=552750·9ᵍ−1 | Odd |
| e | N/540=184250·9ᵍ | Even |

Each ends exactly at x*+πR/180. All four
points for each step are in the interval
because 1/70<1/68 and

    1/70−1/180−3/99495000 > 1/120.

The required final A is both the initial
value and its opposite. This contradiction
proves the claim. Even randomization with
probability-one success on every input
could not help. At fixed g only finitely
many wave and sensor choices are used.
One set of random coins would have to work
on all of them at once.

## Checks and ways the argument can fail

For g=0 the path lengths are 552,749 and
184,250. The [tests](tests.csv) include all
2,947,996 visits to the four corners along
those paths, counting duplicates, and 160
sampled visits for larger g. They check
the normalized phase residual and winding
bounds using integers. The [driver](pilot.py)
works forward using a common product
denominator and tests all Boolean mark
assignments. The [checker](check.py) walks
backwards in a reduced grid, reconstructs
the count shifts from remainders and tests
all choices of the four local selectors.
Both give the two alternating patterns.
The phase-center and error estimates for
all histories are analytic.

If M=N, then e=3d. A(x) given by the parity
of floor(x/d), with B=1−A, satisfies the
local constraints. A small allowed change
in the measured gap was essential to this
contradiction. This control tests the
logic alone.

At x*, q=35r, n=210r and β=0. The true
high center at offset l comes earlier
than the synthetic target by
πR(n−M)l/(Mn), where 75≤n−M≤285.
Both times lie between 3.8 and 3.84
through l=10L. The absolute damping slope
lies between .07 and .075. The positive
peak correction from 534 raises the actual
maximum by at most 2R²/n². These facts give
the [planned bounds](PLAN.md#controls).
Across the five [control counts](controls.csv)
the largest upper bound at L was .470228
sensor allowances and the smallest lower
bound at 10L was 1.636143. At that longer
span this particular synthetic history
fails for the specified launch. That is
not a guarantee of recovery at 10L.

    python run.py 548
    python -B experiments/548-pilot/check.py --details
