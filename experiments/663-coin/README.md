# 663 · A random update can save a memory state

**A bit with a fresh coin can
beat every deterministic bit on
this task.** At 2% switching the
proposed rule wins about 1.64
extra predictions per 10,000
in the long run. At 10% it loses
about 9.38. These are exact model
averages expressed in rounded
units. Many short runs would
hide the effect.

The bit stores a sample of the
recent run of evens. A single
even rarely sets it. A long run
gives several chances, and the
next odd clears it. Longer runs
favor one of the two hidden laws
enough to change the best guess.
The coin supplies no information
about the law by itself.

## What went in

Keep [660](../660-counter/)'s
task. Start equally likely in A
or B. After each query the law
flips independently with fixed
probability r between 0 and .5.
Each query draws s uniformly
from −1,0,+1 and independently
draws q according to the current
law. Fresh draws have no other
dependence on history.

    q    −2 −1  0 +1 +2     divide by 40
    A     1 16  6 16  1
    B     4  4 24  4  4

We observe d=s−q. Predict s using
the bit as it stood **before**
this observation. Only parity
can enter the memory update.
The proposed program starts with
bit=false and uses p=1/32.

    prediction = sign(d)
    if bit and abs(d) == 1: prediction = 0
    if bit and d == 0:      prediction = +1
    if odd(d):              bit = false
    else if fresh_coin(p):  bit = true
    # Otherwise keep the existing bit.

Call the default prediction low
and the true-bit policy high.
We average expected accuracy over
time, with no credit for knowing
the hidden law or the label.

## Reproduction and two ways to fail

All three proposed long-run
fractions in the [plan](PLAN.md)
matched. At r=.02 the true bit
has A-to-B odds **233/113**.

| Switch rate | Long-run accuracy | First 128 mean | First 512 mean |
|---|---:|---:|---:|
| 0 | 46001/78792 | .58378896 | .58381847 |
| .02 | 24913/42696 | .58346800 | .58348996 |
| .03 | 2437447/4178424 | .58331653 | .58333506 |
| .10 | 68951/118392 | .58239684 | .58239604 |
| .50 | 51/88 | .57960285 | .57955980 |

1. The first query uses low and
   earns 7/12 on average. At 3%
   switching the 128-query mean
   is **below** that baseline
   despite a positive long-run
   gain. The effect needs time
   to repay startup losses.
2. At 10% even the long-run
   score falls below 7/12. At
   50% the next law is independent
   of the memory. Persisting with
   high when the evidence no
   longer suffices costs accuracy.

These are expectations from an
initially false bit. At r=0 the
long-run fractions still average
over the equally likely fixed
laws. A single stream stays in
the same law forever.

## When is it worth switching predictions?

The chance of even d is 3/5 in
A and 2/5 in B. Counting correct
answers among 120 equally weighted
units per law gives

| Policy | A | B |
|---|---:|---:|
| Low | 52 | 88 |
| High | 82 | 28 |

At d=±1, replacing sign d by 0
gains 10 in A and loses 20 in B.
The remaining answer has mass
1 in A and 4 in B and never
improves on these choices. At
d=0 replacing 0 by either sign
gives the same trade. At |d|≥2
sign d is optimal in both laws.
Consequently an optimal policy
uses high precisely when A has
more than twice the weight of B,
with either policy allowed at
equality.

Let a,b be the probabilities
of a true bit given the current
law A,B respectively in the
long-run average. Baseline low
gets 7/12. Playing high only
when true adds

    (30a−60b)/240 = (a−2b)/8.

The restricted output that adds
.75 to d before cuts at ±.5
when true changes only two of
the three answers. It earns
(a−2b)/12, with the same sign.

## Exact behavior of the proposed family

The column v=(a,b) of conditional
probabilities evolves by

    U = [ 3(1−r)   2r     ] / 5
        [ 3r       2(1−r) ]
    v_next = U [p 1 + (1−p)v]

where 1 is a column of ones.
The law is equally likely A or B
at every step, so conditioning
on the new law still gives
probabilities 1−r,r for the same
and different previous law. At
stationarity direct solution gives

    C = 6+13r       E = 13−r
    A = 1−27r       B = 6(1−2r)
    L = C + E p + B p²
    a = p(9+7r+B p)/L
    b = p(4+17r+B p)/L
    a−2b = p(A−B p)/L.

Here A,B in formulas are scalar
coefficients. At p=1/32 a gain
requires exactly r<13/426, about
3.052%. For a tunable coin the
range is r<1/27 and 0<p<A/B.
The derivative of a−2b has the
sign of

    AC − 2BC p − B(A+E)p².

For A>0 this decreases through
zero once inside the useful
interval. The maximizing p is

    AC / (BC + √(B²C² + AC B(A+E))).

For A≤0 simply keep the bit
false. The [optima](controls.csv)
include these examples.

| r | Best p | Best accuracy |
|---|---:|---:|
| 0 | .076505 | .58406926 |
| .02 | .038352 | .58350273 |
| .03 | .016562 | .58336360 |
| .035 | .004904 | .58333593 |
| 1/27 and above | 0 | 7/12 |

No single positive p in this
family covers all r below 1/27.
If only an upper bound below
that cutoff is known, choosing
p inside the interval at the
upper bound works throughout,
since A/B decreases with r.
Taking p extremely small makes
the useful bit extremely rare.

## Why no randomized bit can do better

Allow every fixed parity update
using fresh randomness independent
of the past and of the stream.
Write its four transition chances
as

| Move | Even | Odd |
|---|---:|---:|
| False to true | x | y |
| True to false | z | w |

Output may depend on the old bit
and full d. Even if the answer is
randomized it cannot improve on
the larger conditional reward.
It has no effect on the stream.
The two state margins a−2b and
(1−a)−2(1−b) sum to −1. At most
one can be positive. Rename that
state true when seeking a gain.

For r<.5 put λ=r/(1−2r). False
to true probabilities under A,B
are α=(3x+2y)/5, α′=(2x+3y)/5.
True to false probabilities β,β′
use the same formulas with z,w.
In stationarity, undoing the law
flip gives the net inflow to true
under each law. The inverse of
the two-law mixing matrix has
diagonal 1+λ and off-diagonal −λ.
Hence

    α(1−a)−βa = λ(a−b) = β′b−α′(1−b).

Solving these two equations gives
a−2b=N/D with

    N = xw−6xz−14yz−6yw
        −6x²−13xy−6y²−25λ(x+y)
    D = 6(x+z)²+13(x+z)(y+w)+6(y+w)²
        +25λ(x+y+z+w).

Any positive gain requires x,w
positive. Removing either positive
y or z strictly raises N and
lowers D. Set y=z=0. Now x/w
must lie in (0,1/6). Call this
ratio p and divide by w² to get

    N/D = p(1−6p−25λ/w)
          /[6+13p+6p²+25λ(p+1)/w].

If λ>0, increasing w to 1 at
fixed ratio strictly improves
every positive value. If λ=0,
all scales w>0 at the same ratio
give the same result. Taking
w=1 gives exactly the proposed
family. This proves optimality
and the strict cutoff **1/27**
over the whole class. At higher
rates the low answer always
attains the baseline.

### Boundary cases

At r=.5 the law is independent
of past observations. For lower
rates both parities have positive
chance under either law. A bit
that can change only one way
eventually gets stuck. If all
transition probabilities are
zero, D=0 and the independent
initial bit stays unchanged.
Neither case can help. With both
directions possible and r>0
the joint chain is irreducible.
Time averages give the stationary
weights even for periodic updates.
At r=0 each permanent law gives
its own irreducible bit chain.
The equations apply separately
to their time averages.

## What the comparison costs

Counting all evens since the last
odd with a deterministic bit
means remembering only the last
parity. It fails even at zero
switching. [662](../662-cutoff/)
rules out every deterministic bit
for this task. With three states
the deterministic two-even counter
already succeeds up to about
4.696% switching. In contrast a
random bit reaches only about
3.704%. A one-time lottery over
deterministic bits cannot help.
Its expected reward is an average
of deterministic rewards.

The random bit needs independent
coin draws. For p=1/32, request
five independent fair bits on
an even when false and set true
only for five heads. Checking
sequentially until the first tail
costs 31/16 bits on average per
request. The draw logic, timing,
fresh random source, parity test
and answer table all cost extra.
The continuous optimum assumes
arbitrarily precise probabilities.
A stored generator seed or phase
can itself add memory. This
calculation proves no hardware
or energy saving.

An external digital reader can
obtain d by rounding on the
limited grids in [659](../659-enclosure/).
Here d is supplied exactly. The
coin and the designed rule are
external to the wave equations.

## Verification

Run `python3 coin.py` then
`python3 check.py --details`
in this directory with assertions
enabled. A preflight caught an
omitted p=1/2 in the driver before
any trials. The full plan ran.

The driver evaluates the formula,
iterates the two conditional
probabilities for startup, and
brackets the best probability
and score by derivative and
quadratic discriminant signs.
The checker rebuilds every d,s
weight from q. It evolves the
four joint states for startup,
solves the conditional equations
directly for stationary weights
and reconstructs numerator and
denominator quadratics from three
probability settings to bound
the optimum independently.

All 64 [tests](tests.csv), eight
optima and 19,208 comparisons of
randomized transitions agreed
exactly at the recorded units.
At 3.5% the entire finite grid
missed a positive gain available
with a smaller p. That failure
shows why the continuous proof
matters. The grid alone could
have suggested a false cutoff.

[Topic guide](../../FORGETTING.md) · [Sources and methods](../../SOURCES.md#study-663)
