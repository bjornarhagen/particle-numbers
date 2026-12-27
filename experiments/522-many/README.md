# 522 · An early third peak corrects many count errors

**One camera can recover the starting count
despite 72 net errors in either direction
on each of two waits.** This works for every
n≥10⁷ with the same number of retained peaks,
nominal total wait and brightness tolerance
as [519](../519-split/). Change the place
of the middle measurement. At ten million
turns the first wait can be about 200
returns and the second about 40,000.

The number of errors that can be corrected
grows with n. In terms of the total nominal
wait m, it is at least floor(.362√m).
For the specific rule below we prove the
sharp limiting coefficient

    c₀=(√3−1)/2 ≈ .3660254.

Every fixed nonnegative coefficient below
c₀ works from a sufficiently large count.
At c₀ itself, different counts can produce
the **same three heights** at arbitrarily
large counts. The construction uses a small
angle ripple and permitted sensor errors.

## How to use the three heights

Follow [the plan](PLAN.md). Observe from
launch at the quarter-lap marker F=exp(−5π/8).
Keep the second peak b₀ below the mark,
meaning the peak immediately after the first
one strictly below it. Compute

    m=floor(20√[π/(1−b₀/F)]),    q=floor(√m).

Save b₁ after q local counter increments
and b₂ after a further m−q. Use the identical
stored b₀ at the detector and reader. Only
the three heights reach the reader.

Each missed increment adds a return to the
wait and each extra increment subtracts one.
We bound the **net** error separately on each
part. We assume the selection of b₀ is
correct and all three heights measure genuine
peaks in order, each with error ≤1/n^(3/2).
We recover how many returns elapsed in each
part. The locations of the mistakes and any
canceling pairs remain unknown.

Write xᵢ=−2 log(bᵢ/F). The ratio of the
two changes estimates the ratio of the two
actual waits. The long part tells us their
scale with small relative error. Use it
first to estimate the short wait. Round to
an integer. Now the short wait is known
exactly, so use it to measure the long one.

    U = (x₁−x₀)/(x₂−x₁)
    a = round((m−q)U)
    b = round(a/U)
    r = π(a+b)/(x₂−x₀).

Use x₀,r in [515's count test](../515-stride/PLAN.md#prediction).
The net errors are a−q and b−(m−q).

For instance, [the first test](tests.csv)
asked for 199 returns then 39,795. Both
parts missed 72 increments.

| Part | Actual returns | Estimate before rounding |
| --- | ---: | ---: |
| Short | 271 | 270.50953 |
| Long | 39,867 | 39,867.15296 |

The first rounding is close. A slightly
larger miss can be hard to distinguish
from a different frequency.

## Why the rounding works

Let k=n/R, R=5/2, M=√m, w=a+b and c=.362.
Use |e₁|,|e₂|≤cM for a=q+e₁ and b=m−q+e₂.
From [515](../515-stride/README.md#find-the-second-low-return)
we know 1.568<k(1−b₀/F)<3.145. Squaring
the expression before the floor gives

    19.98√k < m < 28.32√k.

Indeed m>√(400πk/3.145)−1 and k≥4·10⁶.
So M>199 and cM>72. Since |w−m|≤2cM,

    19.90√k < w < 28.44√k.

This is inside (3) of [519](../519-split/README.md#bound-the-reading-error).
The center and log bounds there apply,
as does the final count recovery once w
is known. It remains to find a and b.

### Error in the measured ratio

Define the small displacement h by

    a+h=w (x₁−x₀)/(x₂−x₀),    U=(a+h)/(b−h).

Let τ be the time between the outer phase
centers. As in [519's interpolation](../519-split/README.md#locate-the-increment),

    τ ≤ 28.44π / [√k(1−.25/k)],
    |h| ≤ [7.56/√k+τ²/(32(1−.25/k))]/3.14 < 2.45/√k.

The first term is the combined log error.
The second bounds the effect of phase
curvature. The final estimate follows by
using k≥4·10⁶ after multiplying by √k.

### The two errors before rounding

Using the true a in the second line,

    (m−q)U−a = [−a e₂+(m+e₁)h]/(b−h),
    a/U−b    = −w h/(a+h).

Use H=2.45/2000, so |h|<H. Since
(1−c)M−1<a≤(1+c)M and b≥m−(1+c)M,
the absolute first error is bounded by

    [c(1+c)+(1+c/199)H] / [1−(1+c)/199−H/199²] < .499.

For the second use M/√k<√(28.32/2000)<.119.
The absolute error is bounded by

    (1+2c/199)·2.45·.119 / [1−c−(1+H)/199] < .47.

Both waits round correctly. For any fixed
0≤c<c₀ the same bounds on w hold eventually
because |w−m|/m tends to zero uniformly.
As M tends to infinity, the first error
has upper bound c(1+c)+o(1). The second
is O(M/√k) and tends to zero. Solving
c(1+c)=1/2 gives c₀.

## Why no reader can reach c₀

The hard cases are two pairs of waits with
**exactly the same ratio**. One more return
on the short part can disguise many returns
on the long part. To prove ambiguity we also
need the very same three measured heights,
including b₀, which fixes the requested waits.

### Two pairs sharing a ratio

For any integer t≥100 let

    u=floor(√3 t−.5),    A=2t+u,
    q=t+u+1,             m=A(2t+1)+1.

Then m−q²=3t²−u(u+1) lies strictly between
0 and 2q+1 because u+.5≤√3 t<u+1.5.
Also m>(1+√3)²t², using u>√3 t−1.5.
Thus q=floor√m and t<c₀√m. Use these waits.

| Actual first | Actual second | Net errors |
| ---: | ---: | --- |
| A | 2At | t−1 and −t |
| A+1 | 2(A+1)t | t and t |

The largest absolute net error is t, and
t/√m tends to c₀. Both pairs are allowed
even at c=c₀.

### Make b₀ choose m

Take N the nearest multiple of 2(A+1) to
(m+.5)²/160, breaking ties upward, and
n=NA/(A+1). Both are even. Put K=N/R
in the construction below, and k=n/R.
Use b₀=F exp(−π/K). The square of the raw
wait before flooring is

    400π/(1−exp(−π/K)),

between 160N and 160N+400π since
z/(1+z)≤1−exp(−z)≤z for z≥0.
Now |160N−(m+.5)²|≤160(A+1)<640t and
640t+400π<7t²<m. The required floor m
follows. Both counts exceed ten million.
In particular K>m²/400≥3500² and k>.9971K.

### Match all three reports

Choose no angle error at N and use
ψ(θ)=α sin θ at n, with α=2π/(A+1).
This amplitude is below .023. The first
four physical derivatives of ψ are each
bounded by .01. Even at fourth order the
triangle bound for the corresponding unit
phase is at most

    .01+7·.01²+6·.01³+.01⁴ < .25.

At both counts the peak indexed by half
the count is high. Its center is at or
before T since the added phase there is
nonnegative, and the true peak is brighter
than its center envelope by [510](../510-quarter/README.md#a-smaller-error-through-time-four).
The next center is more than 3/K after T,
so its peak is low. Use true readings until
the second low.

At N, for j=0,1,2t+1, take the peak with
index N/2+2+j(A+1). Its center is at T+y,

    y=π[2+j(A+1)]/K.

Give both launches the report F exp(−y/2).
At n the corresponding peak has index
n/2+2+jA. Because ky+α=π(2+jA), the phase
at time T+y misses the desired value by
only α[cos(y/R)−1]. The sine ripple supplies
the same small adjustment at all three
peaks to first order. The center therefore
lies within

    β=π y²/[(A+1)R²(k−.25)]

of T+y. For the latest peak the numerator
of y/π is m+2t+2≤1.003m before division
by K. So y<64/√K. All required swings end
before time four.

The envelope has slope bounded by 1/2
in magnitude. By the refined peak estimate
the difference between each report and
its true peak is at most 2/k²+β/2 on both
launches. Since k−.25>.997K and A+1≥371,

    N^(3/2)(2/k²+β/2)
      ≤ 4[2/.997²+π·64²/(2·371·R²·.997)]/3500
      < .006.

Both launches therefore admit the common
reports. Apply constant offsets through
the relevant peaks, connected continuously
at low brightness. The first recorded
height sets exactly the same m and q.
The later heights cannot distinguish the
two counts.

### A smaller example near the count floor

The extra [control](controls.csv) with t=74
also works. Here u=127, A=275, q=202,
m=40,976 and the long nominal wait is
40,774. The counts and their actual waits
are

| Count | Short | Long | Net errors |
| ---: | ---: | ---: | --- |
| 10,456,050 | 275 | 40,700 | +73 and −74 |
| 10,494,072 | 276 | 40,848 | +74 and +74 |

The common first height still selects m,
as m²=1,679,032,576 and

    m² < 160N=1,679,051,520 < 160N+400π < (m+1)².

The same amplitude and crossing checks
apply. Using the actual k,K,A and last y
gives N^(3/2)(2/k²+β/2)<.010899. Here
74/√m≈.36557, below c₀. This illustrates
why the result for c<c₀ needs a count
floor that can depend on c.

## A deduction after the tests for an earlier reading

If the first nominal wait is changed to
q=floor(√m/2), the same two rounding steps
work for **each fixed 0≤c<1/2** and all
sufficiently large counts, with |eᵢ|≤c√m.
Write M=√m as before. We still have
w=m+O(M) and |h|<2.45/√k eventually.
Now

    (.5−c)M−1 < a ≤ (.5+c)M,    b=m+O(M).

In the first rounding error the numerator
has magnitude at most c(.5+c)m+o(m) and
the denominator is m+o(m). Thus the error
is eventually below .5. In the second,
w|h|=O(m/√k)=O(1) and a+h tends to infinity.
This error tends to zero. The final count
argument uses only the total w and both
outer heights, so it still applies.

The finite guarantee of 72 and the limiting
coefficient c₀ proved above are specific
to q=floor(√m). This deduction gives no
finite count floor. See [523](../523-ceiling/)
for the matching upper bound across choices
of q.

## Verification

[All 400 cases](tests.csv) recovered both
waits and the count. The tested integer
limits ranged from 72 to 265. The largest
errors before rounding were below .496985
for the short wait and .364775 for the long
one. All five [common triples](controls.csv)
passed, including t=74.

The driver constructs reports as specified
in the [plan](PLAN.md#checks). The checker
brackets the true centers on both launches.
For the common reports it checks the center
equations at y±2β on the lower count and
y±β on the higher. These wider brackets
also certify feasibility by the peak bounds.
The sharper reported costs follow from
the analytic inequalities above. These
tests are constructed measurements of the
smooth waves, without numerical evolution
through the full sequence of returns.

Both programs follow the [precision rules
of 515](../515-stride/README.md#verification).
They use 115 decimal digits and a 390-bit
binary grid respectively, with guards of
at least 10⁻⁵⁵. The positive rows have log
gaps above 10⁻⁷. The controls extend to
counts below 4·10¹⁹. Their smallest
deficit 1−b₀/F exceeds 10⁻¹⁹. Even the
squared nominal wait calculation amplifies
absolute errors by less than 10⁴³ and the
cost calculation by less than 10³². With
primitive errors below 10⁻¹⁰⁴ these fit the
guards. Integer floors of square roots at
possible equality use integer arithmetic.
For display, heights are rounded down in
units of 10⁻⁴⁰.

    python run.py 522
    python -B experiments/522-many/check.py --details
