# 562 · Choose the start after half the wait

**A single pilot halfway through the
wait suffices.** The camera can discard
one of the two possible starting heights
at that point. It never inspects the
unchosen endpoint. The reader still gets
just two unchanged heights and learns
the count, index of the chosen peak and
wait label.

We keep [543's timer and sensor model](../543-causal/),
including smooth ripples, n≥10⁷,
continuous brightness error ≤n^(−3/2),
an unknown start in the same window, and
accurate local counting. The camera stores
three heights until commitment and uses
exact arithmetic. We change both the
selector and reader. The full wait m is
unchanged. Only the deadline for choosing
moves, from .99m to .5m. [548](../548-pilot/)
still rules out a pilot of sub-square-root
span for this timer. The best constant
remains open.

## The two changes that matter

1. Predict the final gap using **both**
   starting heights. Whichever start we
   choose, its measurement error cancels
   from the comparison to the actual
   gap, apart from a tiny correction
   in the estimated period.
2. Resolve a tie by the parity of
   **count plus index** for the larger
   label. This forces a competing count
   to obey one particular direction of
   the phase inequality in [512](../512-window/).
   That direction has more room late in
   the wave, precisely where predicting
   from an earlier peak can cost more.

Use the [full rule](PLAN.md#reader). Let
R=5/2, T=πR/2, k=n/R, K=4·10⁶,
λ=1.2772585 and xₗ=−2 log(bₗ/exp(−T/2)).
The first peak has absolute index H.
A trial at the reader specifies a label
h, count N and absolute index I. For
a start x and measured gap D define

    s=πmₕ/D,     e=s−N/R,    p=sx+π(N/2−I),
    d=max(0,x+D/2),         J=p−(λ+d)e.

## Starting bounds

Let j be the true label set from the
adjacent gap by 543. Write

    m=663300·3ʲ,     L=m/2,    U=πm/k,    V=m/√k,
    Dᵢ=xₘ₊ᵢ−xᵢ,     rᵢ=πm/Dᵢ   for i=0,1.

By [543](../543-causal/README.md#guarantees-for-the-true-label),
161<V<486, U<.523, |rᵢ−k|<.35,
and −.12≤xᵢ≤.02 for either start.
When j≥1 we have √k>4098.5 and
U,Dᵢ<.373. The correct triple passes
the original tests. At most one triple
passes at a given label and only adjacent
labels can both survive. All observations
finish by time 4.5.

For the phase centers tₗ define
aₗ=xₗ−(tₗ−T). As in 543,
|aₗ|≤4.84/(k√k)≤η<10⁻⁹, with
η=4.84/(K√K). Use a sharper bound

    |aₗ| k√k < 3.65+2.2u

with u=0 at both starts, U/2 at L
and U at either endpoint. Indeed the
centers are no later than T+.020002+u
by their spacing bound π/(k−.25).
For z=.001+exp[(T+.020002+u)/2]/3.95
the log error costs at most
2z/(1−z/(K√K)). Convexity and the
values at u=0,.524 suffice.

## Why the extra reader cut admits the truth

Suppose the conditional test applies to
the true candidate, so j≥1 and
m/√s≥278.5 with s=rᵢ. Then V>278.
Write t=tᵢ, τ=tₘ₊ᵢ−t and b=t+τ/2.
The higher label here implies D=Dᵢ<.373.
Put f=Δ′ for the derivative of the extra
phase. By [512's bounds](../512-window/README.md#three-derivative-inequalities)
|f|,|f′|≤.25 and |f″|≤17/64.

The true mean speed πm/τ equals k
plus the average of f on the interval.
The speed measurement error is at most

    (7.30+2.2·.374)(1+.25/K)/(3.14·278) < .00932,

using D>3.14m/k. Hence |e|<.26
and averaging a Taylor expansion gives

    |e−f(b)| < .00932+17τ²/1536.

For x=xᵢ put z=T+d. Apply the direct
inequality from [512](../512-window/README.md#a-bound-that-uses-the-slope)
at z to obtain

    |Δ(z)+λf(z)| < .84077−d/4.

This uses equation (1) there alone. Its
proof needs room for the kernel from
z−1.28 to z+2.68 inside [0,2T], and a
remaining tail of nonnegative length.
Both hold here since 0≤d<.207. The
narrower marker range for 512's final
count recovery is immaterial to (1).

The center identity gives

    J=−Δ(t)−(λ+d−x)e+k aᵢ.

Set M=max(0,.12−D/2). Since |z−b|≤M+η,
replacing f by f(b) in the integral
from t to z costs at most τ²/32+(M+η)²/8.
Replacing f(z) by f(b) costs at most
(M+η)/4. Also z−t=d−x+aᵢ and
0<λ+d−x<1.464. Therefore

    |J|+d/4 < .84077 + (k+.25)|aᵢ|
              + 1.464(.00932+17τ²/1536)
              + τ²/32 + (M+η)²/8 + λ(M+η)/4
            < .8554+.048D²+.335M = A(D).

Use |τ−D|≤2η and |aᵢ|k≤3.65/4098.5
in the last step. This proves both extra
cuts, including at their activation
threshold.

## Branch 1 covers any shorter competitor

Take q=πL/(x_L−x₀). Since L/√k>80
the pilot gap exceeds 3.14L/k. Its
measured speed differs from the true
mean by less than 9.68(1+.25/K)/(3.14·80)
<.04. So |q−k|<.29 and |q−rᵢ|<1.

The branch test is j≥1 and
q−1<3(uⱼ+2)², with u from the [plan](PLAN.md).
If it fails, a shorter label is impossible.
If it passes, a longer label is impossible
since 3(uⱼ+2)²+2<(uⱼ₊₁−2)²/3.

In this branch j≥1, so both pilot
readings have scaled error below 4.42
by 543 and the center span is below
.373/2. As in the 543 speed proof the
average distance from T on the pilot
interval is at most .12+η. Thus

    |q−k−f(T)| < 8.84(1+.25/K)/(3.14·80)+(.12+η)/4 < .066.

Taylor expansion at T gives

    |q x₀+π(n/2−H)+Δ(T)|
         < 4.42·1.000001/4098.5+.066(.12+η)+(.12+η)²/8
         < .011.

The joint score is below
.84077+.066λ+.011<.96. As in 543
this and |q−k|<.31 give a unique count
and index. Choosing i=(H+n) mod 2
makes the true candidate win even
against a shorter label.

## A common estimate for the two futures

In branch 2 compute

    D★=2x_L−x₀−x₁+π/q,    Q=πm/D★.

First |Q−k|<.31. Indeed D★ differs
from πm/q by π/q−(x₁−x₀), bounded by

    .54π/(k−.29)²+7.56/(k√k).

Here use |q−k|<.29 and [531's adjacent
spacing](../531-pilot/README.md#the-window-and-the-wait).
This change divided by πm/q is below
.016/k. Invert to get the claimed bound.
In particular |D★−U|,|Dᵢ−U|<10⁻⁷.

Expand the gap difference as

    Dᵢ−D★ = tₘ−2t_L+t₀
           + (tₘ₊ᵢ−tₘ+t₁₋ᵢ−t₀−π/q)
           + aₘ₊ᵢ−2a_L+a₁₋ᵢ.

The first term costs at most
π²m²/[16(k−.25)³]. In fact the inverse
phase t as a function of real return
index has second derivative bounded
by π²/[4(k−.25)³]. Apply twice the
fundamental theorem of calculus on two
intervals of length m/2. The parenthesis
compares a single adjacent interval
with π/q and costs ≤.54π/(k−.29)².
The remaining terms cost at most
(14.60+4.4U)/(k√k), for either i.

Multiply by Qrᵢ/(πm) to obtain

    |rᵢ−Q| < E(U) = U/16+.000002+(14.601+4.4U)/(3.14v),
    v = 161 for U≤.123,     v=459√U for U>.123.

Here V≥v since V²=Um/π. The inflation
factor (1+.35/K)²/(1−.29/K)³ is below
1.000001. The constant .000002 covers
the adjacent interval contribution and
the inflation of U/16.

For U≤.374 the two estimates below hold,
where Z=max(0,U/2−.12).

    E(U)<.042,
    A(U)+3E(U)(λ+.12+Z)−.45Z+.00001
       < π/4+.2λ−.006.                                         (1)

Check both sides of .123. The first
formula for E is linear. The second is
convex since 3·14.601>4.4U. For the
second inequality use convexity on
[0,.123] and [.123,.24] separately.
On [.24,.374] replace E by .042 to
obtain another convex upper bound.
The checker uses lower bounds 160.9,
224 and 280 on 459√U at the three
positive endpoints respectively.

## Why a possible longer winner cannot defeat the choice

Any longer winner at offset i would
have label j+1, speed sᵢ=3rᵢ, count N
and index I with N+I even. Necessarily
Dᵢ<.373 and U<.374. Also

    3m/√sᵢ=√3 m/√rᵢ>278.5,

so the extra directed test applies.
Compare this possible answer to the
common warning calculation using

    P=3Q,     d★=max(0,x₀+D★/2),
    J★(N,B)=Px₀+π(N/2−B)−(λ+d★)(P−N/R),
    C=π/4+.2(λ+d★).

First |P−N/R|<.26+3·.042<.387.
Next the actual J at the longer label
satisfies |J|<A(Dᵢ)−dᵢ/4 where
dᵢ=max(0,xᵢ+Dᵢ/2). In the transfer to
J★(N,I−3i) the changes are

    (P−sᵢ)(x₀−λ−d★),
    3iπ−sᵢ(xᵢ−x₀),
    (dᵢ−d★)(sᵢ−N/R).

The middle term vanishes at i=0.
At i=1 the adjacent gap bound gives

    |3π−3r₁(x₁−x₀)|
        < 3·.60π/(K−.25)+3·7.56·1.000001/2000
        < .01135.

Use |dᵢ−d★|<.000002 by the gap
bounds and x₁−x₀<3.15/k. Also
|A(Dᵢ)−A(U)|<.000001,
λ+d★−x₀≤λ+.12+Z+.000001
and d★≥Z−.000001. Thus

    |J★(N,I−3i)|−.2d★
       < A(U)+3E(U)(λ+.12+Z)−.45Z+.00001+i·.01135.

By (1), |J★(N,I−3i)|<C−.006+i·.01135.
At i=0 this is exactly the angular
requirement for a warning. If no warning
appears, the first start is safe.

Suppose a warning appears for N₀,B₀,
so N₀+B₀ is even. A longer winner at
i=1 would give N₁,B₁ with B₁=I−3,
so N₁+B₁ is odd. Both lie within .387
in frequency of the same P. The counts
can differ by at most one. If equal,
the indices differ by an odd integer,
so the two J★ values differ by at least π.
If the counts are neighbors, the indices
differ by an even integer. The difference
in J★ then has magnitude at least

    π/2+.4(λ+d★) = 2C,

since this quantity is below π and the
indices can subtract only multiples of 2π.
But the sum of the two absolute values
is below 2C−.012+.01135. This is a
contradiction in both cases. Choosing
the second start is safe even when the
warning would have been unnecessary.
The argument uses only the common three
readings before commitment. It does not
couple the two possible endpoint errors.

## Checks

All [2,560 trials](tests.csv) recovered
the correct label, count and index. Among
the 1,280 distinct prefixes branch 1 chose
the first start 240 times and the second
320 times. Branch 2 chose each 360 times.
Of the transmitted pairs, 1,590 admitted
two labels. Swapping opposite start errors
changed the wait in every planned test
at a switching count.

The [20 controls](controls.csv) retain
the exact forced collisions from 543.
The higher count is even and at the
shared pair the higher frequency error
and angular residual both vanish. The
new tie rule therefore behaves exactly
as in 543 at the collision. The
extrapolated gap equals the true gap
for these pure center reports, so the
warning selects the second start on
the lower wave exactly when a=0.
The higher wave selects it when a=1.
Every control agreed.

Before generating the tables a separate
edge check exposed a type error at d=0.
Integer zero divided by four produced
a binary float that the decimal code
could not add. Both implementations now
keep a zero of the appropriate arithmetic
type. The selection rule is unchanged.

The [driver](early.py) and [checker](check.py)
use [539's independent computations](../539-adjacent/README.md#checks)
with the same guards. The driver uses
145-digit decimals. The checker uses
rational comparisons and a 470-bit grid
for wave generation. It checks peak
feasibility, looks for warnings directly
on the correct index parity, and tries
both possible starts after reconstructing
the choice. The trials exercise allowed
reports. The proof establishes the
guarantee. We have no evidence here that
every change to 543 is necessary.

    python run.py 562
    python -B experiments/562-early/check.py --details

## Additional boundary checks

After the [plan](PLAN.md), we tested
the same noise signs just inside the
time window and near timer thresholds,
the branch transition, the extra angular
test and the counts from [548](../548-pilot/).
This stresses the reader on cases chosen
from the proof. It is a supplementary
test, separate from the saved tables.
The decimal driver and the independent
checker both recovered every count,
label and selected index. The second
start was used 4,560 times and the
reader had two candidates 7,324 times.

To replay from the root with Python,
run the following with assertions enabled.

```python
from fractions import Fraction as Q
from itertools import product
from math import floor
from runpy import run_path

ops = run_path("experiments/562-early/check.py")
pi, R = ops["PI"], ops["R"]
m = lambda j: 663300*3**j
u = lambda j: 4110*3**(j-1)-10
bases = [pi*R*m(0)/Q(s) for s in (".123", ".24")]
bases += [R*u(j)**2 for j in (1, 2, 4)]
bases += [3*R*(u(j)+2)**2 for j in (1, 3)]
bases += [R*(m(j)/Q("278.5"))**2 for j in (1, 2, 4)]
bases += [99495000, 33165000]

total = second = ambiguous = 0
for base, shift, case, x in product(
    bases, (-1, 0, 1), range(5), ("-.11999", "-.05997", ".01999")
):
    n = floor(base) + shift
    H = floor(Q(n+1, 2) + n*Q(x)/(R*pi))
    for signs in product((-1, 1), repeat=3):
        saved = ops["prefix"](n, case, H, *signs)
        i = saved[0][-1]
        for end in (-1, 1):
            out = ops["response"](n, case, H, saved, end)
            total += 1
            second += i
            ambiguous += (out[i][2] == 2)
print(total, second, ambiguous)
assert (total, second, ambiguous) == (8640, 4560, 7324)
```
