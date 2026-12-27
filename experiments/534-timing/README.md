# 534 · Choose the last peak after learning the count

**Two unaltered heights can carry the count**
when the phase slope during the wait is
small enough. This works for all n≥10⁷ with
no ceiling, continuous raw brightness errors
up to n^(−3/2) and any first peak in
[531's window](../531-pilot/). The extra
condition here is

    |RΔ′(t)| ≤ .05 for T−.121 ≤ t ≤ 4.5,

with R=5/2 and T=πR/2. This includes pure
waves and some rippled ones. The same result
holds if this bound applies just to R times
the average slope between the two selected
phase centers.

The camera first uses 531 internally to
learn n. It chooses a later peak based on
that count and sends the original first
height and this last height. The reader
receives no bit, timing, index or other
height. The extra temporary measurements,
longer observation and restricted slope
matter. See [535](../535-limits/) for an
obstruction on the larger class of waves.

## The rule

Use F=exp(−T/2) and x(b)=−2 log(b/F).
Observe from launch with 531's gates and
choose any eligible first maximum b₀,
with −.12≤x(b₀)≤.02. Complete 531, using
the next peak and a temporary peak m
returns after b₀. The result is n.

Let A=40000. For positive integer q write
q=pA+j, with 0≤j<A. Set

    z_q = p+.16+.52j/A+.16 1{j≥A/2}.

Choose the unique q with

    q z_q ≤ n < (q+1) z_{q+1}.                               (1)

Count q−m more genuine returns and save
the last height b. As in 531 all local
counts are accurate, and calculations use
the same exact stored values.

From b₀,b compute

    X = πR/[x(b)−x(b₀)].

Return the unique N≥10⁷ and q satisfying
(1) with N in place of n and

    |q X−N| < .075.                                           (2)

Round N/2+N x(b₀)/(πR) for the index of
b₀, by [531](../531-pilot/README.md#count-and-absolute-index).

## Why the thresholds avoid ambiguity

The quantity X estimates n/q. If two waits
fit, multiplying X by their difference must
come close to an integer. We arrange that
overlap happens only at values of X that
make this impossible.

The z_q increase by at least .52/A, stay
within .16 of q/A and have fractional part
in [.16,.42) or [.58,.84). In particular
q z_q increases to infinity. Since the
threshold at 600000 is below 10⁷, any
candidate has q≥600000.

By (1) and (2),

    z_q−.005/A < X < z_{q+1}+1.016/A.                        (3)

Indeed the lower allowance is at most
.075/q. The upper is at most
(z_{q+1}+.075)/q ≤ [1+(1+.235A)/q]/A.
As 2·.52>1.016+.005, two possible waits
q and q+d, d>0, have d≤2. For a direct
search let r be the largest index with
zᵣ≤X. Then try just r−2 through r+1
with N the nearest integer to q X.

In an overlap X is within 1.016/A of
z_{q+1}. For either d=1 or d=2 this gives

    dist(d X, integers) ≥ .16−2·1.016/A > .15,

contradicting (2) for both waits. For
each q at most one integer passes (2).

### What fails with simpler thresholds

Set z_q=q/A instead. For even p≥16 use
the waits q=pA−1,pA. For each let n=pq.
These counts are even and both satisfy

    q² ≤ n A < (q+1)².

On pure launches choose the first report
at index n/2. Report center dampings at
all the required peaks, including b₀=F.
The internal 531 measurements correctly
identify n but in both cases the final
height is exactly F exp[−πR/(2p)].
Thus the two endpoints cannot determine
the count. All reports are feasible by
the estimates below. The largest offset
is q, and q/√n=√(q/p)≤200.

## Reaching the chosen peak

Since |z_q−q/A|≤.16, (1) gives

    q²(1/A−.16/q) ≤ n < (q+1)((q+1)/A+.16).

For q≥600000 this implies

    198√n < q < 202√n.

In particular 531's m<30.8√(n/R) is
shorter. By 531 with k=n/R, the first
phase center lies between T−.121 and
T+.02+3.78/(k√k). Adjacent centers
are at most π/(k−.25) apart. The last
required swing therefore ends by

    T+.02+3.78/(k√k)+202πR/[√n(1−.25/k)]+2/k < 4.5.

### Peak heights through time 4.5

Extend [510's argument](../510-quarter/PLAN.md#extend-the-height-estimate-through-time-four)
to t≤4.5. The coefficient c there increases
from −1 to below .73, with unchanged
derivative bounds. So [457's table](../457-nodes/PLAN.md#explicit-error-for-the-whole-ring)
still applies, including the bounds on
(1−c²)/2+(5−6 exp(−t/2))/32. Its absolute
value and the first three derivatives are
at most one by the same product bounds.
The residual and initial velocity errors
still cost 64/k² and 12/k². Now integration
by parts gives a forcing cost on the k³
scale of at most

    1+4.5·12+64[1+(4.5²−1)/2] = 735.

The scaled fields have length below 1.01
by [490](../490-ripples/PLAN.md#bound-the-smooth-part-of-the-moving-wave)
and the table. Hence the force has Lipschitz
constant at most 2 since 3·1.01²−17/16<2.
Multiply by cosh(4.5√2)<300 to bound the
field error as in 510. On discarding the
last harmonic and squaring, the cost in
(5) there becomes

    2.02(735·300+1)+4+4/k < 446000.

For the peak proof in 510 the lower bound
at y=0 now exceeds −.112. The upper bound
can use 2.71 in place of 2.59, still below
−1 at |y|=6 and decreasing outwards. The
same quadratic approximation then costs
another 5/k. With Aᵢ=exp(−tᵢ/2) for phase
center tᵢ and Hᵢ the true maximum, (6)
therefore gives

    .4 < k²(Hᵢ/Aᵢ−1) < 2,

using .56<κ≤1.875 and 446005/k<.112.

As in [515](../515-stride/README.md#find-the-second-low-return),
the measured brightness is within 2/k of
exp(−t/2) cos²(kt+Δ(t)) by (5). The
center damping exceeds .105 through 4.5,
so every peak clears .10. The same gate
argument excludes spurious returns and
keeps the true and measured maxima inside
the gates, since excluded ends stay below
.101. Each report bᵢ satisfies

    |bᵢ/Aᵢ−1| ≤ (1/.105+2R²/√n) n^(−3/2).

Applying |log(1+v)|≤|v|/(1−|v|) gives

    |x(bᵢ)−(tᵢ−T)| < 19.1 n^(−3/2).                          (4)

### Why the true answer passes

Let τ be the interval between the saved
centers and write D=x(b)−x(b₀). By (4),
|D−τ|<38.2 n^(−3/2). By integrating the
phase speed,

    πR q/τ = n+e,      |e|≤.05

where e is R times the average extra
slope. Thus

    n D/q > πR/(1+.05/n)−38.2/(198 n) > 7.85,
    |q X−(n+e)| < 38.2(1+.05/n)/(7.85·198) < .025.

This proves (2), completing recovery.

## Checks

All 210 [test reports](tests.csv) gave
the correct internal count, wait, final
count and first index. All four [control
pairs](controls.csv) shared both saved
heights with the simpler thresholds.

The [planned launches](PLAN.md#reports)
have the first four physical derivatives
of ψ bounded by .08. By the product rule
the corresponding bounds for exp(iψ) are
at most .08+7·.08²+6·.08³+.08⁴<.25.
At T+s the sine of double angle gives
|RΔ′|≤.05. The first harmonic gives
|RΔ′|≤.2|s|/R<.05 on the required range.

The driver and replay follow [531's
independent methods](../531-pilot/README.md#checks).
They use 145 decimal digits and a 470-bit
binary grid respectively. The checker uses
100 terms for the atanh series at arguments
below 1/6, so the basic errors remain below
10⁻¹³⁰. In these rows the short gap exceeds
10⁻⁸, the waits are below 3·10⁶ and the
largest display multiplier is 10³⁰. The
10⁻⁵⁵ comparison guards leave room for
these factors. The wait thresholds are
exact rationals, including the equality
cases. As in 531 the pure controls use
the exact identity for the internal
spacing estimate. All heights are rounded
down only for display.

The replay brackets the actual phase
centers and verifies every report against
both peak bounds. Sensor offsets can stay
fixed through each peak and join continuously
near the dark troughs. These are possible
reports under the model. The checks do not
simulate the intervening swings.

    python run.py 534
    python -B experiments/534-timing/check.py --details
