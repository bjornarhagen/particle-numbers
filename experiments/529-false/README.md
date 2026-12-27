# 529 · Four heights correct one arbitrary replacement

**One camera can recover every count n≥10⁸
from four stored heights even if someone
changes any one of them after acquisition.**
With the same first height, three reports
cannot guarantee this. The timing matters.
Changing the first report before the camera
sets its counter can defeat this rule.

For example, the [first row](tests.csv) has
a false first height. The camera waited
126,495 returns between the first and
second measurements. We still recover
that number and n=100,000,000. The reader
gets neither the wait nor any timestamps.

## How to read the four heights

Use [515's continuous camera and smooth wave](../515-stride/)
with absolute brightness error ≤1/n^(3/2).
Monitor the peaks from launch through about
n/2 returns. At F=exp(−5π/8) take b₀, the
peak after the first one strictly below F.
Set m=floor(20√[π/(1−b₀/F)]). Wait m returns
to b₁, m+3000 more to b₂, then m+6000 more
to b₃. Every peak and return is genuine.
One of these four saved heights may then
become any real number.

The increasing waits matter. With a
constant wait, two later heights would
give an estimated first height independent
of the wait. Here the extrapolation changes
with m. Even if b₀ is lost, two later
heights constrain which m the original
b₀ could have set.

Apply [the pair rule](PLAN.md#any-two-correct-positions-should-suffice)
to the six pairs. For each pair use only its
own two values. The rule returns a wait
and count or rejects the pair. Take any
three positions whose three pairs return
the same answer.

Every pair of honest positions gives the
true answer, as shown below. At least
three positions are honest. Every other
triple shares at least two with those
three, so any agreement must give the
same answer. The rule need not locate
the fault or reconstruct the lost value.

## Proof for any two honest heights

Let R=5/2, k=n/R, K=4·10⁷ and T=πR/2.
Write H=3000, pᵢ=i m+i(i−1)H/2. At each
selected return let tᵢ be its phase center,
so ktᵢ+Δ(tᵢ) is an integer multiple of π.
The shift Δ has |Δ′|,|Δ″|≤.25. Use the
**original** xᵢ=−2 log(bᵢ/F) before the
arbitrary change.

From [515](../515-stride/README.md#find-the-second-low-return)
and [522](../522-many/README.md#why-the-rounding-works),

    0 < t₀−T < 6.286/k,   19.98√k < m < 28.32√k,
    |xᵢ−(tᵢ−T)| < 3.78/k^(3/2).

The last bound applies up to time four.
Indeed √k>6324 gives p₃<86.4√k and

    t₃−T < 6.286/k + 86.4π√k/(k−.25) < 272/√k < .044.

Thus even the last swing ends by T+.044+2/K<4.

### Which wait did the first height set?

For an honest pair i<j with i=0 simply
read m from the formula. Otherwise take
D=(xⱼ−xᵢ)/(j−i), d=(i+j−1)H/2, and put

    W=pⱼ−pᵢ=(j−i)(m+d),     ℓ=pᵢ/W ≤ i/(j−i) ≤ 2.

The average phase speed is between k−.25
and k+.25. The log errors contribute at
most 7.56/(19.98 k) to kD/(m+d). Hence

    3.14 < kD/(m+d) < 3.144,      1200 < mD < 2800.

Here m>100000. At the true m the trial
extrapolation is

    U(m) = xᵢ−iD+ijHD/[2(m+d)] = xᵢ−ℓ(xⱼ−xᵢ).

Let v₁ and v₂ be average phase speeds on
[t₀,tᵢ] and [tᵢ,tⱼ]. With τ=tⱼ−t₀ we
have |v₁−v₂|≤τ/4. The center error is

    |tᵢ−t₀−ℓ(tⱼ−tᵢ)| = (tᵢ−t₀)|1−v₁/v₂| ≤ τ²/[4(k−.25)].

The three log errors add at most
(2+2ℓ)·3.78/k^(3/2). This gives

    |U(m)−x₀| < 26/k^(3/2).

The timer implies 1−b₀/F=400π/(m+θ)²
for some 0≤θ<1. By
0≤−log(1−z)−z≤z²/(1−z),

    m³ |x₀−800π/m²| ≤ 1600π+2(400π)²/[m(1−400π/m²)] < 6000.

Since 26·28.32³+6000<700000, m satisfies
the extrapolation rule (1) in the plan.

For any real s≥100000 with 1200≤sD≤2800
write V(s)=U(s)−800π/s². Since ij≥2
and d≤6000,

    −s³ V′(s) = ijHsD/[2(1+d/s)²]−1600π > 3000000.

If two integers passed, starting at the
smaller s, the drop in just the first unit
would exceed 3000000/(s+1)³. This exceeds
the sum of both tolerances, at most
1400000/s³. Thus the wait is unique. The
reader can search by bisection for a sign
change and test the two neighboring integers.
If there is no sign change only the closer
endpoint could pass, by the same drop bound.

### Which count does that wait imply?

Use r=Wπ/(xⱼ−xᵢ), also when i=0. The average
phase speed differs from r by at most
7.56(1+.25/K)/(19.98·3.14). It differs from
k+Δ′(T) by at most .044/4. Therefore

    |r−k−Δ′(T)| < .14,     |r−k| < .39.

Since kT=nπ/2, Taylor expansion at T gives

    dist(rxᵢ+nπ/2+Δ(T),πℤ)
       ≤ (1+.4/K)·3.78/6324 + .14·.044 + .044²/8 < .01.

By [514's joint bound](../514-tolerance/README.md#a-short-inequality-for-the-ripple),

    |Δ(T)|+1.18|Δ′(T)| < π/4+.059−.0004.

Adding .01+1.18·.14 gives the count test
with right side π/4+.236 from the plan.
Only two consecutive counts could satisfy
|r−N/R|<.4. Their angular distances sum to
π/2 and their spacing distances sum to at
least .4. As 1.18·.4=2·.236, the strict
joint test keeps at most one.

## Two failure examples

Take pure launches at any even n≥10¹⁴
and n+2. With no error at the threshold,
the first low at count N is return N/2+1.
The previous peak is high by the positive
correction in [510](../510-quarter/README.md#a-smaller-error-through-time-four).
At offset p after the second low use

    A(N,p)=F exp[−π(2+p)/(2(N/R))].

This center damping differs from the true
maximum by less than 2A(N,p)/(N/R)². For
0≤p≤129000 the centers and swings finish
before time four. The lower count's A(n,p)
is a feasible common report. Indeed, with
N=n or n+2, its cost satisfies

    N^(3/2) [|A(n,p)−A(N,p)|+2A(N,p)/(N/R)²]
        ≤ .141 R²(1+2/n)^(3/2) [(π/R)(2+p)+2]/√n < 1.

Use the exponential's slope bound on negative
arguments. The sensor can make these small
changes continuously by holding the required
error constant over a peak and joining at
low brightness, as in 515.

**Three reports.** Use the common b₀=A(n,0).
For any deterministic rule producing two
more genuine heights under each launch,
take the second report from one launch
and the third from the other. This single
received triple costs at most one arbitrary
replacement in each case. The reader
cannot distinguish the two counts. This
lower bound assumes the stipulated b₀,
no extra message and successful acquisition
of all three heights in every allowed case.

**Replacement before setting the counter.**
Replace b₀ after selection by
F(1−400π/40000²) in both launches. This
sets exactly m=40000. The required common
later heights at p=40000,83000,129000 are
all feasible by the same estimate. Thus
one early fault can defeat this four-height
rule with the full reported sequence equal.

## Verification

All 160 [constructed trials](tests.csv)
recovered the wait and count. The largest
cost bound in the [four controls](controls.csv)
rounded up to .014221862. The rows describe
possible measured heights on the smooth
waves, without simulating every return.

The second harmonics are smaller than those
verified in [514](../514-tolerance/README.md#two-indistinguishable-counts).
The same derivative bounds apply to the
first harmonics with |ψ′|≤.08 and frequency
.4 in physical coordinates. In both cases
the bound on each derivative of exp(iψ)
follows from the same component estimates
there. Before the stored peak, the two
preceding true maxima straddle F. In each
trial the constructed center has time error
at most .25/k² by |Δ|<1 and |Δ′|≤.25.
Use the extra log displacement 3/k^(3/2)
from the [plan](PLAN.md#constructed-reports).
The resulting raw error times n^(3/2) is
bounded by

    .141 R^(3/2) (1.5+2.125/6324) < 1.

Here the center error costs .125/k² in
units of F, using the absolute
slope bound F/2 on and after T, and the
true maximum costs 2/k². All constructed
times are after T. The later replacement
is independent of this sensor budget.

The [driver](false.py) evaluates all six
pairs before and after each replacement.
The [checker](check.py) brackets the phase
centers and applies the true peak bounds
directly. It substitutes the actual wait and
count in each honest pair test, verifies
the separation margins and finds a forced
honest pair in every possible agreement.
This avoids relying on the driver's search
through possible answers for faulty pairs.

The driver uses 125 decimal digits and
the checker uses fractions and a 420-bit
grid. Both π series have truncation errors
below 10⁻¹²⁸. In the checker the sine, cosine
and exponential arguments have magnitude
at most two. The omitted tails are bounded
by 2·2¹²⁵/125!. Log uses twice the inverse
hyperbolic tangent below 1/50 in magnitude
through degree 99. Fewer than 130 grid
steps per series with amplification below
exp(2) leave primitive errors below 10⁻¹¹⁹.
Even allowing errors of 10⁻¹¹⁰ in the
heights and logs, scaling the controls by
10³⁹ and the tests by 10³⁰ is safe. In
the tests the log gaps exceed 10⁻⁵, the
anchor deficits exceed 10⁻¹⁰ and trial
waits are below 10⁸. The amplified errors
in the residuals and cuts are below 10⁻⁶⁰,
inside the 10⁻⁵² and 10⁻⁴⁹ guards. The
displayed heights round down at 10⁻³⁰.
Decisions use unrounded values.

    python -B false.py
    python -B check.py --details
