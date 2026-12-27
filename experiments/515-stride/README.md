# 515 · Save a second peak farther away

**One camera can recover every count n≥10⁷
with raw brightness errors up to n^(−3/2)** by
saving just two heights and counting O(√n)
returns locally between them. This keeps
[510's quarter-lap marker and smooth waves](../510-quarter/).
The more widely separated peaks give a longer
interval over which to measure the spacing.

As before the camera must watch continuously
from launch through roughly n/2 returns just
to reach the marker. The new cost is a local
counter and some more watching. No clock
reading, return index or counter value needs
to accompany the two reports.

## A practical distinction in the model

At ten million turns the square-root rule
permits absolute error about 3.16·10⁻¹¹.
For the same unperturbed launch two permitted
sensor errors in the [tests](tests.csv) give
different waits of 39,994 and 40,005 returns.
Both pairs give the right count.

A single stored height determines how many
returns the camera waits. The reader must
use **the same stored value** to calculate
that number. Sensor errors before storage
are allowed, even when they change the wait.
An extra rounding step after the wait was
chosen could break the method.

## Rule and tradeoff

Follow [the plan](PLAN.md#prediction). Choose
γ from 0 to 1. Use the .04, .10, .04 gates
and quarter-lap mark F=exp(−5π/8). After
the first peak strictly below F keep **the
next one b**. With this b count

    m=floor(40000 [π/(4·10⁶ (1−b/F))]^γ)

more returns and retain the last height b′.
Use the two logarithms and candidate test
in the plan. At γ=1/2 this simplifies to
m=floor(20√[π/(1−b/F)]).

| γ | Counter range | Allowed absolute error |
| ---: | --- | --- |
| 0 | Fixed 40,000 | √10⁷/n² |
| 1/2 | Order √n | 1/n^(3/2) |
| 1 | Order n | 1/(√10⁷ n) |

For intermediate γ the range grows like n^γ
and error allowance like n^(γ−2). The range
counts possible counter values. A binary
counter needs only logarithmically many bits.
This model assumes exact operations on the
stored reports and known marker. The constants
suffice for recovery without an upper count
limit. We do not claim they are optimal.

## Proof for continuous errors

Write k=n/R, R=5/2, K=4·10⁶, T=πR/2 and
δ=(k/K)^(γ−1)/2000. Thus δ≤1/2000 and
kδ=2000(k/K)^γ≥2000. The allowed error is

    ε=δ/(R^(3/2) k).

### Find the second low return

Use [510's peak bound through time four](../510-quarter/README.md#a-smaller-error-through-time-four).
At the camera put Δ(t)=[ψ(x+t)−ψ(x−t)]/2
for physical position x. The center time tᵢ
solves ktᵢ+Δ(tᵢ)=iπ. Adjacent centers are
π/(k±.25) apart in the sense of lower and
upper bounds. For a complete swing let Hᵢ
be the true brightness maximum and Aᵢ=exp(−tᵢ/2).
By 510, since .56<κ≤1.875,

    .55 < k²(Hᵢ/Aᵢ−1) < 2.

The [gate argument](../510-quarter/PLAN.md#selection-with-continuous-error)
continues to hold. The new sensor error is
below .00013/k and the total error from
exp(−t/2) cos²(kt+Δ(t)) stays below 2/k
by (5) in 510 and |c|≤1 there. Indeed the
only term of order 1/k in the expansion
has magnitude ≤1/k. Thus each measured
maximum bᵢ differs from Hᵢ by at most ε.

Since Aᵢ>.135,

    |bᵢ/Aᵢ−1| ≤ (.001+1/(.135·3.95)) δ/k.

Here 2/k²≤.001δ/k and R^(3/2)>3.95. Use
|log(1+z)|≤|z|/(1−|z|) to get

    |−2 log(bᵢ/F)−(tᵢ−T)| < 3.78δ/k.                          (3)

For h=floor(n/2) the centers h−1 and h+1
are at least .58/k to either side of T as
in 510. All swings through h+2 finish by
T+11/k<4. By (3) all returns through h−1
are high and h+1 is low. Thus the first low
is h or h+1. Equality counts as high. Let j
be the next return. Then tⱼ₋₁>T−3.78δ/k
and tⱼ₋₂<T+3.78δ/k. The bounds on the gaps
give

    3.139 < k(tⱼ−T) < 6.286.

The first low might be arbitrarily close
to the marker. Taking one more return forces
the deficit to have a known size. Indeed
for x=−2 log(b/F) and b=bⱼ, (3) gives
3.137<kx<6.288. Applying

    x/2−x²/8 ≤ 1−exp(−x/2) ≤ x/2

gives 1.568<k(1−b/F)<3.145.

### Bound the extra wait

Before rounding down, m equals

    20 kδ [π/(k(1−b/F))]^γ.

The factor in brackets raised to γ stays
between π/3.145 and π/1.568. Even subtracting
one for rounding gives

    19.8 kδ < m < 40.5 kδ.                                   (4)

This argument allows every crossing of a
floor boundary. Put

    L=40.5π/(2000(1−.25/K)).

The time τ from center j to center j+m is
below L by (4) and the gap bound. Even the
last swing ends by T+6.286/K+L+2/K<4,
so the same gate and error bounds apply.

### Recover spacing and phase

With x′=−2 log(b′/F), (3) gives

    |(x′−x)−τ| < 7.56δ/k,     k(x′−x)/m > 3.14.

The last bound follows by (4) since
π/(1+.25/K)−7.56/(19.8 K)>3.14.
Let r=mπ/(x′−x) and r₀=mπ/τ. Then

    |r−r₀| < 7.56(1+.25/K)/(19.8·3.14).

The actual r₀ is k plus the average of Δ′
over the center interval. Since |Δ″|≤.25,
that average differs from D=Δ′(T) by at
most (6.286/K+L/2)/4. Together these give
|r−k−D|<.132 and |r−k|<.382. By the center
equation and Taylor expansion at T,

    |rx+π(n/2−j)+Δ(T)|
      < (1+.382/K)·3.78/2000 + .132·6.286/K
        + 6.286²/(8K²) < .002.

Use Δ(0)=Δ(2T)=0 and choose signs so Δ(T)≥0.
Each of .25−Δ′(T−s) and .25+Δ′(T+s) is
nonnegative on [0,T] with area T/4−Δ(T).
One starts at v=.25+|D| and can decrease
no faster than .25. Its area is at least
2v² by the triangle of width 4v≤2. Restoring
signs gives |Δ(T)|≤T/4−2(.25+|D|)².

Therefore the true count satisfies [both
cuts](PLAN.md#prediction). The first leaves
at most two consecutive counts. For two
candidates the average u in (2) is at least
.2−.132=.068. By concavity the average
phase allowance is at most

    T/4−2·.318²+.002 < π/4.

Their two distances add to π/2. Only one
can pass.

## A storage example with a known ceiling

Suppose 10⁷≤n≤10¹⁰ and γ=1/2. Allow the
continuous sensor error to use at most half
of 1/n^(3/2). After the gates identify each
peak, round its measured maximum to the
nearest multiple of 2⁻⁵⁰. This step is below
10⁻¹⁵, the smallest full allowance in this
range. Rounding adds at most half a step.
Thus the bound on each peak error used in
(3) still holds.

Use the rounded maxima for the strict
comparison with the exact marker. Keep the
rounded second low and the rounded distant
peak. In particular use the same rounded b
in both evaluations of (1). Since kδ=√k
here, (4) gives

    m < 40.5√(4·10⁹) < 2,570,000 < 2²².

So 22 bits suffice for the temporary counter
and 50 fractional bits for each saved height.
Both saved heights are between zero and one.

For comparison, [510](../510-quarter/) allows
.1/n², down to 10⁻²¹ at this ceiling. A
70-bit fractional step 2⁻⁷⁰ is smaller than
10⁻²¹. A peak can be arbitrarily close to
the marker. Rounding after the comparison
can change which side it falls on. Use one
consistent precision for peak selection and
storage when budgeting rounding this way.

These are sufficient storage sizes for this
example. They leave the exact marker, gate
operations, computation of the floor and
other arithmetic as model assumptions. We
have no lower bound on required bit counts.

## Verification

All 120 [constructed pairs](tests.csv)
recovered n. Rounding alone missed 24.
Using only the phase among listed candidates
missed 42. All 27 [floor controls](controls.csv)
also recovered n. Using m+1 on those same
heights put the estimated count at least
250 turns away from the truth in every row.

The tests use [510's profiles](../510-quarter/PLAN.md#construct-possible-reports).
For the first stored peak and the distant
one the driver makes one correction to the
unperturbed center. As |Δ′|≤.25 and |Δ|<1
on [0,2T], its time error is below .25/k².
The checker brackets the actual center within
1/k² by checking the phase signs, then applies
the peak bound above. It checks that the
preceding two true maxima straddle the mark
in the required direction. Any still earlier
peaks are high by the same gap bound. Each
stored report is within ε of the true peak.
Continuous errors attaining the reports can
be chosen constant during each corresponding
measurement and joined at low brightness.
The rows describe possible measurements.
There is no time stepping through billions
of returns.

In the controls the ratio inside (1) is p⁴
at ξ=0, so m=40000p^(4γ) exactly. Decreasing
b by F/k² decreases the counter by one.
Increasing it by F/k² leaves the counter
unchanged for these examples. Both programs
handle equality algebraically.

The driver uses 115 decimal digits. The
checker uses fractions and a 390-bit binary
grid for elementary functions. Its sine,
cosine and exponential arguments are at
most two in magnitude. The omitted tails
are below 2·2¹¹¹/111!. For log it expands
twice the inverse hyperbolic tangent at
magnitude below 1/50 through degree 79.
Both π formulas have alternating tails
below 10⁻¹¹⁸. Over these bounded arguments
fewer than 120 series steps with at most
exponential amplification exp(2) leave
primitive errors below 10⁻¹⁰⁹.

For the tabulated counts, k≤4·10¹⁰.
Heights and their logarithms have errors
below 10⁻¹⁰⁴ from the displayed formulas.
The largest amplification in the checker
is in comparing the fourth power of the
unrounded counter to integer fourth powers.
This power is ≤(40001·10⁴)⁴, its relative
sensitivity to the deficit is ≤4, and
1−b/F>10⁻¹¹. Even allowing a factor 100
for the ratio, the error is below 10⁻⁵⁵.
For the readout, x′−x>10⁻⁵ in every row,
so division in r and scaling heights by
10³⁰ cost much less. Guards at least 10⁻⁵⁵
protect the comparisons. The stored tables
round heights down in units of 10⁻³⁰.
Only the unrounded values enter decisions.

    python run.py 515
    python -B experiments/515-stride/check.py --details
