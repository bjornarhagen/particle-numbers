# 527 · A one-peak mistake at the start

**Two saved heights recover the starting
count and the absolute index of the first
saved peak**, even if the detector selected
a peak one early or one late. Keep [515's
smooth launch](../515-stride/), n≥10⁷ with
no ceiling and continuous brightness errors
up to n^(−3/2).

We make two changes. After the uncertain
selection advance one more genuine return.
Set the length of the subsequent wait using
a factor 30 in place of 20. The detector
still watches continuously from launch and
counts locally for O(√n) returns. This study
assumes that local count is correct.

Knowing which peak was saved and knowing
whether the detector made a mistake can be
different questions. For **odd counts** the
two heights answer both. For **even counts**
two histories can agree on both heights yet
disagree about which peak first fell below
the mark. One extra bit resolves this.

## The rule

Use [the plan's gates](PLAN.md) and the
quarter-lap marker F=exp(−5π/8). Let h be
the first reported maximum strictly below
F, at index ℓ. Aim to save the third low,
meaning two returns after ℓ. Allow selection
error s=−1,0,1. The saved peak b therefore
has index j=ℓ+2+s. Neither index is supplied
to the reader.

With m=floor(30√[π/(1−b/F)]), keep the
peak b′ exactly m returns later. Recompute
m at the reader from the same stored b.
Use x=−2 log(b/F), x′=−2 log(b′/F) and

    r=mπ/(x′−x).

Read n by [515's two cuts](../515-stride/PLAN.md#prediction).
Then with k=n/R and R=5/2 recover j by
rounding n/2+kx/π. To recover s in every
case the detector can temporarily retain h
until b is measured. Save just

    B = 1 if (h/F)⁶ > b/F, otherwise 0.

This bit is unnecessary if only n and j
matter. Only the two heights and the optional
bit reach the reader.

## Why the count survives

Write J=floor(n/2), T=πR/2, K=4·10⁶,
z(t)=kt+Δ(t) and let tᵢ solve z(tᵢ)=iπ.
As in [515](../515-stride/README.md#find-the-second-low-return)
the .04 and .10 gates find one report bᵢ
per swing through time four. Its log offset
xᵢ=−2 log(bᵢ/F) obeys

    |xᵢ−(tᵢ−T)| < η=3.78/(k√k).                               (1)

Here |Δ(T)|≤T/4 and |Δ′|,|Δ″|≤.25.
As in 515, ℓ is J or J+1. For odd n
the center at J is before T by at least
(π/2−T/4)/(k+.25)>.58/k. By (1) it is
high and ℓ=J+1. The swings through J+4
all end by T+16/k<4.

The first low has tℓ>T−η and its predecessor
has center at or before T+η. Adding one
to three returns to the first low, or at
most four to its predecessor, gives

    3.139 < k(tⱼ−T) < 12.569.

Indeed each center spacing lies between
π/(k+.25) and π/(k−.25). Now (1) and

    x/2−x²/8 ≤ 1−b/F ≤ x/2

give 1.568<k(1−b/F)<6.286. Thus even
after rounding down

    21.1√k < m < 42.5√k.

The time τ between the two saved centers
is at most L=42.5π/[√K(1−.25/K)], so
the last required swing ends by
T+12.569/K+L+2/K<4.

For D=Δ′(T) repeat [515's spacing argument](../515-stride/README.md#recover-spacing-and-phase).
We have |x′−x−τ|<2η and x′−x>3.14m/k.
Replacing the measured time by τ and
bounding the average slope change gives

    |r−k−D|
      < 7.56(1+.25/K)/(21.1·3.14) + (12.569/K+L/2)/4
      < .132.

For the phase, Taylor expansion at T gives

    |rx+π(n/2−j)+Δ(T)|
      ≤ (k+.382)η + .132·12.569/k + 12.569²/(8k²)
      < .002.

These are precisely the two margins needed
in 515 to recover n. For i=ℓ or j,

    |π(i−n/2)−kxᵢ−Δ(T)| ≤ kη+12.569/(4k) < .002.              (2)

Thus j differs from n/2+kx/π by less than
(T/4+.002)/π<.5. This proves the index rule.

## How to diagnose the selection

Always return s=j−ℓ−2 once ℓ is known.
For odd n take ℓ=J+1. For even n take
ℓ=J if j=J+1, and ℓ=J+1 if j=J+4.

This leaves even n with j=J+2 or J+3.
Without the bit, put Z=π(j−n/2)−kx.
If Z>.004 take ℓ=J+1. If Z<−.004 take
ℓ=J. Indeed (2) gives the true shift
Δ(T) within .002 of Z. The same estimate
at i=J follows from |tⱼ−T|≤12.569/k
for the saved peak and the closer center
at J, or directly from |Δ(T)|≤T/4.
Thus the sign of −Z gives the sign of
x at J in these two cases. Leave smaller
absolute values and equality unresolved
by this test.

With the bit take ℓ=J if B=1 and ℓ=J+1
if B=0 in the two remaining index cases.
Indeed B=1 means 6xℓ<x. Using (2),

    k(6xℓ−x) = π[6(ℓ−J)−(j−J)] − 5Δ(T) + error,

where the absolute error is below .014.
For ℓ=J this is negative because
2π>5T/4+.014. For ℓ=J+1 it is positive
because 3π>5T/4+.014.

### Why two heights cannot always tell

Take an even count from the [controls](controls.csv)
with no ripple. At J the center is exactly
at T and the true maximum is slightly above
F by [510](../510-quarter/README.md#a-smaller-error-through-time-four).
We can report this true height or report
F(1−π/k⁴). The second option costs at most
F(2/k²+π/k⁴), inside the allowed error.
Thus the first low can be J+1 or J. The
two histories need differ only at J.
The exact same later heights at j=J+2 or
J+3 and j+m are feasible in both histories,
using the center damping at each peak.
Each option for ℓ gives an allowed, different
s. This shows that one bit is necessary
and sufficient for universal diagnosis
under this measurement rule.

### Why we advance an extra return

At the first low the deficit can be
arbitrarily small. In the history with
h=F(1−π/k⁴), using [515's original
wait](../515-stride/PLAN.md#prediction)
directly on h would request 20k² returns.
On the pure wave, [489](../489-order/PLAN.md#the-landmarks-of-a-pure-wave)
bounds the peak with index i by

    (1+4q²) exp(−iπq/2),    q=1/√(k²−17/16).

For i≥2k this is below .10 since kq>1.
Take the sensor error zero beyond the few
measurements near the marker, joining it
continuously at low brightness. There is
only one rise per swing, so the .10 gate
stops producing returns long before 20k².

## Verification

All 120 [tests](tests.csv) gave the correct
count and index. Without the bit 24 selection
errors were unresolved. All were resolved
with the bit. The 16 control histories gave
eight pairs sharing both saved heights,
also resolved by the bit.

The programs follow [515's independent
checks](../515-stride/README.md#verification)
with 145 decimal digits and a 470-bit binary
grid. The checker brackets the actual phase
centers, bounds the true maxima and verifies
all required error budgets. Each offset can
be held through its measurement and joined
continuously at low brightness. These are
possible reports under the wave bounds,
without a simulation of all intermediate
swings.

Series truncation and grid errors in the
basic quantities are below 10⁻¹³⁰ by the
same estimates as in 515 with the longer
series here. The smallest difference from
the marker in the early controls is of
order 10⁻⁴³. The waiting formula divides
only by the larger deficit in b, above
10⁻¹¹ in these tables. The largest scaling
is 10⁵⁵ for the displayed heights. These
costs fit the guards of 10⁻⁵⁵. The exact
20k² wait uses the defining identity.
Table heights round down. The reader uses
the original values.

    python run.py 527
    python -B experiments/527-anchor/check.py --details
