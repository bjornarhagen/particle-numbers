# 537 · Three starting positions carry the bit

**A camera can send just two measured
heights if it can choose between three
consecutive starting peaks.** For every
n≥10⁷ the reader learns n, the wait and
the absolute index of the chosen starting
peak. The camera sends no auxiliary bit
and leaves both measured values unchanged.

The camera still has to measure six heights
and keep an accurate local count. This
changes the fixed first measurement in
[535](../535-limits/). The choice of which
pair to send now conveys the bit used in
[531](../531-pilot/).

## An example

Consider the first two [531 controls](../531-pilot/controls.csv).
Both use pure waves starting at index n/2.
Use the same center-damping reports for
all six heights here. They give the same
p=192 and m=n/p on the two launches.

| Count | Wait | Wait label j | Floors at the three starts | Selected start index |
| ---: | ---: | ---: | --- | ---: |
| 11,808,000 | 61,500 | 0 | 0, 0, 1 | 5,904,000 |
| 13,248,000 | 69,000 | 1 | 0, 0, 1 | 6,624,002 |

If both sent the first pair, both would
report F followed by F exp(−πR/(2p)).
The second camera chooses its third pair
to signal an odd wait label. It advances
both measurements by two returns. The
reader recovers both counts. This example
uses the same p for both rows. The separate
[controls here](controls.csv) vary p with j.

## Camera and reader

Use [the plan](PLAN.md) with 531's smooth
launches, continuous observation and raw
sensor error at most n^(−3/2). The .04,
.10, .04 gates identify the returns. Let
bᵢ be the measured maximum at offset i
from the first available peak b₀. Put
xᵢ=−2 log(bᵢ/F) where F=exp(−5π/8).
Allow −.12≤x₀≤.019998 before the first
x>.019998.

1. Use b₀ and b₁ to set 531's wait.
   Choose the largest j≥0 satisfying

       uⱼ=2000(9/8)ʲ ≤ √[π/(x₁−x₀)],

   or j=0 if none. Put m=floor(30uⱼ)+1500.
2. Measure b₂ and all three distant heights
   bₘ,bₘ₊₁,bₘ₊₂. For i=0,1,2 form

       Dᵢ=xᵢ₊ₘ−xᵢ,     Aᵢ=630π xᵢ/Dᵢ².

   Choose the first i for which floor(Aᵢ)
   has the same parity as j. Send bᵢ,bᵢ₊ₘ.
3. The reader computes the same floor from
   the transmitted pair and uses its parity
   with [531's reader](../531-pilot/PLAN.md#reader).

The calculations use exactly the same
stored values. Floor rounds toward negative
infinity, including for negative xᵢ. This
matters even in the first [trial](tests.csv).
Its first two floors are −100951 and −100950.
The wait label is zero so the second pair
goes to the reader.

## Why one of the three pairs always works

Write k=n/R, R=5/2 and T=πR/2. By [531's
estimates](../531-pilot/README.md#the-window-and-the-wait)
adjacent x values increase by an amount
between 3.13/k and 3.15/k. Thus there are
more than .139998k/3.15−1>.044k starting
choices. As 6.3/k<.000002, all three starts
lie in 531's full window.

The short interval gives the same bounds
as before on j and the wait,

    uⱼ−1.5<√k<(9/8)uⱼ+1.5,
    26.6√k<m<30.8√k.

The three pairs use the **same** wait.
The estimates after choosing j in [531](../531-pilot/README.md#why-the-bit-works)
use just these bounds, true spacing by
m returns and the window bound at the
start of each pair. This includes the
time bound T+.02+η+L+2/k<4 there. In
particular for the extra phase Δ and
sᵢ=mπ/Dᵢ, we have for every pair

    |sᵢ−k−Δ′(T)|<.127,      |sᵢ−k|<.377.

The pilot that fixed j need not start
at the peak being sent. Given the correct
parity the disjoint wait intervals still
give j, and the same phase and spacing
cuts give n and the selected index.

It remains to show coverage of both parities.
The identity

    Aᵢ₊₁−Aᵢ = 630/(πm²) ·
        [sᵢ₊₁²(xᵢ₊₁−xᵢ)+(sᵢ₊₁²−sᵢ²)xᵢ]

makes the scale visible. The first term
alone would give about 630 k/m². To bound
the second term use |sᵢ₊₁−sᵢ|<.254,
since both estimate the same k+Δ′(T).
Let e=.377/k and C=.508(1+e)·.12.
The increment is between

    630 [3.13(1−e)²−C]/(π·30.8²) > .64,
    630 [3.15(1+e)²+C]/(π·26.6²) < .92.

One step can never skip an integer and
two steps advance by more than one.
The three floors therefore include both
parities, including at exact boundaries.

## Where two starts fail under this rule

For each j≥0 take r=9/8, p=2 floor(96rʲ),
n=p mⱼ. Use a pure wave starting at n/2
with exact center-damping measurements.
These are feasible at all six positions
since 2/k²<n^(−3/2). By [531's pure
construction](../531-pilot/README.md#why-simply-dropping-the-bit-fails)
the short gap chooses j. Indeed
190rʲ≤p≤192rʲ and
60000rʲ≤mⱼ≤61500rʲ, giving

    1 < k/uⱼ² < r².

We have xᵢ=iπ/k and Dᵢ=mⱼπ/k, hence

    Aᵢ=630 i p/(R mⱼ).

The step lies strictly between .64 and
.92, so the floors are always 0,0,1.
Only the third start works for odd j.
This concerns the prescribed wait and
label rule. [539](../539-adjacent/) succeeds
with two starts by changing both the wait
schedule and the reader.

## Checks

All 200 [trials](tests.csv) recovered the
count, wait label and selected index. The
first, second and third starts were used
119, 63 and 18 times. Signed floors ranged
from −12,226,888 to 1,952,193. All ten
[pure controls](controls.csv) matched the
exact argument above.

The [driver](choice.py) uses 531's one-step
center correction. The time error is below
.25/k² from |Δ|<1 and |Δ′|≤.25. Replacing
the peak by its center damping adds at most
2/k² of raw error. Including the prescribed
.9 n^(−3/2) displacement the cost scaled
by n^(3/2) is below

    .9+2.125 R²/√n < 1.

Offsets can be held constant over each
measured maximum and joined continuously
near the intervening minima. The [checker](check.py)
brackets all six phase centers and checks
the resulting true peak intervals directly.

Both routes use [531's arithmetic bounds](../531-pilot/README.md#checks).
The driver uses 145 decimal digits and
the replay uses a 470-bit grid. All
displayed examples have Dᵢ>10⁻⁵, so even
a bound of 10²⁰ on error amplification
in 630π xᵢ/Dᵢ² leaves room for the
10⁻⁵⁵ comparison guards. The pure controls
use the exact identities A₀=0 and Rsᵢ=n
to handle equality. Heights round down in
units of 10⁻³⁰ on output only.

    python run.py 537
    python -B experiments/537-choice/check.py --details
