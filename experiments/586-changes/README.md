# 586 · Can a change of energy reveal a hidden sign?

**Yes, at all 21 reported starts.**
At each one, delaying the start of
contact by 1/8 makes the receiver
energy fall for matching signs and
rise for opposite signs. Even a single
carrier can supply the two readings
if we provide two blank receivers,
timed switches and a comparator.

This reproduces the preliminary observation. The
[585 collision](../585-reversal/README.md#exact-ties-by-continuity)
includes incoming waves with exactly
the same energy, momentum and charge.
Somewhere in the time range of this
test a single contact can also give
**exactly the same receiver energy**.
Here the starts are discrete. We do
not locate the tie at any one of them.

## Which change?

Keep the [585 launch rectangle](../585-reversal/README.md#an-incoming-collision-in-a-smaller-rectangle)
and [582 contact](../582-quartic/README.md#the-experiment).
For the carrier v and a receiver C
initially 1 at rest, write

    X(T) = ∫ |v(s,T)|⁴ ds,
    Z(T) = E_C(T,h)/(2h²),     h = 1/65536.

T is when contact **begins**. E_C is
the receiver energy after disconnection.
First consider a fresh trial for every
T using the same launch. Delaying T
changes how much the carrier has moved
before it meets the blank receiver.
After disconnection, E_C is conserved.
Two later measurements of that **same**
receiver would give zero change.

For tick k set T=k/64. Use

    dZ(k) = Z((k+8)/64) − Z(k/64).

The [table](tests.csv) gives both Z
intervals and both dZ intervals. All
such entries and margins are integers
in units of 10⁻¹². At k=975,

| Sign product | Z at first contact | dZ |
| --- | --- | --- |
| Matching | 169412798 to 170335796 | −4829470 to −2996827 |
| Opposite | 168998452 to 169980576 | 462239 to 2438438 |

The first intervals overlap. The sign
of the change separates them without a
calibrated absolute energy threshold.
Overlap alone cannot prove equality.

There are 225 eligible pairs among 233
samples. The requested orientation
holds strictly on 21 consecutive starts.
The same pairs have three equivalent
time labels.

| Time assigned to the pair | Ticks inclusive | Model times |
| --- | ---: | ---: |
| Earlier | 965–985 | 15.078125–15.390625 |
| Center | 969–989 | 15.140625–15.453125 |
| Later | 973–993 | 15.203125–15.515625 |

Here the centered pair is ±1/16.
An actual ±1/8 test has a 16-tick
stride. That test succeeds from
**center** ticks 965 through 995.

For each k let m be the smaller of
the lower bound on dZ for opposite
signs and minus the upper bound on
dZ for matching signs. The 21-start
run has minimum m=20295 at k=985.
At 964 and 986, m is −6611 and
−55575 respectively. Those neighbors
are inconclusive. There are two pairs
elsewhere with the reverse orientation.
In all, 62 pairs have disjoint change
intervals if we allow a threshold
chosen separately for each start.

## Noise and longer delays

Consider independent, possibly
adversarial measurement errors with
absolute values at most ε in Z units.
A sufficient condition for the sign
test is 2ε<m·10⁻¹². For the full run a
per-reading error below 1.01475·10⁻⁸
in Z suffices. On actual energy this
allows only about **4.72·10⁻¹⁸** per
reading, since 2h²=2⁻³¹. A common
offset cancels and an unchanged positive
gain preserves signs, with the noise
allowance scaled by that gain. This
does not allow arbitrary gain drift,
mistimed switches or unequal durations.

An exploratory comparison uses **the
same 21 early starts** throughout.
Among integer strides 1 through 32,
16 gives the largest guaranteed minimum
m, 358757. That is about 17.7 times
the old margin, allowing about
8.35·10⁻¹⁷ per raw reading. At stride
26 the minimum there is −213330.
But shifting the run earlier at this
stride gives **34** consecutive starts,
951 to 984 (14.859375 to 15.375),
with minimum 52235. The best timing
depends on the question. We did not
optimize over continuous delays.

## Higher differences

Use stride r ticks and δ=r/64.
For orders n=1 through 6 test

    dⁿ Z(T) = Σⱼ (−1)ⁿ⁻ʲ binom(n,j) Z(T+jδ).

For mode 0, over all tested strides,
counts of disjoint ranges at orders
1 through 6 are 2840, 1523, 838, 380,
149 and 12. These are start/stride
pairs, many sharing the same readings.
At order two and stride 11, ticks
931 through 934 have opposite signs
of the second difference. Even at
order six, stride 32, the matching
difference is strictly negative and
the opposite one strictly positive
for starts 937 through 944. That
requires seven readings over **three**
time units. At order one, strides 1
and 2 certify no disjoint ranges.

The worst-case noise multiplier grows
as 2ⁿ from the absolute binomial
weights. Use 2ⁿε<m·10⁻¹² for a
positive signed margin. Dividing by
δⁿ also magnifies absolute error by
δ⁻ⁿ. For a smooth response the
[interpolation remainder theorem](https://persson.berkeley.edu/math128a/lecture_notes/math128a_lecture_notes_chapter_3.html)
gives dⁿ Z/δⁿ = Z⁽ⁿ⁾(ξ) somewhere
between first and last start. Equivalently
apply Rolle's theorem n times after
subtracting the interpolating polynomial.
The ξ can differ for the two signs.
These finite tests alone establish
neither a derivative difference at a
specified time nor equality of any
lower derivatives.

## Reusing one carrier

Start with the same carrier and
activate a **different** blank C at
any subset of the 233 ticks. Disconnect
each after h. Keep each isolated so
it can be read later. No two contacts
overlap. We now bound how much all
earlier contacts can change a later
one. This estimate concerns the
continuous equations and inherits
[585's assumptions](../585-reversal/README.md#checking-free-evolution).

Let v₀ denote the free reference and
v the carrier with repeated contacts.
Use the [585 energy norm](../585-reversal/README.md#the-set-of-possible-free-waves)
R for the difference e=v−v₀,

    R² = ‖e_t‖₂² + ‖e_s‖₂² + λ² ‖e‖₂²,
    λ = 9/8,     sup |e| ≤ R.

From 585, the free envelope checks
|v₀| below .2 with a .001 tube, and
the largest actual radius is below
.000054. Thus |v₀|<.2−.001+.000054.
The last full polynomial step extends
beyond the last contact, since its
last sample is before phase .11.
By [582's energy estimate](../582-quartic/README.md#keeping-both-fields-bounded),

    E₀ < 2.5·.066/(1−9/64) < .193.

Suppose R≤.0001 up to first exit.
Then |v|<.2. Also
‖(v,v_s,v_t)‖₂≤√(2E₀)+.0001<.64.
These bounds hold on the intervening
line segment as well. The isolated
carrier energy is the quadratic energy
plus 4∫|v|⁴. Its change relative to
v₀ is at most .64(1+16·.2²)R<1.1R
by differentiating along that segment.
Thus **every** contact starts below .2
energy even after earlier switches.

While a fresh receiver is active, the
[582 cone bound](../582-quartic/README.md#keeping-both-fields-bounded)
gives |C−1|≤.07h². The additional
source 2(1−C²)v has L² norm below
2·2.01·.07·.64 h² < .181h². Outside
these contacts the extra source is
zero. No discarded receiver continues
to drive v. At |v|<.2 the free growth
coefficient of 585 is below 1. The
total elapsed time is below four.
From zero initial error this gives

    R ≤ exp(4)·233·.181 h³ < 13·10⁻¹²,

closing the assumption by continuity,
including across switches that keep
positions and velocities continuous.

At the next contact X changes by at
most 4·.2²·.64 R and √X=‖|v|²‖₂ by
at most .4R. The energy enclosure of
582 uses padding 2√X η+η²+h²/4 with
η=.6h+h². Its endpoints can therefore
move by at most

    (4·.2²·.64 + 2η·.4) R < 2·10⁻¹².

Mode 1 widens every reading this much.
The first-order margins drop by four
integer units. All 21 starts still
work, even with all 233 contacts.
This uses one evolving carrier per
input and up to 233 prepared receivers.
The setup still needs external timing,
switches, total energy measurements,
storage and a comparison. Switching on
costs zero for C=1. Switching off adds
∫(1−C²)|v|², generally nonzero. The
switch supplies the leading receiver
energy as [582 shows](../582-quartic/README.md#work-and-the-fourth-moment).

## Reproduction

The [driver](changes.py) takes the 233
X bounds per sign from [585](../585-reversal/controls.csv),
rounds √X strictly up to the next 10⁻¹²
at the upper endpoint and rounds the
padding up at that scale using exact
rationals. It checks the saved X and
Z gaps before forming every weighted
interval sum. The [checker](check.py)
uses integer bisection for the square
root and repeated interval subtraction.
It also checks the constants for the
repeated contacts with exact fractions.
Both tables agree exactly. This is an
independent reconstruction from the
saved bounds. It reuses the original
PDE certificate.

See the [plan](PLAN.md) for the
[controls](controls.csv) columns and
the zero tail of [tests.csv](tests.csv).
All predictions passed.

    python run.py 586
    python -B experiments/586-changes/check.py --details
