# 517 · Moving the marker 0.3515625° earlier helps

**At e=.104, the 89.6484375° marker recovers
every n≥10⁹. At 90° two such counts can
give the same reports.** Both use the same
camera, same two peaks around a mark and
continuous errors of at most e/n². Only the
brightness marker changes. For example,
[514](../514-tolerance/) permits 1,000,000,001
and 1,000,000,003 to share reports at 90°.

The earlier peaks are brighter. That helps
when the absolute measurement error stays
fixed. Moving too far also makes neighboring
counts harder to distinguish. At 45°, even
e=.1 can already hide a turn.

## Five limiting values

Let β=π/2−π/M be the marker angle. Use
T=Rβ, F=exp(−T/2), R=5/2 and C=3π/80.
For each row the limiting coefficient is
**F R² C**. Below it every sufficiently
large count can be recovered. Above it
arbitrarily large counts can share the
two reports. Equality remains open.

| M | Degrees | Through at n≥10⁷ | Through at n≥10⁹ | Limit, rounded |
| ---: | ---: | ---: | ---: | ---: |
| 8192 | 89.97802734375 | .101713635220 | .103386338513 | .103403234506 |
| 4096 | 89.9560546875 | .101762405271 | .103435910599 | .103452814694 |
| 2048 | 89.912109375 | .101860015539 | .103535126089 | .103552046398 |
| 1024 | 89.82421875 | .102055517048 | .103733842664 | .103750795448 |
| 512 | 89.6484375 | .102447646472 | .104132420743 | .104149438666 |

For any floor m≥10⁷ the finite guarantee is
through F R²(C−7700R/m). All five improve on
[514's .101664888541](../514-tolerance/) at
m=10⁷. None of the guarantees at that floor
reaches the 90° limiting value .10335367808.
All five exceed it at m=10⁹.

## How to read two peaks

Use [512's gates](../512-window/PLAN.md)
with the new F. From launch wait for .04,
then .10, then .04. Keep the largest report
between .10 and .04 and repeat from waiting
for .10. Retain the first maximum below F
and its predecessor. Compute r and f as
in [514](../514-tolerance/README.md#reader).
Use both branches in [the plan](PLAN.md#two-directions-for-the-recovery-proof)
with **λ=1.2772585**. These tests use only
the two heights and the known settings.

Here are the bounds supporting those branches.
Write k=n/R. The argument for (1) in 514 only
needs the selected centers to be within 5.71/k
of T, with swings through the relevant peaks
ending before time four. The phase at T in
that proof becomes nβ+Δ(T).
[512](../512-window/) checks the placement
using the nearest integer to nβ/π. In either
direction a displacement by one index from
that nearest integer has phase distance
between π/2−.982 and 3π/2+.982. The same
selection argument applies at the new errors
because 514 bounds the measured correction
by 1.875+.118<2. Thus the spacing and
phase errors are less than .15 and .000002
respectively.

For t=T and S−T with S=πR, [512's
certificate](../512-window/window.py) gives
the longer bound of the plan since t>1.28
and S−t>2.68. The margin is smallest for
the first branch. It exceeds .001587 for
all five choices. The shorter bound follows
from [514's integral estimate](../514-tolerance/README.md#a-short-inequality-for-the-ripple).
The interval S−t is long enough for the
2.52 integration length. That bound suffices
at M=8192 with margin above .000007. Its
other four margins are negative. The longer
bound handles all five.

## How two extra turns hide

The challenge is to keep the full slope
change of .5 while correcting a new phase
difference. The [quadratic factor in the
plan](PLAN.md#match-the-limit-from-above)
makes the physical ripple slope attain its
maximum .25 at exactly the desired angle.
Write u=cos β, z=cos θ, c=−10π/M and

    Q(z)=a+bz+cz²,    P(z)=.25−(z−u)²Q(z),
    ψ(θ)=R ∫₀^θ P(cos v) dv.

Choose a,b to make ψ(π)=0 and ψ(β)=−π/M.
The first condition gives a smooth periodic
odd ripple. The second corrects the phase.
At n+2 take its negative.

To find the exact coefficients, write
Iⱼ=∫₀^β cosʲ v dv. Use I₀=β, I₁=sin β and

    j Iⱼ = u^(j−1) sin β + (j−1) Iⱼ₋₂.

Integrating (z−u)² zʲ then gives
Dⱼ=Iⱼ₊₂−2u Iⱼ₊₁+u² Iⱼ. The equations are

    (.5+u²)a − ub = .25−(.375+.5u²)c,
    D₀a + D₁b = β/4+π/(MR)−D₂c.

The determinant exceeds .33. Both Q and
2Q+(z−u)Q′ are positive, so the largest
value of (z−u)²Q is at an endpoint. The
endpoint checks give |P|≤.25.

For the higher derivatives [the driver](detune.py)
uses P′, J=(1−z²)P″−zP′ and J′. With
p=ψ′ in physical distance the next three
derivatives of p are −sin θ P′/R, J/R²
and −sin θ J′/R³. The program bounds each
polynomial on cells of width .01 from its
center value and a global derivative bound.
Rounding P coefficients to 10⁻¹⁰ costs under
10⁻⁷ on any of these polynomials, since each
input contributes with multiplier at most
4³+4·3·2. Use the real and imaginary parts
in [514](../514-tolerance/README.md#two-indistinguishable-counts)
and triangle inequalities.

[The checker](check.py) instead solves the
integral constraints with the cosine expansion
of P. Use the second harmonic, with amplitude
≤.25, plus all the rest. Those other terms
cost at most .016, .021, .031, .046 on p
and its next three derivatives. Furthermore
|p″+.64p|≤.025 since the second harmonic
cancels. This bounds the fourth real part by

    |p⁴−4p p″−3(p′)²| ≤ max(|p|⁴+4|p p″|, 3(p′)²+.1|p|).

The checker separates intervals in |cos(2θ)|
of width .02. Both programs verify the four
required derivative limits.

### Which counts give the same peaks?

Choose n+1 divisible by M and write
j=(n+1)β/π, an integer. The corrected phases
at the mark are jπ−π/2 and jπ+π/2. Thus
the peaks j−1,j at n and j,j+1 at n+2
use the same X=π/2,−π/2 as
[514's common reports](../514-tolerance/README.md#accuracy-of-the-common-pair).
Keep those formulas with the new T and F.
All the estimates hold because the phase
distances, the two local slopes .25 and −.25
and the uniform derivative bounds are the
same. The needed centers remain within
1.58/k of T with k=n/R. The gates and sign
checks also carry over. The two reports can
therefore coincide at e=F R²(C+7700/k).
Such n are arbitrarily large.

For M=4 we use [513's adjacent-count
construction](../513-mimic/PLAN.md#how-to-shift-both-peaks)
with P(v)=sin v and β=π/4. Its physical
slope amplitude even after the extra scaling
is below .223. Each next derivative reduces
the bound by a factor 1/R. Both programs
check the unit phase derivatives using these
bounds. D=π/20 gives the sufficient coefficient
.078934538843 rounded up in (3) there, below
.1. This control uses 513's count floor.

## Verification

The main and optional predictions all passed.
[Tests](tests.csv) gives both signed margins,
the two finite guarantees and enclosures of
the limit in trillionths. [Controls](controls.csv)
uses the first suitable n≥10⁷ for each marker.
The coefficients round down and the cost
rounds up in trillionths. The common heights
round down in units of 10⁻³⁵. Only unrounded
values enter the proofs.

The programs use rational arithmetic with
different arctangent identities and series
for the trigonometric and exponential values.
Taylor tails and internal rounding cost below
10⁻⁹³ on each constant. The largest rounding
amplification in the series is bounded by
180 exp(7) on a grid finer than 10⁻⁹⁹.
The linear equations have denominators
above .3 in magnitude. The remaining formulas
use bounded coefficients and counts under
2×10⁷, with a 10⁻⁵⁵ guard at reported cuts.
The wave and integral estimates from 510,
512, 513 and 514 are analytic inputs.

To regenerate and check the tables, run

    python3 -B detune.py
    python3 -B check.py --details
