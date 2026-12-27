# 633 · The corrected clock can still lose its place

**The perfect score broke close to
a true repeat.** The eight-peak
correction from [626](../626-distortion/)
missed 191 of 24,192 later labels
near the 721/456 ratio. It missed
none of 12,096 in the new control
runs. A nearby case with no misses
could tolerate only about 5.5·10⁻¹⁰
radian of simultaneous angle error.

Smaller amplitude does not always
help. We prove below that along
each approach to the repeat used in
the first table, this reader will
eventually lose **exactly the last
56 labels** as amplitude goes to
zero. This additional observation
came after the [plan](PLAN.md).

## Stressing the calibration

Launch X=Y=1 at rest in the uniform
triangle of [600](../600-beats/).
Keep the original reference rate
ω₀=√(5/2). At each clock maximum
read φ=arg(Y−iY′/ω₀). The nominal
coupling is .25. In both tables
use A=a6·10⁻⁶. In the [nearby
launches](tests.csv) set

    k* = .25+1/2495236,     k = k*+j A²/100.

This changes the coupling on the
scale suggested by the first-order
cancellation and the numerical
second-order error in 626. At
A=.0001, [630](../630-return/)
proves an exact full return at
peak 456 somewhere strictly between
the j=−40 and j=−20 settings.
In the [controls](controls.csv)
set k=.25+j·10⁻⁸ instead.

Keep the reader unchanged. With
known A invert the angle map

    F(u)=u−A[sin(2u)+9 sin(u)/8+sin(3u)/8].

Fit the slope correction from
peaks zero through seven as in
[622](../622-calibration/). Score
each later reading independently
by nearest angle among all 512
candidate labels. Raw uses only
the fit. Train first applies the
inverse on the calibration readings.
Both applies it to calibration
and test readings alike.

| a6 | Near, raw | Near, train | Near, both | Control, both |
|---:|---:|---:|---:|---:|
| 50 | 448 | 398 | 106 | 0 |
| 100 | 448 | 386 | 18 | 0 |
| 125 | 448 | 378 | 13 | 0 |
| 500 | 448 | 330 | 0 | 0 |
| 2000 | 3194 | 237 | 10 | 0 |
| 4500 | 3433 | 1210 | 44 | 0 |
| Total | 8419 | 2939 | 191 | 0 |

The control totals for raw and
train were 3134 and 638 misses.
Our prediction of at least one
control failure at a6=4500 for
the fully corrected reader **failed**.
The missed labels near the return
were concentrated around j=−31.
For example at a6=50 the corrected
reader missed 26, 69 and 11 for
j=−32,−31,−30 respectively, and
none for the other five offsets.
At every tested scale the signed
angular gap between peaks 456 and
zero changed from negative to
positive between −32 and −31.
No sufficiently small numerical
gap alone proves equality of states.

## Why the limit can be worse

Fix j in the nearby schedule and
take A to zero. The normalized
motion on any fixed interval tends
to the linear solution at k*. The
peak locations converge since the
linear extrema are simple. The
actual marker frequency β* has a
small mismatch with the fixed
velocity divisor ω₀. Set

    θᵢ = 2πi·721/456,     δ=β*/ω₀−1,
    β* = √(2+2k*),       0<δ<2·10⁻⁷.

The normalized marker tends to
cos θᵢ+i(1+δ)sin θᵢ, using i for
the imaginary unit in that sum.
Its angle differs from θᵢ by

    χᵢ = atan[δ sin θᵢ cos θᵢ/(1+δ sin² θᵢ)].

Then |χᵢ|≤δ/2 and
|χᵢ−δ sin(2θᵢ)/2|≤δ² by bounding
the denominator correction and
using |atan u−u|≤|u|³/3. The
inverse of F tends to the identity.
All training residuals stay on
the same wrap branch since
0<721/456−ω₀<.000002.

Thus the limiting table uses
θₙ+n e with slope error

    e = Σ[i=1,…,7] i χᵢ / 140.

This tiny error has a definite
sign and a significant effect.
Write x=37π/114 so that 2θᵢ=ix
modulo 2π. Differentiating a
finite cosine sum gives

    Σ[i=1,…,7] i sin(ix)
      = [8 sin(7x)−7 sin(8x)]/[4 sin²(x/2)] < −.65.

For example, reduce the two sines
to the angles 31π/114 and 46π/114.
Using 3.14159<π<3.14160 and the
alternating sine bounds through
degrees nine and eleven gives
sin(7x)<.755, sin(8x)>.953 and
sin(x/2)<.489. Hence

    |e|≤δ/10,    228 e ≤ 228(−.65 δ/280 + δ²/5) < −δ/2.

All nonidentical linear directions
differ by at least 2π/456 because
721 and 456 are coprime. The small
shifts above cannot confuse any
of those distinct directions.
However for i=0,…,55 the labels
i and i+456 are at the same linear
angle. Their table midpoint is
θᵢ+(i+228)e on a local real branch.
Both observations are strictly
above it since

    χᵢ ≥ −δ/2 > (i+228)e.

The earlier table label, with
the less negative shift, wins
both times. All decisions are
strict and there are finitely many,
so continuity preserves them for
all sufficiently small positive A.
The 56 later labels all belong to
the test set. This proves the
claim, without giving a numerical
amplitude cutoff. Changing the
velocity convention or the fit
could change that limiting verdict.

## Precision in the original readings

Use the two angular thresholds of
622 on the **corrected** angles.
Margin allows later errors alone.
Radius r allows independent errors
at calibration and test. A miss on
the clean trajectory sets both
numbers to zero. Since

    1−3.5 A ≤ F′ ≤ 1+3.5 A,

the sharp simultaneous threshold
in original angles lies between
(1−3.5 A)r and (1+3.5 A)r. Indeed
below the smaller value, inversion
keeps every error below r. Mapping
the corrected ambiguity witness
forward through F achieves a tie
within the larger value. Use the
same argument for the late margin.
This is a conditional result for
given angles, with no sensor model
or integration uncertainty included.

At a6=50,j=−33 the simultaneous
radius was about 5.51·10⁻¹⁰ rad.
The late-only margin was about
3.13·10⁻⁸ rad. In the four controls
at a6=50 even the smallest joint
radius was above 2·10⁻⁵ rad. These
decisions can differ greatly in
their physical precision demands
despite identical clean scores.

## Reproduction

Run `python3 detuning.py` then
`python3 check.py --details` with
standard Python and the adjacent
600 and 622 folders. Both tables
store the last five columns in
10⁻¹² units. Gap is the signed
wrapped angle at 456 relative to
zero. State is its launch distance
in the normalized coordinates
(X,Y,X′,Y′/ω₀). Slope is the
fitted correction to 2πω₀ in
radians per peak.

The [driver](detuning.py) integrates
site displacements by Taylor steps,
uses fixed-point inversion and
records the entire state at 456.
The [checker](check.py) integrates
the two modes by extrapolation,
uses bisection for inversion and
scans the angular errors against
every rival. It reconstructs X
at 456 by energy conservation with
X′=0 and the observed marker. On
its search interval .25≤X≤2.75
at these samples the energy grows
with X. For example all |Y|<2
here, and the derivative divided
by A² is −3X″, positive since the
scaled site deficits in 600 give
X″=−(1+AX)(1−2k)[2X+A(X²+2Y²)]
−2A(1+k)Y²[2+A(2X−Y)].

The checker compares the late
threshold against the two neighboring
labels and repeats the simultaneous
ambiguity construction of 622.
All counts agreed. Relative drift
was below 2.1·10⁻¹² in the replay,
continuous outputs differed by
less than 6.1·10⁻¹² and the closest
comparison of a true angle distance
against a rival differed by about
8.7·10⁻¹⁰ radians. These are numerical
checks. The small tolerances do not
come with rigorous trajectory error
enclosures.
