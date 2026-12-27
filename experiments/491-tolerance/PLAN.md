# 491 · How much can the brightness marker move?

[489](../489-order/#one-fixed-brightness-level) counts
turns with a single calibrated brightness and no
timestamps. What happens when the mark is off?

## Model and predictions

Use the original pure launch of [487](../487-small/)
with integer n≥5. Take R=5/2, T=πR and

    X=exp(−T),      A=T/2.

Physical time and brightness can each pass through
a continuous strictly increasing bijection fixing
their endpoints, as in 489. Use exact continuous
readings first. When the detector displays X, the
**physical** brightness is

    Z=X(1+c/n).

This sets the error model on the physical level
corresponding to the mark. The reader uses X without
knowing n or c. Count the postlaunch peaks strictly
above the marker, stopping at the first at or below
it. Return the ceiling of half this count.

* Predict success with |c|≤.5 for all n≥5.
* For every fixed C<A, C≥0, predict success with
  |c|≤C for all sufficiently large n.
  At +A predict failure for all n≥256. At −A
  predict success throughout that same range.
* At the **two-sided** boundary |c|≤A even the
  complete records can be identical for adjacent
  counts. The two possible calibrations can differ.
* With only the marker calibrated, arbitrary
  compression by the detector and any positive
  additive error on its **output** can hide a turn,
  even with c=0. This is a separate noise model.

The decreasing physical peak heights Hⱼ give a
simple exact test of these claims. Define

    Lₙ=n(H₂ₙ₋₁/X−1),     Uₙ=n(1−H₂ₙ₊₁/X).

The rule succeeds precisely for −Uₙ≤c<Lₙ.
The unequal endpoint convention comes from counting
only peaks **strictly** above the mark.

## All counts from five

Use the notation and estimates in [489's
proof](../489-order/#why-the-marker-works).
Let k=n/R, h=1/√(k²−17/16), q=t/h in physical
time t, E=exp(−t/2), M=1+1.5h² and
b=atan h+atan(h/4). Write the raw amplitude as
exp(−t/4)Y(q) and Y−iY′=ρ exp(iθ). At peak
j the time tⱼ and field satisfy

    Y²=ρ²/(1+h²/16),     M−h²M²/2 ≤ ρ² ≤ M,
    tⱼ=jπh−hb−h³∫₀^{tⱼ/h} Eρ² cos⁴θ dq.

Since t₂ₙ₊₁>2T+πh, h<.584 and nh>2.5, we have

    H₂ₙ₊₁/X ≤ exp(1.5h²−πh/2) < exp(−.69h).

Using exp(.69h)≥1+.69h gives Uₙ>.5.

When n≥6, h<.462 and M<1.321 imply Y²>1+.55h².
For n=6 use t₁₁<2T from 489 and h>.461 to get
L₆>6·.55·.461²>.5. For n≥7 use h<.385 and

    t₂ₙ₋₁−2T ≤ 7.18h²−πh,
    Lₙ ≥ nh[π/2−(7.18/2−.55)h] > .5.

### The short first case

For n=5, h²=16/47. At j=9 the sharpened energy
bound in [489](../489-order/#the-smallest-case-in-the-proof)
gives Y²≥[M−.571h²M²/2]/(1+h²/16)>1.26.
We need a slightly better **upper** bound on t₉.
Now ρ²>1.11 throughout and

    θ′=1+h²Eρ² cos⁴θ,      ρ²/θ′>.80.

Write θ₀=atan h and θ₉=9π−atan(h/4).
Since q≤θ−θ₀, the integral in t₉ is at least

    .80 ∫_{θ₀}^{θ₉} exp[−h(θ−θ₀)/2] cos⁴θ dθ
      ≥ .80[(.75/h)(1−.001)−1.001(1/4+1/32)] > .79.

Use the exponential at the upper end below .001
since θ₉−θ₀>27. Each cosine at frequency l=2,4
integrates against this decay with absolute value
at most 1.001/l by its complex exponential.
With .583<h<.5835 and b≥1.13h we get

    t₉−2T ≤ π(9h−5)−1.13h²−.79h³ < .25.

Thus H₉/X>1.26 exp(−.125)>1.1, proving L₅>.5.

## A sharper estimate at large counts

For n≥256 use h<.01, nh<2.50014, and j=2n+i
with i=−2,−1,0,1. Define

    t*=jπh−(2−3X/4)h²,     B=5/4−5X/16,
    Wᵢ=exp(T−t*/2)(1+Bh²).

We will show

    |Hⱼ/X−Wᵢ| < h³,                                         (1)
    |Hⱼ/X−[1−iA/n+Cᵢ R²/n²]| < 376/n³,
    Cᵢ=i²π²/8−17T/32+9/4−11X/16.                          (2)

### The cubic force over many swings

Write Eⱼ=exp(−tⱼ/2). For p=2,4 set
Iₚ=h∫₀^{tⱼ/h} Eρᵖ cos⁴θ dq. We have

    |I₂−.75(1−Eⱼ)| < .61h,
    |I₄−.75(1−Eⱼ)| < .64h.

To see this, temporarily omit ρᵖ. A primitive of
cos⁴θ−3/8 is sin(2θ)/4+sin(4θ)/32. Integrating
its q derivative against E costs at most 9/16
before multiplying by h, by monotonicity of E.
Replacing θ′ by one costs at most h²M∫E²dq≤hM
before multiplying by h. Restoring ρᵖ costs at
most 2(M^(p/2)−1) afterwards, using 1≤ρ²≤M.

The time formula gives |tⱼ−2T|≤6.41h since
kh≤1+17h²/32, b≤1.25h and I₂≤2M.
Hence |Eⱼ−X|≤.0014h by the derivative of the
exponential. Since 0≤1.25−b/h≤.34h²,

    |tⱼ−t*| < .62h³.

At the peak [487's energy identity](../487-small/PLAN.md#all-pure-counts-from-nine)
reads

    (1+h²/16)Y²=1+1.5h²−h²I₄/4−h²EⱼY⁴/2.

Using |Y²−1|≤1.5h², |Y⁴−1|<3.01h² and
Eⱼ<.00041 yields |Y²−1−Bh²|<.17h³.
Since exp(3.21h)<1.034, these bounds prove (1).

### The sign at the boundary

Let z=T−t*/2 and D=17T/16−2+3X/4.
Then |z+iπh/2+D h²/2|<1.2h⁴ from expanding
kh=√(1+17h²/16). In particular |z|<3.18h.
Taylor through second order gives

    |Wᵢ−[1−iπh/2+Cᵢ h²]| < 20h³.

The costs divided by h³ are bounded by
1.034·3.18³/6 for the exponential tail,
1.2h for the linear term, 3.18(3.18+π)/2
for the square and 1.25·1.034·3.18 for
the mixed term. Now 0<h−R/n≤17h³/32,
|Cᵢ|<3.02. With (1), the error in (2)
is below 24h³<376/n³.

Write D₀=−R²C₁, so 4.30<D₀<4.31.
The two margins satisfy

    |Lₙ−(A−D₀/n)| < 376/n²,
    |Uₙ−(A+D₀/n)| < 376/n².

Hence Lₙ<A<Uₙ from n=256 onward, with both
tending to A. The same calculation gives
H₂ₙ<X, H₂ₙ>X(1−A/(2n)) and
H₂ₙ₋₂>X(1+A/n). For these last comparisons
use |R²Cᵢ|<19 and R²C₀<−11.

## What even another reader cannot fix

Take n≥256 and m=n+1. Give n the physical
marker X(1−A/(2n)), and m the physical marker
X(1+A/m). Both now have **exactly 2n** postlaunch
peaks strictly above their markers, with no tie.
Map every peak of n to the corresponding peak
of m and the two physical marker levels to each
other. The added point is strictly between the
same two consecutive peak heights on both axes.
Interpolate and match monotone branches as in
[489](../489-order/PLAN.md#match-the-entire-record).
Its branch proof uses only strictly decreasing
peaks below one tending to zero and intervening
zeros. These hold from n=5 by 487 and 489.

Finally use a common increasing remapping of the
second brightness scale sending its marker to X.
This yields **identical** displayed curves for
both counts. These choices are legal at tolerance
A even with a shared upper count N=m and both
physical errors bounded by AX/N.
This proves the sharp limiting constant for
**two-sided** physical marker uncertainty in
this observation model. The single-rule failure
at +A alone need not exclude another reader
when only upward errors are possible.

## Which errors are being compared?

* If one is given the true ordered list of peak
  heights with additive errors at most ηX/n, then
  the rule works for C+η<Lₙ when |c|≤C and n≥256.
  The errors can add in the same direction.
* A continuous additive error in the raw trace need
  not preserve the peaks or zeros. Even a small
  positive floor removes every zero, for example
  by adding ε(1−I) to brightness I. The preceding
  list argument presumes the return order has
  already been found. Other methods such as
  [485](../485-lap/) use additional calibrated
  levels to separate the swings.
* Now keep the marker exact and allow additive error
  ε>0 on the **displayed** trace, after the response.
  Even a common detector can hide a turn. Take
  m=n+1 with n≥10⁶. The interpolated map φ of
  [489](../489-order/) sends every 0<x<1 strictly
  upward, because every corresponding return
  is brighter. The points xⱼ=φʲ(X), j running over
  all integers, increase from zero to one by continuity
  and absence of interior fixed points. Negative
  powers mean inverse iteration. Construct one
  increasing detector fixing X by sending these
  points to any increasing sequence yⱼ with the
  same limits, y₀=X and steps below ε. For instance
  use geometric tails toward both ends with common
  ratio 1−min(ε/2,1/2). Interpolate linearly. Each
  interval goes under φ to the next interval. Thus
  the displayed values of x and φ(x) differ by less
  than 2ε everywhere. Apply 489's clocks and use
  the continuous midpoint as a common noisy output.
  This argument does not use pre-response noise.

## Checks before scoring

Use n=256,377,610,1000,5000,100003,10⁶,
1346269,10¹² in order. Give nine `tests.csv` rows

    n,left,right,radius,edge,trial

Use (1) to give the two centers

    left=n[A−n(W₋₁−1)],     right=n[n(1−W₁)−A],

and their common radius n²h³. Give centers down
and radius up in units of 10⁻¹². Predict both
enclosures inside (4.1,4.5). At c=A and at
c=A−4.32/n respectively give the rule's decisions
edge,trial from (1). Use −1 if the bound leaves
the decision open. Predict edge=n−1 throughout.
Predict trial=n−1 through 610, unresolved at
1000, and n thereafter. Retain the borderline
prediction at 610 even if a miss.

For each n take the ambiguity above, first a=n
then a=n+1. Give 18 rows in `controls.csv`

    n,a,above,below,count,bits

For count a use its h,W,c. Put i=2n−2a.
Give certified lower bounds

    above=a(Wᵢ−1−h³)−c,   below=c−a(Wᵢ₊₁−1+h³),

rounded down in the same units. Give count=2n
if both are positive, −1 otherwise. Predict all
certified, with both margins inside (1.89,2.04)
at a=n. At a=n+1 predict above in (3.9,4.03)
and a·below in (4.1,4.5).

Give the least integer bits with
2^(−bits)≤X(A−6/a)/a, a sufficient symmetric
absolute physical marker tolerance by (2).
Predict 18 at a=256 and 50 at a=10¹².

Use independent standard Python calculations.
Driver uses Machin's formula, integer square
roots, direct exponentials and peak times.
Checker uses arctangents of 1/2 and 1/3,
root bisection, reciprocal exponentials and
rationalizes kh−1 in computing the residual
time. Check the scalar bounds including n=5,
signs, decisions and rounding with rational
enclosures. Keep all misses. Leave disagreement
or inadequate precision open. Check every row
by default, with extra reporting under `--details`.
