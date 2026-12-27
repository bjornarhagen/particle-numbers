# 539 · Two adjacent starts suffice

**Two unaltered heights recover every count
n≥10⁷** if the camera can choose where to
start its reported pair from two consecutive
peaks. The reader also recovers the wait and
the absolute index of the selected start.
No extra bit, time, index or other height
is sent. This keeps the full smooth waves
and continuous brightness errors up to
n^(−3/2) in [531](../531-pilot/).

The camera gets two chances to signal the
same answer. It tests both pairs locally,
then sends one the reader will decode
correctly. If two waits could explain the
heights, one is three times the other.
Under the longer explanation a single
step advances the inferred peak index
by **one or three**. Either change switches
parity. This gives a way to resolve the
ambiguity.

Compared with [537](../537-choice/) we
give the camera one fewer start and a
longer range of waits. [535](../535-limits/)
shows why it matters that the camera can
choose its start. As before the camera
watches continuously from launch and
counts accurately between the selected
peaks. It still needs high precision and
a known brightness scale.

## The rule

Use [the plan](PLAN.md). Put k=n/R,
R=5/2, T=πR/2, F=exp(−T/2). For each
measured maximum b put x=−2 log(b/F).
Allow any given first maximum b₀ with
−.12≤x₀≤.019998 before the first larger
x. Its absolute index H is unknown.
Use offsets from there, so b₁ is the
next peak. The slightly shorter window
leaves room for b₁. It still contains
more than .044k choices by [531's log
spacing](../531-pilot/README.md#the-window-and-the-wait).

Use the measured short gap to pick a
nonnegative integer label j. Set

    uⱼ=2010·3ʲ−10,       mⱼ=330·2010·3ʲ,
    P=√[π/(x₁−x₀)].

Take the largest j with uⱼ≤P, or zero if
none. Count m=mⱼ returns from b₀. Test
the reader on (b₀,bₘ) and (b₁,bₘ₊₁).
Send the earliest pair for which the
reader selects j. Use identical stored
reports throughout.

### Reader for a single pair

Given first and last coordinates x,x′,
try each nonnegative label h with

    uₕ−2 < √r < uₕ₊₁+2,    r=πmₕ/(x′−x).

Stop once the lower test fails since
uₕ−2 grows faster than √r. For each
such label keep integers N≥10⁷ passing

    |r−N/R| < w,
    dist(rx+Nπ/2, πℤ)+λ |r−N/R| < B,

where λ=1.2772585. Round (rx+Nπ/2)/π
to get the corresponding peak index I.

| Label | w | B |
| --- | ---: | ---: |
| h=0 | .35 | .99 |
| h≥1 | .31 | .92 |

If only one hypothesis survives, return it.
If two survive, take the **larger** label
when its index I is even. Otherwise take
the **smaller** label. Return that label,
count and index. This does not identify
which other peak the camera could have
used or whether it sent its first option.

## The genuine answer survives in both pairs

By 531 the change from x₀ to x₁ is less
than 3.15/k and |P−√k|<1.5. Hence

    uⱼ−1.5 < √k < uⱼ₊₁+1.5,     110√k < m < 332√k.

For the upper bound on m/√k the worst
initial label uses √k≥2000. For j≥1
use √k>2010·3ʲ−11.5. In particular then
√k>6000.

Use [534's gate and peak bound](../534-timing/README.md#peak-heights-through-time-45)
through time 4.5. The center tᵢ solves

    ktᵢ+Δ(tᵢ)=π(H+i).

We have |Δ′|,|Δ″|≤.25. The two starting
centers are already within .12+η of T
and at most T+.02+η, with η=4.84/(k√k),
by 531. In either pair let τ be the time
between centers. Then

    τ ≤ mπ/(k−.25) < .523.

The last swing ends by T+.02+η+.523+2/k
which is below 4.5. Thus (4) in 534 gives

    |xᵢ−(tᵢ−T)| < η.

For either pair write D=x′−x. Then
|D−τ|<2η and D>3.14m/k. At the true
label r=πm/D. Write v=πm/τ for the mean
phase speed. We have

    |r−v| < 2·4.84(1+.25/k)/(3.14·110).

For j≥1, the time τ is below .175 since
√k>6000. We will also need a short
interval estimate when j=0 but a larger
label h≥1 passes the square-root test.
Then

    D < 330π(uₕ+10)/(uₕ−2)² ≤ 330π·6030/6018²,

which gives τ<.175 again. In either
short case the swing ends before 4.122.
The center damping exceeds .127. In
534's logarithm estimate replace .105
by .127. This gives the sharper error
4/(k√k) and therefore |r−v|<.0233
at the true label.

### Spacing and phase

The mean distance to T along an interval
of length τ starting between T−.12−η
and T+.02+η is at most

    η+max(.12,.02+τ/2).

Indeed distance is convex in the starting
position. For a start .12 before T and
τ≤.12 the distance never exceeds .12.
For τ≥.12 its average for that start is
[.12²+(τ−.12)²]/(2τ)≤τ/2. For a start
.02 after T the average is .02+τ/2.

Consequently

    |r−k−Δ′(T)| ≤ |r−v|+[η+max(.12,.02+τ/2)]/4.

This is below E=.1 in general and below
E=.054 for true j≥1. It gives |r−k|<w.
In particular |√r−√k|<.0002, so the
true label passes the square-root test.

For either pair with starting offset i,
write f=.12+η. Taylor expansion of Δ
at T now gives

    |rx+π(n/2−H−i)+Δ(T)|
      < (k+.35)η+E f+f²/8 < .017.

For j≥1 use the smaller log error in the
first term, E=.054 and √k>6000 to obtain
.0091. By [512](../512-window/README.md#a-bound-that-uses-the-slope)
at the quarter lap,

    |Δ(T)|+λ |Δ′(T)|
      ≤ (T−2.68+1.5394029+.1366614)/4+.110005 < .84077.

Adding λE and the phase error stays below
the corresponding B in both rows of the
reader table. The nearest multiple of π
is the one with index H+i.

Each label permits at most one passing
count. The first cut can leave at most
two neighbors. Their phase distances sum
to π/2 and their spacing distances sum
to at least .4, so both could pass only
if 2B>π/2+.4λ. This never holds.

## Why a choice is always available

Write r₀,r₁ for the two frequency estimates
at the true label. Both are within .35
of k. Thus |√r₀−√r₁|<.001. On changing
the label by one, √r changes by a factor
√3. On either pair, labels two apart
cannot both pass since

    3(uₕ₊₁+2) = uₕ₊₂−14 < uₕ₊₂−2.

The ratio of the lower test edge uₕ−2
to √r increases with h. Hence larger
separations are impossible too. Thus each
surviving label differs from j by at most
one. Even across pairs we cannot have both
j−1 and j+1. If j−1 passes on one pair
then multiplying its √r by three gives
less than uⱼ₊₁−14. The value at j+1
on the other pair differs from this by
less than √3·.001.

If either pair has only one surviving
label it must be correct. Otherwise the
same two adjacent labels survive on both
pairs. If j is the higher one, its two
indices are H,H+1 and the even one wins
that pair.

### What if the higher label is wrong?

Both pairs then qualify for the sharper
short-interval estimate. The two true
mean speeds differ by at most
.25π/(k−.25). Indeed the starting centers
are consecutive, as are the ending centers.
At each common fraction of the intervals,
their times differ by at most π/(k−.25).
Integrate using |Δ″|≤.25.

The two higher frequency estimates are
sᵢ=3rᵢ. Thus

    |s₁−s₀| < 6·.0233+3·.25π/(k−.25) < .14.

The change in starting coordinate is
within 8/(k√k) of π/(k+d), |d|≤.25.
Since |r₁−k|<.35 and |x₀|≤.12,

    |s₁x₁−s₀x₀−3π|
      < .14·.12+3·.6π/(k−.25)+24(1+.35/k)/√k < .029.

The higher candidate counts differ by
at most one because .14+2·.31<.8.
If they were neighbors their two angular
distances would sum to at least π/2−.029,
and their spacing distances to at least
.4−.14. But

    π/2−.029+λ(.4−.14) > 2·.92,

contradicting the two higher joint cuts.
So these counts coincide. Their two
inferred indices differ by three, since
.029+2·.92<π. One is odd and the lower
label wins that pair. This also explains
why the exact factor of three matters.

## Pairs the first start cannot separate

For every g≥0 take [the pure controls](PLAN.md#ambiguous-controls),
p=50·3ᵍ, n=p mⱼ and H=n/2+a·3^(j−g)
for a=0 or 1 and j=g,g+1. The larger
count is three times the smaller. Exact
center dampings are possible since even
the full peak correction costs at most
2/k²<n^(−3/2). The starting offsets
from the mark are at most 3π/k and
inside the permitted window. At either
count P=√k. Dividing by 3ᵍ gives
√13266000 or √39798000, respectively
between 3642 and 3643, and between 6308
and 6309. Thus the correct labels are
selected. All measurements fit the time
limits proved above.

At offset zero both pairs have the same

    x=πR a/(p m_g),    x′−x=πR/p.

The estimates of both counts are exact
and both phases fit. The higher index is
the larger count divided by two plus 3a.
Both counts are divisible by four, so the
first decision picks the higher label at
a=0 and the lower at a=1. At offset one
on the lower launch both labels remain
possible but the higher index advances
by three. At offset one on the higher
launch the lower interpretation incurs
angular error π/3>.99, leaving only the
higher label. These examples require the
camera to use both choices and illustrate
how the reader works when only one pair
is ambiguous.

## Checks

All 200 [test reports](tests.csv) recovered
the label, count and index. The camera
used the later start 22 times. Reversing
the sensor errors changed the chosen wait
in all 40 comparisons on bin boundaries.
All 20 [controls](controls.csv) gave the
predicted outcomes.

The driver and replay follow [534's
approach](../534-timing/README.md#checks)
at 145 decimal digits and with a 470-bit
binary grid. For the enlarged range of
trigonometric arguments through 5.1 both
series use degree at least 176, with
5.1¹⁷⁷/177! below a grid step. Basic
errors under 10⁻¹³⁰ again suffice. Here
short gaps exceed 10⁻¹⁸, frequency and
index values in the search are below
10²⁰ and displayed heights scale by 10³⁰.
The 10⁻⁵⁵ comparison guards leave room
for these factors. The checker uses exact
phase coordinates in the pure controls
and verifies all integer identities.

Each report was checked independently
against bounds around the actual phase
center, without simulating the intervening
swings. Required offsets can remain
constant around their respective maxima
and join continuously near the troughs.
Only displayed heights round down.

    python run.py 539
    python -B experiments/539-adjacent/check.py --details

## Extra checks near the wait thresholds

After the planned comparisons we stressed
the reader on both sides of five changes
in its wait. For g=1,2,3,5,8 choose the
three counts

    n=5u_g²/2+d,    d=−1,0,1.

Use the five planned profiles and first
indices for a=−119,0,19. For each, use
the same center correction as in the
driver with every combination of four
signs. Use amplitude .90 n^(−3/2) for
each error. Determine the wait from the
first two reports before constructing the
later pair. These are extra calls to the
driver's reader, outside the saved tables.

Of 3,600 trials, 1,800 used the higher
wait. Both start choices admitted two
interpretations in 2,912 trials. The
camera had to take the second choice
1,240 times. All trials returned the
correct wait, count and selected index.

## After the tests allow further error during delivery

**Both starts still suffice if the error
budget is split between the camera and
delivery.** This is a deduction outside
the numerical trials. As in [542](../542-rounding/)
write ε=n^(−3/2). Fix a fraction 0≤a≤1
known to the camera. Allow continuous sensor
error up to aε, then arbitrary changes of
at most (1−a)ε in each transmitted height.

The camera enforces the window and chooses
j and m from its original readings. The
reader uses the same [two-label rule](#reader-for-a-single-pair)
on what it receives, without testing window
membership. Only the camera's choice
between the two pairs changes.

### Choose a pair that survives every allowed delivery

At the camera apply the count and phase
cuts at the known j to the first original
pair. This determines n and H by the proof
above, regardless of what the other label
would give. The camera now knows the
delivery radius (1−a)ε. Around each
measured pair take the closed rectangle
obtained by allowing either coordinate to
change independently by this radius. Send
the earliest original pair for which
**every** point of its rectangle leads the
reader to j.

To see why such a pair exists, imagine one
delivery from each rectangle at the same
time. The wait remains the one already set.
For every delivered height, total error
relative to the true peak is at most ε.
The short-gap estimate of P is used only
at the camera, so it still gives the
required bounds on j and m. The original
window still bounds both starting centers
between T−.12−η and T+.02+η.

Consequently all the true-label log, speed
and phase estimates above hold with the
delivered values at this fixed wait.
The nearest index is still H+i at start i.
One bound in the comparison with a false
higher label needs updating. For delivered
x₀ we now use |x₀|≤.12+2η, comparing the
original and delivered values with the same
center. Even then

    .14(.12+2η)+3·.6π/(k−.25)+24(1+.35/k)/√k < .029.

The two starting centers are consecutive,
as are the ending centers. Hence their
mean speeds obey the same joint bound
as before. All comparisons between the
delivered pairs go through, including the
one proving that two false higher indices
differ by three.

Thus in every simultaneous delivery at
least one pair decodes correctly. If each
rectangle contained a bad delivery, choosing
those two points together would contradict
this conclusion. At least one rectangle
is safe throughout. No delivery changes
the already selected wait or start.

### A finite test at the camera

Here is a way to check a whole rectangle
with exact real arithmetic. Its height
intervals are positive by the peak bounds.
Apply −2 log(b/F) to the interval endpoints
in reverse order. Call the resulting closed
intervals X=[x₋,x₊] and Y=[y₋,y₊] for
the start and end.

A bad decision can only come from h=j+1
or h=j−1≥0. For a higher competitor its
candidate index I must be even. For a
lower competitor the true index H+i must
be odd. Ignore competitors which cannot
win under this parity rule.

At each remaining h consider variables
r=πmₕ/(y−x) and z=rx. Use the reader's
w and B for h. Check whether any integers
N≥10⁷ and I of the required parity admit

    (uₕ−2)² < r < (uₕ₊₁+2)²,
    r x₋ ≤ z ≤ r x₊,
    r y₋ ≤ z+πmₕ ≤ r y₊,
    |r−N/R| < w,
    |z+Nπ/2−Iπ| + λ|r−N/R| < B.

The lower competitor has no restriction
on its own I. Since B<π/2 the last test
already makes I the reader's nearest index.
The frequency bounds give a finite range
for N, and bounded r, X and N then give
a finite range for I. Conversely any
solution gives an actual delivery in the
rectangle by taking x=z/r, y=(z+πmₕ)/r.

For fixed h,N,I split the last inequality
into four linear inequalities by using
all choices of signs. Compare every lower
bound on z against every upper bound,
using a strict comparison if either bound
is strict. The remaining conditions on r
are just linear inequalities in one real
variable, so interval intersection decides
feasibility, including exact boundary cases.
Any feasible competitor makes the rectangle
unsafe.

### At most 11 systems per rectangle

For a competitor h put t=mₕ/mⱼ and
d=N−tn. On the same delivery its frequency
estimate is exactly t times the true label's
estimate. Write wₕ,Bₕ and wⱼ,Bⱼ for the
two rows of cutoffs. Subtract t times the
true residuals from the competing residuals.
The triangle inequality gives

    |d| < R(wₕ+t wⱼ),
    π|I−t(H+i)−d/2| + λ|d|/R < Bₕ+t Bⱼ.

These bounds use only quantities already
known to the camera and the candidate N,I.

* For the lower competitor t=1/3, so
  |d|<1.134 leaves at most three N.
  The interval for I has radius below
  .413, giving at most one I per N.
* For the higher competitor t=3, so d is
  an integer with |d|<3.4. Only even I
  matter. When |d|≥2 the radius is below
  one. When |d|=1 the center is a half
  integer and the radius is below 1.08.
  Both cases give at most one even I
  per N. For d=0 the radius is below
  1.24, allowing at most two even I.

This leaves at most 3+6+2=11 choices of
h,N,I to test, independent of the count.
