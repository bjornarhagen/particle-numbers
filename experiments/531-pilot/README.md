# 531 · Start at any of many peaks

**Two heights and one bit recover the count
even if the camera starts saving at an
unknown peak.** The allowed window contains
more than 176,000 choices at ten million
turns. It grows in proportion to the count.
The reader also learns the exact index of
the first saved peak.

A [pure-wave argument](#post-test-result-for-any-nondecreasing-square-root-timer)
shows that a bit is needed for every
nondecreasing wait of square-root size.
[A second argument](#post-test-result-without-monotonicity)
drops the monotonicity condition by using
small smooth ripples. Both concern waits
chosen from the first two consecutive
saved peaks, with the second height discarded.
The [extension to more pilots](#more-pilots-before-choosing-the-wait)
also allows adaptive probes over a short
initial span.

Keep [515's waves and camera](../515-stride/),
n≥10⁷ without a ceiling, and continuous
brightness errors up to n^(−3/2). Start
watching at launch with the same .04, .10,
.04 gates. Choose any reported maximum b₀
with −.12≤x₀≤.02 before the first x>.02,
where x=−2 log(b/F), F=exp(−5π/8).
This includes the marker itself. There
is no need to identify or remember which
maximum first fell below F.

## How it works

1. Measure b₀ and the very next maximum b₁.
   Estimate the square root of the frequency
   by P=√[π/(x₁−x₀)].
2. Set r=9/8, uⱼ=2000 rʲ. Choose the largest
   nonnegative j with uⱼ≤P, or zero if none.
   Set mⱼ=floor(30uⱼ)+1500. Discard b₁ and
   keep just the parity of j.
3. Save b₂ at mⱼ returns after b₀. This
   requires a correct local counter for
   mⱼ−1 more returns after b₁. Only b₀, b₂
   and the parity bit go to the reader.
4. At the reader put D=x₂−x₀. Of the j of
   that parity, exactly one satisfies

       uⱼ−2 < √(πmⱼ/D) < r uⱼ+2.

   Search upward until πmⱼ/D≤(uⱼ−2)².
   With the unique match use s=πmⱼ/D.
5. Take the unique integer N≥10⁷ with

       |s−N/R| < .4,
       dist(sx₀+Nπ/2, πℤ)+1.18 |s−N/R| < π/4+.236.

   Here R=5/2. Return this N and round
   N/2+Nx₀/(πR) to get the index i of b₀.

The short gap is accurate enough to set
the length of the wait. The long gap can
then measure spacing much more accurately.
These steps assume exact operations on
the stored reports. In particular b₀ is
the same value throughout.

## The window and the wait

Write k=n/R, K=4·10⁶, T=πR/2. The center
tᵢ solves ktᵢ+Δ(tᵢ)=iπ. Here Δ is the
extra phase at this camera. We have
|Δ′|,|Δ″|≤.25 and Δ(0)=Δ(2T)=0, so
|Δ|≤T/4 on [0,2T]. Adjacent centers have
spacing between π/(k+.25) and π/(k−.25).
Through time four [515](../515-stride/README.md#find-the-second-low-return)
gives one report per complete swing with

    |x−(tᵢ−T)| < η = 3.78/(k√k).

Thus reported x values increase by more
than 3.13/k and less than 3.15/k each time.
The first is near −T and one has exceeded
.02 by the first center past T+.0201, whose
swing finishes before four. The window
therefore holds more than .14k/3.15−1>.044k
reports.

For the short interval write π/(k+d) for
the true spacing with |d|≤.25. Its error
is at most 2η, giving

    |P²−k| < .25+7.56(1+.25/K)√k/3.13 < 2.42√k.

Thus P>.99√k and |P−√k|<1.5. For u=uⱼ at
the selected j we obtain

    u−1.5 < √k < ru+1.5,

also true when P<2000 since k≥K. Combining
this with 30u+1499<mⱼ≤30u+1500 gives

    26.6√k < mⱼ < 30.8√k.

Indeed 26.6r<30 and 61500/1998<30.8.
Thus the long wait spans at most

    L = 30.8π/[√K(1−.25/K)]

in center time. The final swing ends by
T+.02+η+L+2/K<4. This ensures the same
gate and peak estimates apply throughout.

## Why the bit works

First take the true j. Write τ for elapsed
center time over mⱼ returns, so |D−τ|<2η
and D>3.14mⱼ/k. The true mean frequency
πmⱼ/τ is at most k+.25. Its difference from
k+Δ′(T) is at most (f+L/2)/4, with f=.12+η.
This follows by integrating the slope error
over the wait using |tᵢ−T|≤f. Therefore

    |s−k−Δ′(T)|
      < 7.56(1+.25/K)/(26.6·3.14)+(f+L/2)/4
      < .127.                                                 (1)

In particular |s−k|<.377. The error in its
square root is below .001, so j passes the
reader's test.

For each j the reader allows D between
πmⱼ/(ru+2)² and πmⱼ/(u−2)². The next
interval with the same parity has its
upper edge below this lower edge. To see
this, expand

    (30u+1499)(r²u−2)² − (30r²u+1500)(ru+2)²
      = A u²+B u−4,
    A = r²(1499r²−1500−120−120r) > 179,
    B = 120(1−r²)−4·1499r²−4·1500r > −14371.

This is positive for u≥2000. The intervals
of each parity thus decrease to zero without
overlap. The added 1500 in the wait makes
this possible. With waits proportional to
u and zero margins, intervals two apart
would already touch at their edges.

## Count and absolute index

At the first saved center Taylor expansion
about T and (1) give

    |sx₀+π(n/2−i)+Δ(T)|
      < (k+.377)η+.127 f+f²/8 < .0191.

Combine this with [514's joint bound](../514-tolerance/README.md#a-short-inequality-for-the-ripple)

    |Δ(T)|+1.18 |Δ′(T)| < π/4+.059.

Since .0191+1.18·.127<.177, n passes both
cuts. The first cut permits at most two
consecutive integers. For those integers
the phase distances sum to π/2 and the
spacing distances sum to at least .4.
Their combined scores sum to at least twice
the strict cutoff. Hence only n passes.
Finally

    |π(i−n/2)−kx₀| ≤ T/4+kη < π/2,

proving the nearest-integer rule.

## Why simply dropping the bit fails

For any j≥0 take p=2 floor(96rʲ). Use
two pure waves with even counts n=p mₗ
for l=j,j+1 and choose i=n/2. Report

    b₀=F,   b₁=F exp[−π/(2k)],   b₂=F exp[−πR/(2p)].

These are the exact center damping values.
Since 190rʲ≤p≤192rʲ and
60000rˡ≤mₗ≤61500rˡ,

    1 < 190·60000/(RrK) ≤ k/uₗ² ≤ 192·61500/(RK) < r².

Thus both counts exceed 10⁷, P=√k selects
the indicated l, and the time bounds above
apply. Indeed on these pure waves the first
two centers are T and T+π/k and the last
is T+πR/p. By 515 each report costs less
than 2/k²<n^(−3/2). Sensor offsets can
stay constant through each measured swing
and join continuously near the dark troughs.

The two saved heights coincide exactly.
The two bit values differ. This proves
that one bit is necessary under **this
wait rule with b₁ discarded**. Other rules
could change how much must be retained.

## Checks

All 200 [test reports](tests.csv) recovered
the bin, count and index. At n=12,656,250,
√k=2250 falls exactly on a bin boundary.
Changing the signs of the sensor offsets
changed the wait in all 20 comparisons.
All eight [pairs of controls](controls.csv)
gave the predicted ambiguity without the
bit and the correct answers with it.

As in [527](../527-anchor/README.md#verification)
the driver uses 145 decimal digits. The
checker uses rational arithmetic with a
470-bit binary grid and brackets the phase
centers independently. The bounds check
that every prescribed report is possible
under the wave and sensor model. They do
not integrate the intervening oscillations.
The same truncation estimates apply, with
52 terms of the atanh series and argument
less than 1/30 for logarithms. Basic
errors under 10⁻¹³⁰ leave room for the
10⁻⁵⁵ comparison guards. The largest display
factor is 10³⁰ and the short gap exceeds
10⁻⁹ in the tables. In the controls use the
identity Rs=n to exclude both spacing
equalities exactly. Displayed heights round
down and all decisions use full values.

    python run.py 531
    python -B experiments/531-pilot/check.py --details

## Post-test result for any nondecreasing square-root timer

**No timer in the following class can use
just the two endpoints.** Keep the same
camera, errors and allowed first peak. Use
only the first height b₀ and the very next
height b₁ to choose a positive integer wait
from b₀. Then discard b₁. At b₀=F let q(y)
be the wait when

    b₁=F exp(−c/y),     c=πR/2,     y>0 real.

Thus y would be the inferred count from
this first gap on a pure wave with exact
center damping. Suppose for all sufficiently
large y that q is nondecreasing and

    0 < b ≤ β(y)=q(y)/√y ≤ B

for fixed constants b,B. Increase B to at
least one if necessary. The rule above is
one example since its P is √(y/R).

We will find distinct arbitrarily large
even counts with identical transmitted b₀
and b₂. Together with the positive rule
this makes one bit optimal in this class
when the camera can send auxiliary bits.
The argument below for nonmonotone timers
will use the larger class of smooth waves.

### Permitted pilot readings

Use pure waves with count n even, k=n/R
and the first saved peak at index n/2,
so its center time is T=πR/2. Use b₀=F.
The center damping at offset q is
F exp(−cq/n). For any sufficiently large
y and even count n satisfying

    |n−y| ≤ 1.7√y,

we may use exactly the b₁ above. Indeed
the error from the center damping at
offset one, scaled by n^(3/2), is at most

    Fc |n−y| √n/y ≤ 1.7Fc √(n/y) < .95

eventually, since F<.141 and c<3.927.
At each peak through the required wait the
scaled cost of using center damping instead
of the true maximum is at most 2FR²/√n
by [515](../515-stride/README.md#find-the-second-low-return).
This tends to zero. All swings used finish
by time four since q=O(√n). The continuous
sensor can realize the prescribed values
as in the controls above. The first saved
height is in the required window.

### Large downward changes

Set h(y)=y/q(y). It tends to infinity.
On any bounded closed interval sufficiently
far out, q takes only finitely many integer
values. Thus h rises linearly on each
plateau of q. At a jump of q the value
of h lies between its right and left
limits, in that order. This includes an
isolated intermediate value of q at the
jump. Consequently if h starts strictly
below a level and ends strictly above it,
it takes the level somewhere between. A
jump cannot skip the level on the way up.

Suppose arbitrarily far out we can find
z<w with h(z)−h(w)>4. Choose an even
integer p strictly between h(w) and h(z).
Then h passes upward through p once before
z and again after w. Indeed p tends to
infinity along such choices, so a fixed
earlier starting point has h below p.
At both passages y=pq(y) is itself an even
count. Use n=y. The counts are distinct,
both tend to infinity, and the last reports
can equal F exp(−c/p) exactly.

### All other timers

We may now suppose h(w)≥h(z)−4 whenever
w≥z are sufficiently large. For any fixed
C and y large, q changes by only a bounded
amount on [y,y+C√y]. Indeed,

    q(y) ≤ q(y+a√y) ≤ (y+C√y)/(h(y)−4)
                     = q(y)+O(1),       0≤a≤C.

The bound follows from q(y)≤B√y. Write
β=β(y). At any two points in this window
put yᵢ=y+aᵢ√y, qᵢ=q(yᵢ), hᵢ=h(yᵢ) and
βᵢ=β(yᵢ). For a₁<a₂ put A=a₂−a₁,
d=q₂−q₁. Expanding the fractions, uniformly
in this window,

    βᵢ=β+o(1),    β(h₂−h₁)=A−d/β+o(1).

Here b≤β ensures the errors tend to zero.

There are arbitrarily large y such that

    q(y+2√y)−q(y) ≥ .9β.

Otherwise start far enough out and iterate
y′=y+2√y. Since √y′−√y tends to 1, the
supposed bound would give
q(y′)/q(y)<1+.9/√y while √y′/√y>1+.95/√y.
Thus β(y′)/β(y)≤1−.04/√y eventually. The
sum of 1/√y along the iteration diverges
because each step increases √y by at most
one. This forces β to zero, contradicting b.

For these large y take C=2+4⌈4B⌉. Find
points in the window with d>0 and

    β |h₂−h₁| + 2β/d < 3.33.                                 (2)

* If h(y+2√y)≥h(y), use a₁=0,a₂=2.
  We have d/β≥.9, so the left side of
  (2) is at most 1.1+2/.9+o(1)<3.33.
* If h(y+2√y)<h(y) and h reaches or
  exceeds h(y) for some 2<a≤C,
  use a₁=0 and any a₂≥2 realizing equality.
  The upward passage property ensures such
  a point. Now d/β=A+o(1)≥2+o(1).
* Otherwise at a=2,6,10,…,C all the values
  of h lie in [h(y)−4,h(y)). Two lie in
  the same one of ⌈4B⌉ equal subintervals.
  Use these two points. Then β|h₂−h₁|≤1
  and d/β≥4−1+o(1), again giving (2).

### Turn the nearby ratios into even counts

Each interval hᵢ±1.69/βᵢ contains the
interval hᵢ±1.68/β for large y. By (2)
these smaller intervals overlap in a
length greater than 2/d. Choose p in their
overlap with pd an even integer, since
such choices are spaced 2/d apart. For
large y this p is positive.

Take n₁ to be the nearest even integer to
pq₁, using the smaller even integer at a
tie. Set n₂=n₁+pd. These are distinct
even counts. They have the same rounding
error ε=nᵢ−pqᵢ with |ε|≤1, so

    |nᵢ−yᵢ| ≤ 1+1.69√yᵢ ≤ 1.7√yᵢ

for large y. The prescribed pilot readings
are feasible. The last reports can both
equal F exp(−cq₁/n₁) because

    |q₂/n₂−q₁/n₁| = d|ε|/(n₁n₂) ≤ d/(n₁n₂).

The extra cost scaled by n₂^(3/2) is
at most Fc d√n₂/n₁, tending to zero as
d=O(1) and nᵢ/y→1. This is why rounding
both counts with the same signed error
works even when p itself is fractional.

### Example with jumps of one

Take q(y)=floor(20√y) and p=500+1/13.
The following pair has d=26.

| Pilot y | Wait q | Actual count n | n−y |
| ---: | ---: | ---: | ---: |
| 100,000,000 | 200,000 | 100,015,384 | 15,384 |
| 100,027,000 | 200,026 | 100,028,386 | 1,386 |

Here q₂n₁−q₁n₂=−16. Choose the last
height from the lower count as above.
Use F≤.141, π≤22/7 and scale the raw
bounds by n(floor(√n)+1).
Including the true peak correction, the
three costs rounded up in millionths
are at most (177,852426,177) and
(177,76946,1063). Both pilots set their
stated waits but only the identical
outer heights reach the reader.

## Post-test result without monotonicity

**One bit remains optimal even when the wait
can jump up or down arbitrarily.** Use the
same two inputs b₀,b₁ for the timer and
discard b₁. Keep only the growth assumption

    b√y ≤ q(y) ≤ B√y

for all sufficiently large real y at b₀=F,
b₁=F exp(−c/y), c=πR/2, with b>0 and B
finite. The wait is a positive integer.
The preceding proof for nondecreasing waits
used pure waves alone. Here the two examples
may have different allowed ripples.

### The possible ratios must overlap

Given y, take the open interval

    J(y)=(y−√y, y+√y).

Arbitrarily far out there must be two
different waits q₁<q₂ at y₁,y₂ such that
J(y₁)/q₁ and J(y₂)/q₂ overlap. To prove
this choose any sufficiently large Y₀≥4
and Y=Y₀(8B/b)². Cover [Y₀,Y] by J(y)
centered at points of this segment. Take
a finite subcover and group its intervals
by wait. Write U_q for the union in each
group.

Measure length in log coordinates, so an
interval with positive endpoints a,d has
length log(d/a). The sum of the lengths of
the U_q is at least log(Y/Y₀). Dividing
each U_q by its wait translates the group
in log coordinates and preserves this sum.
Yet all divided intervals lie inside

    [√Y₀/(2B), 2√Y/b],

of log length ½ log(Y/Y₀)+log(4B/b).
The sum exceeds this length by at least
log 2, forcing two different groups to
overlap. The finite cover avoids any
regularity assumption about the timer.

### Make the two ratios agree after rounding

Take p in the overlap and write r=q₂/q₁.
As Y₀ grows we have p→∞ and r≤8(B/b)².
Round pq₁ to the nearest even integer n₁,
then round r n₁ to the nearest even integer
n₂. Either tie choice works. This gives

    |n₁−y₁| ≤ √y₁+1,     |n₂−y₂| ≤ √y₂+r+1.

Both counts grow without bound. They are
eventually distinct since n₂−n₁≥n₁/q₁−1
and n₁/q₁ tends to infinity. Set

    δ=n₂−r n₁,     ξ₁=δ/(1+r),    ξ₂=−ξ₁.

Now |ξᵢ|≤.5 and (n₂+ξ₂)=r(n₁+ξ₁). We
can realize those small corrections to the
apparent counts by adjusting the phase
slopes at the marker.

### Put the corrections into actual waves

For either launch omit the subscript and
take ψ(θ)=−(ξ/2) sin(2θ) at angular distance
θ from the camera. The first four physical
derivatives a,d,g,h of ψ have absolute
values bounded by .2,.16,.128,.1024.
After removing exp(iψ) from each derivative
of the unit phase, the component bounds are

| Order | Real component | Imaginary component | Absolute bounds |
| --- | --- | --- | --- |
| 1 | 0 | a | 0, .2 |
| 2 | −a² | d | .04, .16 |
| 3 | −3ad | g−a³ | .096, .136 |
| 4 | a⁴−4ag−3d² | h−6a²d | .1808, .1408 |

Every vector has length below .25. At
time T+s we have

    Δ(T+s)=(ξ/2) sin(2s/R),
    |Δ(T+s)−ξs/R|≤|s|³/(3R³).

Because n is even and Δ(T)=0, center n/2
lies exactly at T. For any of the offsets
l=0,1,q from that center put

    s=πR l/(n+ξ).

The phase at T+s misses the desired phase
by at most |s|³/(3R³). The corresponding
center time therefore differs from T+s
by at most |s|³/[3R³(k−.25)]. Since q=O(√n),
this is O(n^(−5/2)) and all swings used
end before four for sufficiently large n.

The true maxima thus differ from

    F exp[−c l/(n+ξ)]

by O(n⁻²), using the same peak estimate
as above. Choose this expression as the
first and last reports, at l=0 and q.
The first is F and the last is identical
for the two launches because q/(n+ξ)
agrees exactly.

For the pilot use F exp(−c/y) so the actual
timer returns the selected q. The extra
error scaled by n^(3/2) is bounded by

    Fc n^(3/2) |n+ξ−y| / [y(n+ξ)] ≤ Fc(1+o(1)),

since |n−y|≤√y+O(1). This fits with room
to spare because Fc<.554. The O(n⁻²)
peak errors cost o(1) on the same scale.
Continuous errors can attain all three
reports by taking the necessary constant
offset over each measured peak and joining
at low brightness. The saved first peak
with x₀=0 is in the permitted window.

Thus two endpoints alone cannot identify
the count for every allowed launch under
any such timer. This argument still assumes
only the first two heights choose the wait
and the pilot is discarded.

### More pilots before choosing the wait

The same impossibility holds if the camera
can use all initial peaks out to an offset
o(√y), then discard those pilots. It can
also skip peaks and choose which to examine
based on pilot heights already seen. This
is a bound on the **span** of the probes,
even if there are only a few.

Here are the precise assumptions. For each
sufficiently large real y run the deterministic
timer on the synthetic sequence

    height at return l = F exp(−c l/y),    l=0,1,2,…

starting at b₀=F. Require that it selects
a wait q(y) between b√y and B√y from the
first return, before observing that distant
height. The largest inspected pilot offset
must be o(√y). Only these heights and their
chosen local offsets can control the choices.
There are no extra comparisons with the
intervening signal, earlier observations,
timestamps or absolute peak numbers. Only
b₀ and the distant height are forwarded.
The first peak may be at n/2 with measured
height F, as permitted in this experiment.

Repeat the overlap proof with the narrower
J(y)=(y−1/4,y+1/4). These intervals still
supply a finite cover. Use the same rounding,
so |n−y|≤r+1.25 and r≤8(B/b)². The first and
last reports work as above. For any pilot
offset l let sₗ be its center time minus T.
By Δ(T)=0 and |Δ′|≤.25,

    |sₗ−πR l/y| ≤ πR l |n−y|/(ny)
                     + .25π l/[k(k−.25)].                     (3)

Indeed |ksₗ−πl|≤.25sₗ and sₗ≤πl/(k−.25).
The right side is O(l/n²) uniformly. Each
synthetic pilot differs from its true peak
by at most F/2 times this bound plus 2/k².
This is o(n^(−3/2)) uniformly over the pilot
span. The sensor can realize all inspected
values simultaneously. Thus the adaptive
decisions on each launch follow exactly its
own synthetic history and produce the
specified wait.

### Other sublinear powers

More generally fix 0<γ<1 and a>0. Allow
continuous raw errors up to a n^(γ−2).
Keep the synthetic-history assumptions
above with

    b y^γ ≤ q(y) ≤ B y^γ,    largest pilot offset o(y^γ).

Two endpoints alone still fail. In fact
the same proof allows pilot offsets up to
a y^γ/[2+8(B/b)²], provided the wait is
chosen before the final measurement.

Use the narrow intervals and take
Y/Y₀=(8B/b)^(1/γ). The divided intervals
now fit between Y₀^(1−γ)/(2B) and
2Y^(1−γ)/b. Their available log length
is again smaller than log(Y/Y₀) by log 2.
The ratio r remains at most 8(B/b)².
Since p→∞, the rounded counts are distinct.
Inequality (3) gives the pilot error after
multiplying by n^(2−γ) as at most

    Fc (r+2+o(1)) l/y^γ + o(1).

Here .25R=.625 adds to r+1.25 from the
rounding. The bound is at most Fc a+o(1)
even at the larger span, below a eventually.

To match the last height adjust each ripple
slightly. With s=πR q/(n+ξ), replace ξ
**only in the ripple formula** by

    ξ / sinc(2s/R),     sinc(z)=sin(z)/z.

Since s→0 the change tends uniformly to
zero. The strict derivative bounds in the
table above persist by continuity. Still
Δ(T)=0, so (3) remains valid. Now
Δ(T+s)=ξs/R exactly, making T+s the final
center. The two center dampings agree and
the peak errors of order n⁻² are within the
budget for large counts. All swings used
finish before four, since q=o(n). The
errors are o(1/k), so the gate estimates
and admission of the first report F in
the original window persist as well.

This extension is an impossibility result
for endpoint-only reporting. The one-bit
recovery proved at the start of this study
uses γ=1/2 and a=1. Other settings, longer
pilot spans and other restrictions on the
first saved peak need separate analysis.

### A concrete limit for the first part of the wait

Take a=1, γ=1/2, b=16 and B=20. These
bounds include the original list of waits
on the synthetic histories. There P=√(y/R)
and the wait lies between (30·8/9)P and
30P+1500 for large y.

Under the same assumptions, the camera
may inspect every peak through **one
twenty-fifth of the eventual wait** before
choosing it. Two endpoints still cannot
guarantee the count.

Use J(y)=(y−.01,y+.01) in the cover.
Since |yᵢ−pqᵢ|<.01 and r is bounded,
y₂/y₁=r+o(1). Consequently

    r ≤ (20/16)√(y₂/y₁),    r ≤ 25/16+o(1).

Use the original ripples without the sinc
correction. At every offset through q the
same cubic bound as at q puts the true
peak within O(n⁻²) of F exp(−c l/(n+ξ)).
Because |n₁−pq₁|≤1 and |ξ₁|≤1/(1+r),
the effective count n₁+ξ₁ differs from
pq₁ by at most 1+1/(1+r). For the second
launch the difference is r times as large.
Thus for both,

    |nᵢ+ξᵢ−yᵢ| ≤ .01+r+r/(1+r)
                 ≤ .01+25/16+25/41+o(1).

Every inspected offset l≤q(y)/25 satisfies
l/√y≤.8. Using the exponential derivative
bound, each pilot costs at most

    Fc |n+ξ−y| n^(3/2) l / [y(n+ξ)] + o(1)
      ≤ .554 (.01+25/16+25/41) · .8 + o(1) < 1

for sufficiently large y. The common final
height and distinct counts work as before.
This is a sufficient span for the ambiguity.
We have no sharp cutoff for longer spans.

### Swap every adjacent pair of waits

Here is a check made after the proof. Take
u=floor(20√y) and q=u+(−1)ᵘ. When u goes
from even to odd the wait decreases by
one. Use the same two pilot estimates as
in the pure example, but take p=500.034.

| Pilot y | Wait q | Actual count n | n−y |
| ---: | ---: | ---: | ---: |
| 100,000,000 | 200,001 | 100,007,300 | 7,300 |
| 100,027,000 | 200,027 | 100,020,300 | −6,700 |

Both inequalities |pq−y|<√y hold. The
rounding rule gives these even counts
and ξ₁=−44200/100007, ξ₂=−ξ₁. Both ratios
q/(n+ξ) equal 100007/50006900 exactly.

To check all three readings with rational
bounds, take U=.141, C=(22/7)R/2. For
l=0,1,q let

    z=2C l/(n+ξ),    e=|ξ|(2z/R)³/[12(k−.25)].

Here z+e<.016 and T+z+e+4/k<4 in both
launches. The sine remainder bounds the
center error by e. Use 2U/k²+Ue/2 for
the brightness error bound, adding
UC|1/y−1/(n+ξ)| only at l=1. Multiply
by n(floor(√n)+1) and round up in millionths.
The bounds are (177, 404561, 306) and
(177, 371258, 306). Each fits the budget
of one million.

Remove the ripples while holding these
counts and waits fixed. The two last
center heights now differ by at least

    .14 · .99 · (3.14 R/2) |q₂/n₂−q₁/n₁| > 9·10⁻¹².

This follows from the derivative of the
exponential over the same short interval.
The true peak correction is below 2·10⁻¹⁶
on either side and each noise allowance
is below 10⁻¹². The last heights can no
longer agree. This control isolates the
effect of the ripple in this pair.
