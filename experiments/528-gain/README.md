# 528 · How much common gain can two heights tolerate?

**If |log G|≤.060/n the camera can still
read every n≥10⁷.** The sufficient coefficient
rises to .075 at n≥10¹⁰. At .095 there are
indistinguishable adjacent counts for every
even n≥10¹². The .090 target stays open.

The same unknown constant G multiplies both
true heights. Additive sensor error after
that multiplication is bounded by n^(−3/2)
in absolute units. These results concern
[515's two reports](../515-stride/) without
calibrating from earlier observations. Another
candidate launch may have another gain.

The spacing calculation divides one measured
height by the other, so the common scale drops
out except for its effect on noise. The phase
calculation compares the first height with
a fixed marker. That comparison still contains
the gain. An error of order 1/n in log gain
can mimic a fixed fraction of a return.

## Reading the pair

Use the [camera and two cuts in the plan](PLAN.md).
The camera compares measured maxima to the
nominal F=exp(−T/2), T=πR/2, R=5/2. After
the first peak strictly below F, save the
next height b. Wait m=floor(20√[π/(1−b/F)])
returns and save b′. The reader must use
the identical b for m, even if gain or noise
has moved it across a floor boundary.

With x=−2 log(b/F), x′=−2 log(b′/F),
r=mπ/(x′−x) and P=rx, list N above or
equal to the applicable floor with |r−N/R|<.4.
If P>5.62, keep only even N. Otherwise keep
those satisfying

    dist(P+Nπ/2, πℤ)+λ|r−N/R| < π/4+.2λ,

where λ=1.2772585. No upper count bound is
required. High values of P already fix parity.
Smaller values force a longer wait, improving
the spacing estimate exactly where we need it.

### What the camera selects

Suppose c≤.10 and |log G|≤c/n. Write
k=n/R and z(t)=kt+Δ(t) for the phase at
the camera. Let Z=Δ(T), D=Δ′(T). We have
|Δ′|,|Δ″|≤.25 and |Z|≤T/4. Apply [512's
bound](../512-window/README.md#a-bound-that-uses-the-slope)
in both directions around the ring at T to get

    |Z|+λ|D| ≤ B,
    B=(T−2.68+1.5394029+.1366614)/4+.110005.

Use [510's refined estimate through time four](../510-quarter/README.md#a-smaller-error-through-time-four).
For a full return centered at z(tᵢ)=iπ let
Aᵢ=exp(−tᵢ/2) and Hᵢ be the true maximum.
Then |Hᵢ/Aᵢ−1|≤2/k². By (5) there, at
every instant I is within 1/k+10/k² of
exp(−t/2) cos² z. Since |G−1|<.041/k, even
including noise the measured trace stays
within 2/k. The [gate argument](../510-quarter/PLAN.md#selection-with-continuous-error)
therefore gives |bᵢ−G Hᵢ|≤n^(−3/2) for
each corresponding measured peak.

Put yᵢ=tᵢ−T and xᵢ=−2 log(bᵢ/F).
The logarithm bound |log(1+v)|≤|v|/(1−|v|)
gives

    k^(3/2)|xᵢ−yᵢ+2 log G|
       < 4.01/√k + 2.00001/(R^(3/2) Aᵢ).                 (1)

Indeed 2 exp(.04/k)/(1−2/k²−8/k)<2.00001
covers the additive error since Aᵢ>.135.
This gives a bound of 3.78 through time four.

Let J=floor(n/2). As in 515 the centers
J−1 and J+1 are on opposite sides of T,
each at least .58/k away. For odd n even
J is that far before T. Thus all through
J−1 are high and J+1 is low, using
.08+3.78/√k<.58. The saved index j is
J+1 or J+2, always J+2 for odd n.

Up to j we have yᵢ<7.5/k because the last
phase advance needed from T is at most
2π+T/4. Bound (1) now gives 3.62. Use
xⱼ₋₂≤0, xⱼ₋₁>0 and gaps between
π/(k+.25) and π/(k−.25). Subtracting
coordinates cancels the common gain, so

    π/(1+.25/k)−7.24/√k < kx < 2π/(1−.25/k)+7.24/√k,
    3.137<kx<6.288,     0<kyⱼ<6.4.

Bounding 1−exp(−x/2) between x/2−x²/8
and x/2 gives 1.568<k(1−b/F)<3.145.
Thus 19.8√k<m<28.32√k, including the
floor. The remaining wait lasts less than
90/√k so the last swing ends before time
T+8.4/k+90/√k<4.

### Why both cuts work

Using (1) at 7.5/k and 6.4/k+90/√k after
the marker gives these bounds.

| Count floor | First error a | Last error b₁ | Phase remainder p |
| ---: | ---: | ---: | ---: |
| 10⁷ | 3.62 | 3.70 | .002 |
| 10¹⁰ | 3.61 | 3.62 | .000060 |

Write τ=tⱼ₊ₘ−tⱼ. We have
|(x′−x)−τ|<(a+b₁)/k^(3/2). Consequently
k(x′−x)/m>3.14 by the gap bound. Since
mπ/τ is k plus the average of Δ′ across
this interval and |Δ″|≤.25, for m>ℓ√k

    |r−k−D| < (a+b₁)(1+.25/k)/(3.14ℓ)
                + .25(6.4/k+45/√k).

At ℓ=19.8 this is below .15, hence |r−k|<.4.
So the list contains the true integer and at
most one adjacent candidate. Put A=π(j−n/2).
The center equation and (1) give

    |P−A+Z| < 2c/R + a/√k + (.4·6.288+.25·6.4)/k
             < 2c/R+p.

If P>5.62 then A cannot be 3π/2 at the
claimed budgets, since 3π/2+B+2c/R+p<5.62.
Otherwise kx≤5.62+.4·6.288/k. Using
1−b/F≤x/2 forces m>21.14√k, including
the floor. At ℓ=21.14 both joint margins

    π/4+.2λ − B − 2c/R − p − λ·(spacing error)

are positive. Thus the true count passes.
Two neighbors cannot pass. Their distances
modulo π add to π/2 and their absolute
spacing errors add to at least .4.

## A shared pair at .095

Take even n≥10¹². In [gain.py](gain.py)
let aⱼ be PROFILE in trillionths. Use
ψ(θ)=Σ aⱼ sin(jθ)/j with θ the angular
distance from the site. The derivative
checks below give an allowed launch with

    .70959<Z=ψ(π/2)<.71,
    .093<D=ψ′(π/2)/R<.094.

For s=0,1 use N=n+s, K=N/R, σ=(−1)ˢ
and the ripple σψ. Define

    r₀=k+.2,     W=7π/4,    x=W/r₀,
    b=F exp(−x/2),    m from this b,
    d=mπ/r₀,     b′=F exp(−(x+d)/2),
    H=π/4−Z,     Q=.2−D,
    log Gₛ=σ[H+Q(x+d/2)]/[2(K+σD)].

The lower bound x/2−x²/8 for the deficit
gives m/√k<21.39. Thus d<68/√k and

    N|log Gₛ|
      ≤1.25(1+.25/k)[H+Q(W/k+34/√k)] <.095.

Use j=floor(N/2)+2. Then π(j−N/2)=W+σπ/4.
The centers at j−2 and j−1 straddle T.
Their phase distances from T are at least
.70 on the even launch and π/2−.71 on
the odd one. These exceed the gain and
noise shifts, so j is the camera's actual
choice. All earlier returns are high.

For i=0,1 put xᵢ=x+i d and let yᵢ be
the true center time at j+i m minus T.
The phase advance from T is bounded by
W+.1+mπ and the speed is at least k−.25,
so 0<yᵢ<68/√k. Taylor expansion gives

    |(K+σD)yᵢ−r₀ xᵢ−σH| ≤ yᵢ²/8.

Since r₀−(K+σD)=σQ and K+σD≥k,
subtracting the chosen gain gives

    |yᵢ−2 log Gₛ−xᵢ| ≤ Q d/(2k)+68²/(8k²).

Both shifted times are positive since
x≥5/k. Applying exp(−t/2) costs at most
F/2 per time unit here. The correction
for each actual peak adds at most 2F/K².
Thus the required raw error at either
height, multiplied by N^(3/2), is below

    F (R+1/k)^(3/2) [ Qπm/(4√k)+300/√k ] < 1.

Here 68²/16+2.01<300. Choose errors
constant over the relevant maxima and
join them continuously at low brightness.
Both launches can report exactly b,b′
and will use the same m. This defeats any
reader given only those reports. In the
[examples](controls.csv) n is Fibonacci
and n+1 lies below the next Fibonacci number.

## A formula for the limiting threshold

Let U be the closure of the pairs (Z,D)
arising at the camera from allowed smooth
launches. This is compact since both
coordinates are bounded. For two adjacent
counts n+s choose either parity of n. Put
Aₛ=3π/2 on the odd count and allow either
π or 2π on the even count. Take the minimum

    c⋆ = min (R/2) maxₛ |Aₛ−X−Zₛ|

over these choices and (Zₛ,Dₛ)∈U, with

    π≤X≤2π,    |.4+D₁−D₀|≤2 E(X),
    E(X)=4√[X/(2π)] / [20π F R^(3/2)].

The feasible set is closed. The example
above together with necessity below shows
it is nonempty with c⋆≤.095.

**Necessity.** Suppose at c≤.10 there
are common pairs with both counts growing
without bound. The coarse estimate |r−k|<.4
already forces adjacency. Pass to a
subsequence with fixed parities and Aₛ,
convergent phase and slope pairs, and
kx→X. The gap estimate gives π≤X≤2π.
The same limit holds with either K=N/R
in place of k. The center equation and
(1) imply

    Aₛ−X−Zₛ=lim 2K log Gₛ.

Also m/√k→L=20√(2π/X). The two center
times tend to T. In (1) the limiting
upper bound is 2/(F R^(3/2)), replacing
2.00001 by its limit 2 from the logarithm
estimate. The spacing calculation with
K(x′−x)/m→π and vanishing slope drift
therefore gives

    |r−K−Dₛ| ≤ 4/(π L F R^(3/2))+o(1).

The two spacing intervals must overlap
in the limit. This gives the constraint
with E(X) and proves c≥c⋆. Thus for
any c<c⋆, sufficiently large counts are
identifiable from the pair. This argument
does not supply an efficient test of
membership in U.

**Sufficiency for ambiguity.** Neither
endpoint of the X interval minimizes.
For the odd launch alone either endpoint
costs at least (R/2)(π/2−T/4)>.10.
For c>c⋆ we can work under a smaller
budget below .10 if necessary. Increase X
a little from its minimizing value. Since
E increases, both the spacing constraint
and the gain budget now have strict slack.
Approximate the two pairs by actual smooth
launches, preserving both strict bounds.

Take n large with the chosen parity. Use
the construction above with

    r₀=k+(.4+D₀+D₁)/2,     x=X/r₀,   d=mπ/r₀,
    Hₛ=Aₛ−X−Zₛ,            Qₛ=r₀−K−Dₛ,
    log Gₛ=[Hₛ+Qₛ(x+d/2)]/[2(K+Dₛ)].

As before b fixes m. Now N|log Gₛ| tends
to (R/2)|Hₛ|<c. The two earlier centers
after gain correction have scaled coordinates
tending to X−2π<0 and X−π>0, so the
selection holds for large n. The center
expansion has error O(k⁻²) in time since
yᵢ=O(1/√k). After the gain correction
the endpoints have opposite leading shifts
of magnitude |Qₛ|d/[2(K+Dₛ)]. The true
peak correction is again O(k⁻²). Hence
the required raw errors scaled by N^(3/2)
tend to

    F R^(3/2) π L |Qₛ|/4 < 1,

since |Qₛ|=|.4+D₁−D₀|/2<E(X). Common
reports exist for all sufficiently large n
of this parity. The recovery result forces
c⋆≥.075. The value inside [.075,.095]
and behavior at equality remain open.

## Verification

The [two positive rows](tests.csv) have
joint margins above .002046 and .000676.
In the three [controls](controls.csv)
the largest upper bounds on gain coefficient
and used sensor fraction round up to
.094753413 and .997162962. The main
.10 prediction holds. The same witness
missed .090 even in the limit.

A numerical search with penalties on
derivative lengths selected coefficients
only. The [driver](gain.py) checks the four
physical derivatives of exp(iψ) by rotating
harmonics on 8192 intervals. The [replay](check.py)
uses polynomials in cos θ and 8000 intervals.
Both use the [505 argument](../505-overlap/README.md#checking-the-whole-interval).
At nodes all lengths are below .24998.
After removing the unit factor, component
curvature bounds by product rules give
interpolation error below .00001 in length.
Reflection covers the other half of the
ring. The replay also checks each example
by enclosing the actual center times about
their linear estimates and propagating the
peak correction before comparing heights.

The [table units and rounding](PLAN.md#checks-before-scoring)
apply only to output. Computations use exact
fractions except for bounded approximations
to elementary functions. The 505 π, rotation
and polynomial bounds apply unchanged. For
exponentials the tail through degree 160 is
bounded by 21·3¹⁶¹/161! and either summation
route allows 10⁸ grid units for trims and
input rounding by the factor exp(3). Square
roots use integer floors. The grids have
steps 10⁻¹⁰⁰ and 2⁻³⁶⁰ respectively.
For the examples k<2·10¹⁶, the deficit
exceeds 10⁻¹⁶ and m²<10¹⁹. Thus even the
squared counter comparison amplifies a
deficit error by less than 10³⁶. The sensor
comparisons multiply by less than 10²⁶.
Guards of 10⁻⁵⁵ and 10⁻⁴⁶ protect the
output cells and floor decisions, with
exact rational arithmetic for phase cells
that land on a boundary.

    python run.py 528
    python -B experiments/528-gain/check.py --details
