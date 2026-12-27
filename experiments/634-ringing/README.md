# 634 · The same wave reverses its answer

**The early comparison reverses
for every allowed input.** In the
same launch the receiver can first
give the right sign, then a positive
reading for either class, then the
wrong sign for both. The original
rule works again if we know we are
in the last window and invert it.

The calculation uses exactly the
[631 setup](../631-balance/) with
no new interaction. It also implies
an intermediate time at which even
two exact analog intensity readings
can agree.

## Three windows in the same run

Take h=1/128. Use arbitrary A in
[.1,.2], B=A+σ/40 with σ=±1,
independent 1% mask gain errors
and pulse shifts of up to h/4.
Read the real receiver intensity
U=C² at any position from 11h to
13h. Each window has radius h/2
in time. Bounds survive any passive
nonnegative average of total weight
one over that window and aperture.

| Center | Sign of U−1 for σ=−1 | Sign for σ=+1 | Minimum raw distance from one |
| ---: | ---: | ---: | ---: |
| 31.5h | − | + | 5.1791952·10⁻⁸ |
| 1.8 | + | + | 4.189830·10⁻⁹ |
| 2.8 | + | − | 1.5633587·10⁻⁸ |

Thus the first and last rules both
work with additive intensity error
10⁻⁸. All three sign statements
survive a common 4·10⁻⁹ error.
An observer who only sees a sign
and has lost track of the window
cannot always tell which pulse was
larger. The middle signs alone
say nothing about whether the full
field retains a distinction.

## Why the older influence reverses first

The vacuum C=1 has a restoring
force. Write u=C−1 and D=1−C².
The exact equations are

    (□+2)u=−C(g₁v²−g₂w²)−3u²−u³,
    (□+1)v=(g₁D−16v²)v,
    (□+1)w=(−g₂D−16w²)w,

with □=∂tt−∂xx. In 631 a short
wave integral bound treated the
whole restoring force as a cost.
Here we include its linear part
in the propagation itself.

### The signed integral

For zero initial data, (□+μ²)⁻¹
acting forward in time integrates
the source over the past cone with
weight K(y)/2, where

    y=μ²(Δt²−Δx²)/4,
    K(y)=J₀(2√y)=Σ[k≥0] (−y)ᵏ/(k!)².

Here Δt, Δx are separations from
the source point. Use a periodic
extension, with no wraparound in
the times considered. To verify
the formula put r=Δt+Δx and
s=Δt−Δx. Inside the cone
4∂rs K=μ²(yK″+K′)=−μ²K by
the series. Extend K/2 by zero
outside r,s≥0. Its constant value
1/2 along both edges leaves only
2δ(r)δ(s) on applying □+μ².
The Jacobian converts this to one
unit impulse in time and space.

The [Bessel series](https://dlmf.nist.gov/10.2.E2)
and [integral representation](https://dlmf.nist.gov/10.9.E1)
give |K|≤1 on y≥0. Indeed K is
the mean of cos(2√y cos θ) for
θ from 0 to π. From the series
K′(y)=−∫₀¹ K(sy) ds. Thus
|K′|≤1 and |K″|≤1/2.

The two arriving disturbances
start with opposite signs. Their
weights need not keep those signs.
When K has already changed sign for
the older contribution, both drives
can give a positive reading. Once
both weights have changed sign, the
two drives again compete.

## Bounding both carriers and the feedback

Use any h=1/m≤1/96, gains cᵢ
within 5% of one, latest reading
time T≤3+h/2. Recall

    f(s)=cos⁸(πs/2) on |s|≤1, zero otherwise,
    g₁=c₁ f(x/h),      g₂=c₂ f(x/h−6),
    L=∫f,      P=∫f²,     R=∫f³,
    Q=h²LP,    M=c₁A²+c₂B²<.1.

These are the same two pulses
from [631](../631-balance/README.md#the-arrangement),
with their centers initially near
4h and 26h and velocities equal
to their spatial derivatives. Let
V,W denote the left-moving massless
solutions obtained by translating
the initial data by −t.

We claim for 0≤t≤T that

    |v−V|≤k A h t,    |w−W|≤k B h t,    |u|≤Q M,
    k=.42.

Use these bounds as a bootstrap.
The two moving-wave errors and
their first time derivatives start
at zero, so the initial estimates
hold locally. Write χ=k h T,
ζ=Q/10<.001. Then |D|≤.002001.
In

    (□+1)(v−V)=−V−16v³+g₁D v

use the signed integral with
absolute weight at most 1/2.
The free V costs A h t L/2.
For the cubic term expand the cube
of |V|+Aχ. On each time slice
the first three terms use the
integrals of |V|³, |V|² and |V|.
The last constant term uses the
cone area t². The coupling term
uses the mask integral c₁hL.
Dividing the total by A h t gives
an upper bound

    [L+16·.225² (R+3χP+3χ²L+χ³T/h)
       +1.05·.002001(1+χ)L]/2 < .42.

For example at h=1/96, T=3+h/2
this bound is below .412. It
decreases with h and T decreasing.
The argument for w is identical.

### What reaches the receiver

At a fixed point of the first mask
the free pulse is supported only at
times ≤6.25h, and on the second
mask the second pulse only at
times ≤22.25h. Use the larger time
for both cross terms. On the first
mask this gives

    ∫₀ᵀ |v²−V²| dt ≤ A² hP η,
    η = [2Lk·22.25 h² + k²h T³/3]/P,

and similarly for w. Indeed the
cross term uses ∫|V|dt≤AhL and
the tail square uses ∫₀ᵀ t² dt.
After integrating the masks this
costs at most Q M η in 2u.

For the full forced response, the
absolute squared carriers cost
at most Q M(1+η). Multiplication
by C costs a factor 1+ζ. The terms
3u²+u³ contribute at most
(3+ζ)ζ Q M T² since the cone
area is bounded by T². Thus

    2|u| ≤ Q M H,
    H = (1+ζ)(1+η)+(3+ζ)ζ T² < 2.

The worst h and T above suffice
for this inequality too. This
improves the bootstrap, proving
all three bounds by continuity.

To compare with the response to
−g₁V²+g₂W² alone, keep just
the excess costs. They are at
most Q M times (1+ζ)η for the
squared carrier errors, ζ for
replacing C by one on the free
drives, and (3+ζ)ζ T² for the
remaining restoring force. Add
u²≤ζ Q M to pass to U−1.
Consequently

    U−1 = Q(−c₁ A² K₁ + c₂ B² K₂)+error,
    |error| ≤ Q M (H−1+ζ).

Here K₁,K₂ are averages of K
weighted by the nonnegative free
drives with their amplitudes and
signs removed. The formula is for
observation windows after the two
free drives lie inside each cone.
This inclusion and the averages
are bounded next.

## Enclosing a whole window

For center t₀ set T=t₀+h/2.
Use the following bounds on the
source time divided by h and
source-to-sensor distance divided
by h, including both position
errors and the entire aperture.

| Source | Time [a,b] | Distance [l,r] |
| --- | ---: | ---: |
| First | [1.75,6.25] | [10,14] |
| Second | [17.75,22.25] | [4,8] |

All windows obey t₀−h/2≥(b+r)h,
giving full inclusion. The receiver
uses μ²=2. Thus

    ((t₀−h/2−bh)²−r²h²)/2 ≤ y ≤ ((T−ah)²−l²h²)/2.

Write c,d for the midpoint and
radius of this interval. Evaluate
the series for K through degree 18
at c and differentiate that same
polynomial for K′. For 0≤c≤5
each tail costs less than 10⁻¹⁸
by the alternating series bound
on terms from index 19. Use the
Taylor estimate

    |K(y)−K(c)| ≤ d |K′(c)| + d²/4.

Every average Kᵢ stays in this
interval with both series errors
included. Multiply by the two
extreme gains, preserving the signs
in the formula for U−1. Widen each
coefficient by (1+p/100)(H−1+ζ)
on each side if the gain tolerance
is p percent. This pays for the
entire error after multiplying by
the squared amplitudes and Q.
Extremize the resulting quadratics
over A∈[.1,.2], B=A+σ/40. Endpoints
and any interior vertex suffice.

## A real-valued tie after the comparison

This is an additional conclusion
after the plan. Hold A, the two
gains, launch shifts and aperture
fixed. Compare σ=+1 with σ=−1.
The early and late orderings in
the table already imply a tie by
continuity. In fact it occurs for
some common center between 1.7
and 2.1 at the main settings.

The first free drive cancels in
the difference. The free second
drive's weight K₂ is also identical
in both trials since only the
amplitude changes. Write b=1/40.
The difference divided by 4AbQ
is c₂K₂ up to an error at most

    1.01 (H−1+ζ) (4A²+2b²)/(4Ab)
       ≤ 1.01 (H−1+ζ) · 129/16.

The two squared pulse differences
need no assumption of independent
motion. Both nonlinear errors were
retained. Here A/b+b/(2A) is
largest at A=.2.

At t₀=1.7 the second source gives
0≤y≤1.23 and H−1+ζ<.008.
At t₀=2.1 it gives 1.84≤y≤2
and H−1+ζ<.013. These follow by
substitution in the displayed
intervals. On [0,2] the alternating
series gives K′(y)≤−1+y/2≤0.
Truncation at degree three gives
K(1.23)>.095, and degree four gives
K(1.84)<−.14. Since c₂≥.99, the
two differences have strictly
opposite signs throughout their
respective windows.

This proves a common-time tie
for any fixed sensor position,
or for a common normalized aperture
translated continuously in time.
The tie can depend on the aperture
and on A. We have not proved that
two entire fields or movies agree.

## Sensitivity and checks

All [primary predictions](PLAN.md)
passed. The [84 tests](tests.csv)
compare the same noise budget of
10⁻⁸ early and late. Both signs
passed at the following tested m.

| Gain errors | Certified m |
| --- | --- |
| 0% | 104,112,120,128,136,144,152,160 |
| 1% | 112,120,128,136,144,152,160 |
| 5% | None |

The remaining tested combinations
lack this joint certificate.
The [322 controls](controls.csv)
scan centers in increments of .01
with 1% gains and m=128. For each
sampled center these are the signs
certified throughout the window,
before adding sensor noise.

| Sampled centers | σ=−1 | σ=+1 |
| --- | --- | --- |
| 1.40…1.69 | Unresolved | + |
| 1.70…1.90 | + | + |
| 1.91…2.54 | + | Unresolved |
| 2.55…3.00 | + | − |

The window width 1/128 is smaller
than the step between centers.
The controls leave the intervening
gaps open. Their endpoints are
not estimates of unique crossing
times.

As in [631](../631-balance/),
energy grows as 1/h with shrinking
pulses. The useful signal scale
Q falls as h². At fixed observation
time the relative tail cost η
falls as O(h), without making a
weaker absolute signal easier to
resolve. Even at m=128, the late
time center 2.8 with tolerance
1/256 requires total timing error
below about .14% of elapsed time.
The same clock error in absolute
units works early. At 10⁻⁸ raw
intensity tolerance, uniform
rounding alone on [0,2) would
require 27 bits. These are costs
of a sufficient design, without
an implemented sensor.

The [driver](ringing.py) computes
the series by recurrence and finds
quadratic extrema. The [checker](check.py)
uses factorial sums, source-box
corners and tests nonnegativity of
the shifted quadratic at each
proposed rounding boundary. Both
use rational arithmetic. The proofs
above supply the continuous bounds
and the additional tie argument.

    python run.py 634
    python -B experiments/634-ringing/check.py --details
