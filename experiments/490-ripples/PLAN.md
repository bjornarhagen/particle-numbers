# 490 · One reference brightness with a smooth ripple

Can one marker still count the turns when a ripple
distorts the whole movie? [489](../489-order/)
uses one reference level on a pure launch.
With a ripple, the minima can stay above zero.
We will use **local maxima** and their order.

## The reading

Use [457's damped nonlinear wave](../457-nodes/PLAN.md).
Write R=5/2, k=n/R for integer **n≥10⁶**. Use
physical distance x around the ring. Start at
exp(ikx)p(x), with velocity −5/4 times this field,
where p=exp(iψ) for smooth real periodic ψ.
Each of the first four x derivatives of p has
magnitude ≤1/4. Define

    T=πR,     M=exp(−T).

At any one fixed point observe raw brightness
I=|u|² continuously from launch. As in 489 allow
an arbitrary continuous strictly increasing change
of time preserving launch and covering the required
events. Also allow an unknown continuous strictly
increasing response to brightness. The only known
level needed is the response to M.

1. Skip the launch. Count successive local maxima.
2. At the first maximum at or below the marker,
   say number j, stop. Return **⌊j/2⌋**.

Use exact order and comparisons. We assume enough
of the continuous trace to identify each maximum
including a descending segment after it. There
is no claim about a fixed list of frames. We
supply a calibrated level and make no assumption
on the spacing of readings on either display.

Predict exact recovery. We will prove one maximum
per swing through at least 2n+2, with no spurious
extrema. The first low maximum is 2n or 2n+1.
We make no assertion here that all later peaks
stay low. They cannot affect the stop.

### Calibration

Let the comparison use the response to M(1+e)
instead. Thus e is a fixed calibration error
in **physical brightness**. We predict success
for |e|≤2/n. We also predict
stop exactly at 2n for the correct marker for
all allowed profiles when n≥10¹⁶. Sharpness
and other noise models are separate questions.

## Bound the smooth part of the moving wave

Work throughout 0≤t≤16. Write

    u=exp(−t/4+ikx) f,    A=exp(−t/2),    C=17/16,
    G(t,f)=(C−A|f|²)f,
    Kᵣ b(x) = (1/2)∫₋ᵣʳ exp(ikv)b(x+v) dv,
    f₀=[exp(ikt)p(x+t)+exp(−ikt)p(x−t)]/2.

By [456's characteristic formula](../456-ripple/PLAN.md#a-bound-uniform-in-position-and-phase),

    f=f₀−Kₜp + ∫₀ᵗ K_{t−s}G(s,f(s)) ds.                    (1)

For any b, use the uniform bound r‖b‖ on Kᵣ b
or, by parts, (‖b‖+r‖b′‖)/k. Use these also
after spatial differentiation. The local smooth
solution can be continued while these norms stay
bounded by the same integral comparison and
local construction as in 456. Equivalently use
(1) directly on continuous functions of time
with four continuous spatial derivatives. The
cubic is locally Lipschitz in that norm and the
integral on a short new time interval is a
contraction on a bounded ball, with earlier
times fixed. Bounded norms give uniform bounds
on the contribution from earlier times.

Here are the bounds we need on
bᵣ=‖∂ₓʳ f‖ and gᵣ=‖∂ₓʳ G(t,f)‖.
Put V=exp(1.25t). Assume up to a possible
first exit that

    b₀≤1.01, b₁≤.27, b₂≤1, b₃≤.26+100V/k, b₄≤100V.

In the radial and perpendicular directions
the differential of G has eigenvalues C−3A|f|²
and C−A|f|². Its norm is at most

    L=C+.94 max(1−t/.75,0) ≤ 2.01.

In fact it is also at most 2, since 3·1.01²−C<2.
Use convexity of A on [0,.75], exp(−.375)<.688,
then monotonicity. Thus the product rule gives

    g₀≤1.08,   g₁≤.54,   g₂≤2+6·1.01·.27²<2.5,
    g₃≤2b₃+18·1.01·.27+6·.27³<2b₃+6,
    g₄≤L b₄+24·1.01·.27 b₃+18·1.01+36·.27²
        ≤L b₄+7b₃+21.

The weight V is for the last two derivatives
only. With r=t−s,

    ∫₀ᵗ r L(s)V(s) ds/V(t)
       ≤ C/1.25²+.30·.94·.75/2 < .786,                     (2)

because r exp(−1.25r)≤.30. With L replaced
by 1 the bound is 1/1.25², or 1/1.25 if r
is also removed.

Set D=7·.26+21, E=2·.26+6. Apply the length
bound in (1) at order four, integration by parts
at orders three and two, and (2). In these orders
we get respectively

    b₄/V ≤ .25+100·.786+(D+700/k)/1.25² < 100,
    b₃ ≤ .25+(4.25+16E+128D)/k
          +(V/k)[200/(1.25k)+100·.786+700/(1.25²k)],
    b₂ ≤ .25+(4.25+16·2.5+128E)/k+200V/(1.25²k²).

The last two are strictly within the stated
bounds by k≥400000, V≤exp(20)<4.86·10⁸.
For the remaining orders use the same integration
by parts to obtain

    ‖f−f₀‖≤(5+16·1.08+128·.54)/k < 92/k,
    ‖∂ₓ(f−f₀)‖≤(4.25+16·.54+128·2.5)/k < 333/k.

This excludes a first exit.

## The extrema of the raw signal

Write

    Δ=[ψ(x+t)−ψ(x−t)]/2,    z=kt+Δ,
    U=exp(i[ψ(x+t)+ψ(x−t)]/2).

Then f₀=U cos z and |z′−k|≤.25 by |ψ′|≤.25,
here with a time derivative. Differentiating (1)
once and twice in time gives

    |fₜ+k U sin z| < 19,      |fₜₜ+k² U cos z| < 19k.

Indeed one derivative of K gives the endpoint
average. Two give a bound k‖b‖+‖b′‖. Thus
the costs are bounded above by

    .25+1+16·1.08,
    .5k+.25+k+.25+1.08+16(1.08k+.54)

respectively, including the new term G(t,f(t))
in the second derivative. Differentiating
I=A|f|² now yields

    |I′/A+k sin(2z)|<224,   |I″/A+2k² cos(2z)|<302k.         (3)

For instance the second bound follows by adding
2(19·1.01+92)k, 2·19(2k+19), 2(k+19)·1.01
and 1.01²/4.

The phase z increases strictly. On windows of
radius π/8 around each multiple of π/2 the
curvature has the sign of −cos(2z). Elsewhere
the derivative has the sign of −sin(2z).
At the edges of each window the two derivative
signs are opposite. Hence each window about jπ
contains one strict maximum and each halfway
window one strict minimum. The initial window
starts at launch with I′=−5/2 and negative
curvature, so gives no extra turn. At t=2T the
two incoming points coincide on the ring,
Δ=0 and z=2nπ. Even the window for 2n+2 finishes
by 2T+3π/(k−.25)<16. The unknown response and
clock preserve all these extrema and their order.

## Heights near the marker

The bound 92/k alone would not suffice to compare
neighboring peak heights. Put

    c=−1+17t/32−3(1−A)/4.

We claim

    |f−U(cos z+c sin z/k)| < 107000/k².                    (4)

To see the cancellation, in (1) replace G(t,f)
by G(t,f₀). The difference has uniform norm
≤184/k and first spatial derivative ≤810/k
using 2·333+6·1.01·.25·92<810. Integration
by parts then costs at most
(16·184+128·810)/k².

Integrate the remaining K terms by parts twice.
Keep the first endpoint differences only.
The discarded terms cost at most
(‖b′‖+r‖b″‖)/k² in each Kᵣ b.
This costs 4.25/k² for p and
(16·.5+128·.875)/k² for the force on f₀ by
the same product estimates. The velocity term
contributes −U sin z/k. In the force use the
four coefficients of exp(ijks) at time s,

    hσ=(C−3A/4)p(x+σs)/2,
    h_{3σ}=−A p(x+σs)² conj(p(x−σs))/8,     σ=±1,

where A is evaluated at s. The right and left
endpoints carry factors σ exp(iσk(t−s))/(2ik).
At j=σ the starting point stays fixed at x+σt.
The sum of these terms integrates to

    (U sin z)/(2k) ∫₀ᵗ (C−3 exp(−s/2)/4) ds.

For the six other pairs integrate by parts in s.
On each incoming edge the coefficient has
magnitude ≤.54 and derivative magnitude ≤.5
by |p′|≤.25 and relative speeds at most two.
Since |j−σ|≥2 their total cost is at most

    6(2·.54+16·.5)/(4k²)<14/k².

Together these bounds give (4).

Let tⱼ solve z(tⱼ)=jπ and put Aⱼ=exp(−tⱼ/2).
Let Hⱼ be the true local maximum. For each
j=1,…,2n+2 we get

    |Hⱼ/Aⱼ−1|<220000/k².                                   (5)

For the lower bound evaluate (4) at tⱼ.
For the upper bound write r=|sin z|, v=z−jπ
within the peak window. Since |c|≤7, squaring
(4) gives

    I/A≤1−r²+14r/k+(49+216000)/k².

Here |v|≤2r and |t−tⱼ|≤|v|/(k−.25).
By the exponential series A/Aⱼ≤1+2r/k.
The added term costs at most 2·1.01²r/k.
Complete the square in −r²+17r/k to obtain (5).

Consecutive centers are separated by at least
π/(k+.25). Write b=π/[2(k+.25)], q=220000/k².
Then

    j≤2n−1   ⇒   Hⱼ/M≥(1+b)(1−q)>1+2/n,
    j=2n+1   ⇒   Hⱼ/M≤(1−b+b²/2)(1+q)<1−2/n.

Use 1.57<kb<1.571, kq≤.55. The same upper
estimate relative to launch bounds H₁ and all
later relevant maxima below one. This proves
the reader and the calibration claim, regardless
of which side contains peak 2n. The sign of the
comparison determines which peak ends the count,
but either choice recovers n.

## Which of the two peaks stops the count?

This extra calculation is for n≥10¹⁶ only.
Put S=ψ′(x+t)+ψ′(x−t), s=sin z, w=cos z,
B=1+5(1−A)/16, J=I/A. Extend
[457's next order](../457-nodes/PLAN.md#approximate-the-moving-field)
again to get

    D₂=B w²−(ks−cw)²+c²s²−A s²w²/4−c S s w,
    |k²(J−1)−D₂|≤5·10¹⁴/k.                                 (6)

Keep 457's coefficients and cancellations exactly.
Through time 16 the derivative bounds in that
proof, summed over modes, can be replaced by

| order of 1/k | value | derivative 1 | 2 | 3 |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | .25 | .25 | .25 |
| 1 | 7 | 3 | 3 | 3 |
| 2 | 27 | 13 | 13 | 15 |
| 3 | 1 | 2 | 3 | 5 |

For the products take bounds (7,17/32,3/16,3/32)
on c, (25,4,2,1) on P=(1−c²)/2+(5−6A)/32,
and keep (1,2,3,5,11)/32 for 457's third
harmonic through order four. The same norm
of value plus first spatial derivative, after
removing the carrier, bounds the change from
the leading field by 10.1/k. The part starting
at order two costs ≤40.1/k². Thus the full
residual times k² is bounded by

    (C+3·1.25²)40.1 + 3·1.25·10.1² + 10.1³/k
       + 2(13+15)+8(2+3)+2(3+5)/k <720.

The velocity error at launch costs at most
[13+13+3(1+2)+(2+3)/k]/k²<36/k².
The initial field error is at most 1/k³ in
absolute value. Integration by parts as in
457 gives total contribution at most

    [1+16·36+720(1+255/2)]/k³=93097/k³.

The true and approximate fields after removing
the damping have magnitudes below 1.01. Hence
the remaining force comparison uses L above.
Divide the characteristic bound for the field
error by V and take the supremum. By (2), this
supremum is bounded by 93097/k³ plus .786 times
itself. Thus the field error is below 2.2·10¹⁴/k³.
Drop order three at cost ≤1/k³ and square the
lengths, costing a factor ≤2.02. Products
omitted after order two cost at most
(2·7·27+27²/k)/k³. This proves (6).

At t=2T put c₀=c(2T), B₀=B(2T) and define

    κ=B₀−c₀/2+1/16,     −1.93<κ<−1.92.

We claim

    |k²(H₂ₙ/M−1)−κ|≤5.1·10¹⁴/k.                             (7)

Repeat [485's peak estimate](../485-lap/PLAN.md#what-happens-right-at-the-boundary)
at time 2T. Write y=k(z−2nπ). The scaled
brightness k²(I/M−1) is at least −50 at y=0.
It is at most 150−.2y²+1.01|y| throughout
the peak window by (6), using
(ks−cw)²≥k²s²/2−c², |s|≥2|y|/(πk) and
A/M≤1+|y|/k². Thus the peak has |y|<100.

In that range |t−2T|≤101/k² and
|k²(t−2T)−y|≤26/k. Replace ks−cw by y−c₀.
The error is at most (100³/6+7·100²/2+54)/k²
<202000/k², costing ≤1/k after squaring.
Replacing B w² by B₀ costs ≤14000/k²,
and the last three terms in D₂ cost at most
49.25·100²/k²+350/k. Thus |k²(J−1)|<12000.
As in 485, |A/M−1|≤51/k²,
|k²(A/M−1)+y/2|≤14/k and the cross term
costs ≤51·12000/k². Consequently the scaled
brightness differs from

    B₀−(y−c₀)²−y/2

by at most 5.1·10¹⁴/k. The maximum of this
quadratic is κ at y=c₀−1/4. This proves (7)
and in particular shows H₂ₙ<M at these counts.

## Checks before scoring

Use n=10⁶,1346269,102334155,10¹²,10¹⁶,10¹⁸
in order. At each take d=−.1,0,.1, with
ψ=d sin(3x/R) as in [471](../471-early/PLAN.md#two-sites-at-opposite-ends)
and camera x=0. Then take l=−1,0,1 and j=2n+l.
In `tests.csv` give 54 rows

    n,d10,l,offset,center,low,high,minus,exact,plus

Use d10=10d. Solve for τ=tⱼ−2T by

    kτ+d sin(3τ/R)=lπ.

Give n²(tⱼ−jπ/k), center=n(exp(−τ/2)−1) and
the two limits center±220000n exp(−τ/2)/k²,
in units of 10⁻⁹. Round down except round high
up. This bounds n(Hⱼ/M−1) by (5). Compare
that interval with −2,0,2 respectively to
obtain minus,exact,plus. Give +1 if strictly
above and −1 if strictly below. Give zero if
the interval contains the comparison value.
Use unrounded bounds throughout.

* Predict offset zero if dl=0. Otherwise
  its sign is opposite to dl and its magnitude
  in (2.35,2.36).
* Predict center zero for l=0. For l=±1 its
  sign is opposite to l and its magnitude
  in (3.926,3.928).
* At l=−1 predict all three signs +1. At
  l=1 predict all three −1. At l=0 predict
  +1,0,−1 with just this coarse bound, even
  where the refinement can resolve the sign.

For the refined check take n=10¹⁶,10¹⁷,10¹⁸.
For all allowed phases compare the true peak
to the reading at the exact phase center 2T.
In `controls.csv` give three rows

    n,peak,low,high,fixed,lower,upper

Bound k²(I/M−1) first at the peak by κ
with radius 5.1·10¹⁴/k. Then use the center
B₀−c₀² with radius 5·10¹⁴/k at time 2T
by (6). Give centers followed by limits, in
the same units and rounding as before, with
both upper limits rounded up. Predict the
first interval inside (−2.1,−1.7) and the
second inside (−43,−41). Thus at the
displaced marker M(1−3/k²) the two readings
should give opposite comparisons. This tests
the cost of treating a phase center as a peak.

Use two independent standard Python routes
with rational enclosures. The driver uses
Machin's formula, direct exponential and sine,
contracting iteration for τ, and product bounds
in derivatives. The checker uses π from the
arctangents of 1/2 and 1/3, reciprocal exponential,
sinc, bisection of the scaled offset and ordinary
series multiplication for the coefficient
bounds. Check scalar guards, all signs and
rounding, including the open calls. Leave
insufficient precision or disagreement open.
Retain forecast misses. Verify every row by
default and give extra reporting with
`--details`.
