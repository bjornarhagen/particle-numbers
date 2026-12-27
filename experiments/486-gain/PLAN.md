# 486 · If damping is unknown, what sets the scale?

In [483](../483-drift/) the decay of the peaks
exposes a slow clock. Now let both friction and clock
rate be uncertain. Can one more turn be hidden?

## What stays fixed

Use [452's pure launch](../452-native/) with **one
change**. Allow the coefficient σ of the first time
derivative to be anywhere in [.4,.6], including
the original .5. For R=5/2, n≥10⁶, k=n/R and
v=5/4 the raw amplitude f satisfies

    f″+σf′+(k²−1)f+f³=0,     f(0)=1,    f′(0)=−v.

In particular the push v remains known in physical
units. Brightness is I=f². A detector may multiply
I by an unknown positive constant gain. Divide by its
launch reading. Allow an arbitrary unknown positive
constant rate for the clock, starting at launch.
Use exact processing.

Predict the following.

* Even comparing whole movies for **all future
  time**, n and n+1 can agree within 27/n² if
  each possible explanation may use its own
  friction and rate.
* One camera can still recover the count. Watch for
  the first reported brightness .5, then read at
  three and four times that elapsed time. Allow a
  continuous normalized report differing from I by
  at most .05/n². Here normalization means dividing
  by the launch reading, keeping the damping in the
  signal. Allow total physical timing error .01/n³
  on each later reading relative to its intended
  multiple. This includes any error in recording
  the event time. The rule uses continuous monitoring
  up to the event. The cost bounds are in true units
  without assuming n enters the decoder.

A sufficient alternative for the sensor is absolute
errors .015/n² times the true gain at all times including
launch. Indeed I≤1.001 by the energy bound below, so
the error after division is at most .015(1+1.001)/(n²−.015).
The clock rate cancels because both later times
are multiples of one elapsed time.

With an exact continuous trace there is a short
alternative. Near launch take the positive square
root after dividing by gain. Its first derivative
is −v times the ratio of physical to displayed time,
calibrating the clock. The second derivative in
physical time equals σv−k², so use .5 in place of
σ and round R times the resulting positive root
for k. The error in k² is at most .125. A bound
on reading errors alone gives no corresponding
bound on derivatives.

## Cancel the damping difference

Put λ=√(k²−1−σ²/4), h=1/λ, u=λt in physical
time t, z=σh, l=v−σ/2. Define Y by f=exp(−zu/2)Y.
Then

    Y″+Y=−h²exp(−zu)Y³,    Y(0)=1,     Y′(0)=−lh.

As in [483](../483-drift/PLAN.md#match-the-oscillations),
Y²+Y′²+h²exp(−zu)Y⁴/2 decreases, so
Y²≤1+1.61h², |Y|≤M=1.001. Also 2.5<nh<2.50001.

At n use σ=.5. For m=n+1 put K=m/R,

    s=√[(K²−1)/(k²−1)].

For m multiply σ by s and divide physical time by
s at every reading. This keeps σ within the allowed
range. The new frequency is sλ, so u and z agree
exactly. Write H=h/s and δ=h−H. We have

    .99999<n(s−1)<1.00001,     2.4999<n²δ<2.5001.

Indeed s is the ratio of √(k²−1) at the two counts.
Its derivative before taking this ratio lies between
.4 and .400001 with respect to count, and
δ=h(s−1)/s.

Let D be the supremum of |Yₘ−Yₙ| over u≥0.
Subtracting the two sine-kernel formulas, their
initial derivatives differ by vδ. Since
∫₀^∞ exp(−zu)du=2/h,

    D ≤ vδ+4M³δ+6M²h D,      D<5.3δ.

Thus the raw movies differ everywhere by at most
2M·5.3δ<27/n². Errors of 14/(n+1)² in each movie
suffice for identical midpoint readings. This
compares different clocks and frictions. With
known friction .5 the [late separation of 483](../483-drift/)
is much larger in its clock range.

At u=π/4 the match is close but imperfect. For
0≤u≤π/4 the same integral gives

    |Yₘ−Yₙ−vδ sin u| ≤ u(2hM³δ+3M²h²D) < 2hδ.

Both fields are within 1.06h of cos u by the
estimate below. Factoring the difference of
squares and using 1−exp(−zu)≤.4h gives

    |Iₘ(t/s)−Iₙ(t)−vδ| < 8hδ       at t=πh/4.                (1)

## Two readings after half brightness

Here σ can again be arbitrary in [.4,.6].
Set a=π/4. If the event occurs at physical time T,
request readings at 3T and 4T. Use the reports
including any timing errors to form

    D₃=.5−report₃,      D₄=1−report₄.

We claim the expansions

    |D₃−2vh−(3a−1)z+P₃(h,z)| < .05h²,
    |D₄−4az+P₄(h,z)|          < .05h²,                         (2)
    P₃(x,y)=(2v²−1/4)x²+(6a+1)vxy+(6a²−3a/2−1)y²,
    P₄(x,y)=−8v²x²+12v(1−a)xy+(4a²+8a−4)y².

The fourth multiple is near a return. The main loss
there measures friction times elapsed time.
At the third multiple the push still contributes.
Subtract the friction term, then correct once,

    β=(3a−1)/(4a),          x=(D₃−βD₄)/(2v),       y=D₄/(4a),
    ĥ=x+[P₃(x,y)−βP₄(x,y)]/(2v).

Round R/ĥ to the nearest integer.

### Check the early shape

For 0≤u≤4 let C=cos u, S=sin u,
G=3uS/8+CS²/8. Integration gives
|Y−C|, |Y′+S| ≤ 1.05h+4h²M³ < 1.06h.
Replacing exp(−zu)Y³ by C³ costs at most
(3M²·1.06+2.4)h inside the integral. The sine
convolution of C³ equals G by the triple-angle
identity. Therefore

    |Y−(C−lhS−h²G)| < 23h³.

Write B(u)=I(hu) and use primes in u. Then

    |B−[C²+hF+h²J]| < 70h³,      |B′+2CS|<8h,
    F=−2lCS−σuC²,
    J=l²S²−2CG+2σluCS+σ²u² C²/2.

For the first estimate, squaring costs at most
(2.01·23+2·1.05·1.625+1.625²h)h³ in errors
and dropped terms. Expanding the damping factor
adds at most (2.4³/6+1.05·2.4²/2+
(1.05²+3.25)·2.4)h³. For the derivative
differentiate exp(−zu)Y² and use the first
bounds on Y and Y′. On this interval

    |F|≤3.45,    |F′|≤5.1,    |F″|≤10.2,
    |G|≤1.625,   |G′|≤2.25,   |J|≤10,    |J′|≤19.

### Check the event and later times

Let A=l+σa/2=v+σ(a−1)/2, g=J(a)−A F′(a),
u*=a−Ah+gh². We have 0<A<1.21, |g|<17,
|u*−a|<1.22h. At j=1,3,4 expand B(ju*) as

    C² + h[F+j A sin(2ja)]
       + h²[J−j A F′−j g sin(2ja)−j²A² cos(2ja)]

with functions evaluated at ja. At j=1 both
corrections vanish. At j=3 use

    J(3a)+3J(a)=2l²−1/4+3σ²a²,    F′(3a)+F′(a)=−σ(1+2a).

So the second coefficient is
2l²−1/4+3σ²a²+3Aσ(1+2a).
At j=4 it is −16A²+8vA+8σ²a².
Substituting for A and l gives (2).
The remainder is bounded by
1400h³, and 200h³ suffices for j=1. Indeed, writing
L=1.22j, its cost in units of h³ is at most

    70 + 4L³/6 + j²(2·1.21·17+17²h)
       + j·17·5.1 + L²·10.2/2 + L·19.

At j=1 drop the j² term since cos(2a)=0.

The first crossing of the report lies in
|u−a|≤.01 by continuity, since its distance from
cos²u is below .00002. There the true brightness
derivative is below −.99. With reading error
.05/n²<.008h² the mean value theorem gives

    |T/h−u*|≤(200h+.008)h²/.99 < .0086h².

A later timing error adds at most .01/(nh)³ times
h², hence less than .00064h² in u. The reading
times still lie in [0,4] in u. The total error in
(2), divided by h², is below

    1400h+.008+1.001(4·.0086+.00064) < .05.

Thus timing must preserve the required multiples
to the specified accuracy. In particular the clock
rate may be unknown but cannot vary arbitrarily
within this run.

### Inversion

We have 0<β<.44, |P₃(h,z)|<10h²,
|P₄(h,z)|≤12.5h². Therefore

    |x−h|<6.3h²,    |y−z|<4h².

For inputs bounded by 1.001h and .601h in
magnitude, the two partial derivatives of P₃
are at most 13h each, and those of P₄ at most
27h,9h. Thus changing arguments from (h,z) to
(x,y) in the correction to x costs at most 91h³.
Combining with (2) gives

    |ĥ−h|<(.05·1.44/(2v)+91h)h²<.0291h².

Since k−λ≤1.09h the final estimate is within
.074 turns of n. This proves separation even with
unrestricted constant rates and unknown friction.
Together with the whole-movie example, this fixes
the order of absolute brightness accuracy for the
pure case with these unknowns.

## Finite checks

Use n=10⁶, 1346269, 102334155, 10¹², 10¹⁸
in order. For each take σ=c/10 at c=4,5,6 and
then b=−1,0,1. Use the exact launch reading
with gain 7/3 and an exact first event. Give the
two normalized reports corresponding to

    D₃=2vh+(3a−1)z−P₃(h,z)−.001b h²,
    D₄=4az−P₄(h,z)+.001b h².

These are possible under the stated normalized
error allowance. With perfect timing and an exact
crossing the required perturbation is at most
(2300h+.001)h²<.05/n² by the event estimates
using 200h³/.99 for phase error. Continuous
errors at these two later instants can be joined
linearly after the first crossing.

Save 45 rows to `tests.csv`

    n,c,b,shift,omit,call,naive

Give R/ĥ−n and R/x−n rounded down in units of
10⁻⁹, then the two rounded counts from the
unrounded estimates. Predict all corrected calls
exact, |shift|<.0025, shift of the same sign as b
for b≠0, and naive=n+10,n+11,n+12 respectively
in increasing order of c.

For the same five counts, at σ=.5 use the
all-time match with n+1 above. Give five rows
in `controls.csv`

    n,rate,early,cap,bits

Give n(s−1) and n²vδ rounded down in units
of 10⁻¹², then 2M·5.3n²δ rounded up in the same
units. Predict rate in (.99999,1.00001), the
actual larger-minus-smaller raw gap at (1)
times n² in (3.124,3.126) and cap in (26,27).
Give the least bits with 2^(−bits)≤.01/n³ to
cover either later clock error in physical units
for the smaller count. Predict 67 at 10⁶ and
above 180 at 10¹⁸.

Use two independent standard Python calculations.
Driver uses Machin's formula, integer roots,
P₃ and P₄ as written and explicit sensor gain.
Checker uses arctangents of 1/2 and 1/3, root
bisection, expansion at ja using F,J and the
crossing terms, gain cancellation and rationalized
adjacent differences. Check the expansion
coefficients, scalar guards, signs and rounding
by rational enclosures. Retain misses and leave
disagreements or inadequate precision open.
Check every row by default, with extra reporting
under `--details`.
