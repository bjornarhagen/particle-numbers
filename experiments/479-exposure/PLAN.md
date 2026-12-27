# 479 · Can one exposure tell us how fast to take the next frames?

We predict a single fixed exposure gives a factor-two
range for the count, with no prior upper limit. Then
[469's three frames](../469-movie/) give the exact count.
We need continuous integration, exact settings and
access to as many digits of the exposure as required.

## The shutter

Keep [457's ring, nonlinear wave and launch](../457-nodes/PLAN.md#what-to-look-for).
Write R=5/2, k=n/R with n≥10⁶, and p=exp(iψ) where
ψ is smooth and periodic. The first four derivatives
of p in distance have magnitude ≤1/4. The initial
field is exp(ikx)p and its velocity is −5/4 times
the field. At any one fixed site x take

    T=.01,   U=kT=n/250,   w(s)=3(1−s)²,
    J(t)=exp(t/2)|u(t,x)|²,    I=∫₀¹ w(s) J(Ts) ds.

Equivalently weight raw brightness by w(t/T)exp(t/2)/T
over [0,T]. We predict

    |U²(I−1/2)−.735|<.0005.                                   (1)

### Why .735?

Put Δ=[ψ(x+t)−ψ(x−t)]/2, z=kt+Δ and
c(t)=−1+17t/32−3(1−exp(−t/2))/4. By [457](../457-nodes/PLAN.md#what-the-camera-sees)

    |J−cos²z−c(t) sin(2z)/k| ≤ 3/k².

Indeed 1+5/16+1+1/16+1/4+81000/k<3 from the
second-order terms and remainder. In s units define

    Q=p(x+Ts) conj p(x−Ts),    g=wQ,   G=c(Ts)g,    v=2U.

Write L(f)=∫₀¹ f(s)exp(ivs) ds. The two leading
contributions to I−1/2 are Re L(g)/2 and Im L(G)/k.
Integrate by parts. At the end g(1)=g′(1)=0, and
at the start g(0)=3, Re g′(0)=−6, G(0)=−3. Thus

    |Re L(g)−6/v²| ≤ (|g″(0)|+|g″(1)|+∫|g‴|)/v³,
    |Im L(G)+3/v|  ≤ (|G′(0)|+|G′(1)|+∫|G″|)/v².

For Q the first three derivatives have bounds
.005, .0001, .000001 by the product rule. For c(Ts)
use 1, .0054, .00002 from order zero through two.
We have ∫w=1, ∫|w′|=3, w″=6. The first numerator
is bounded by

    12+12·.005+3·.0001 + 18·.005+9·.0001+.000001 <12.16.

For the second use

    6+3(.005+.0054) + 6+6·.005+.0001
       +2·.0054(3+.005)+.00002 <12.1.

Hence on the U² scale the main terms are **.75**
from the shutter slope and **−.015** from the initial
inward push after removing damping. The error is
at most

    12.16/(16U)+12.1/(4k)+3T² < .0005.

Ignoring the push and using 250√[.75/(I−1/2)] would
give between 1.009n and 1.011n for every allowed input.

## Read the exposure

For b=1,2,… request I within q=2⁻ᵇ in absolute value.
Let m be that report minus 1/2. Stop when m≥10q. Give

    N=max(2,000,000, ⌈250√[.7355/(.9m)]⌉).

We stop by the first b with 11q≤.7345/U². Then the
true excess lies between .9m and 1.1m. Thus n≤N≤2n
since √[(.7355/.7345)·(1.1/.9)]+10⁻⁶<1.107.
This is [469's required range](../469-movie/PLAN.md#what-to-measure).
At four equally spaced sites take normalized frames
at πR(3−√5)/2 and either side by πR/(8N), each
within .004/N. Use 469's rule to recover n.

The precision assumption matters. At n and 3n
the two exact I values differ by less than .736/U²
using the smaller count's U. Errors up to .368/U²
admit the same midpoint, but no single N works for
both. Thus even for this coarse range the exposure
alone needs accuracy of order n⁻² in the worst case.
The budget includes integration error. Refinement
requires an accurately stored integral or repeated
integrations with improving error. A rounded record
cannot be refined that way. One chronological run
also requires the answer in time to set the later
frames. We assume exact settings and arithmetic,
with no claim of a fixed processing speed.

## Finite checks

For j=11,12,16,17,18,19,20,24,40,60 and σ=−1,1
let n be the nearest integer to 125(2π·2ʲ+σπ/2).
This puts sin(2U) close to either extreme. Use
the pure launch ψ=0. For a shutter a define

    C(a)=U²∫₀¹ a(s)[cos(2Us)/2+c(Ts) sin(2Us)/k] ds.

The true scaled excess differs by at most .0003
for each normalized nonnegative shutter.
For e=−1,0,1 in turn give the reader synthetic
reports with

    m=C(w)/U²+.9eq.

Verify .0003/U²≤.1q at every queried precision,
so the reports fit the actual motion. In `tests.csv`
record 60 rows in the order given

    j,sign,n,e,weighted,b,N

Give C(w) as weighted, rounded down in units of
10⁻⁹. Predict .7348<C(w)<.7352 and b=2j+7 for
e=1, 2j+8 otherwise. Predict N=2,000,000 at j=11
and for larger j the following ratios N/n in e order

    (1.079,1.082),   (1.053,1.056),   (1.007,1.010).

For controls take the flat shutter a=1 and the
mixture a=(1−λ)w+λ with λ=10⁻⁶. Give 20 rows in
the same j,σ order in `controls.csv`

    j,sign,n,flat,mix,flat_sign,mix_sign

Give C(1)/U and C(mixture), rounded down as before.
Classify **before rounding**, allowing the full
.0003 error on each C, with +1 or −1 for a definite
sign and 0 otherwise. Predict .24<σ C(1)/U<.26,
flat sign σ throughout, mixture sign positive through
j=19 and σ thereafter. A flat end retains a term of
size sin(2U)/(4U), large enough to reverse the sign
even with tiny leakage.

Use two independent enclosures. The driver uses
Machin's formula, Taylor series near the quarter
turns, recurrence for exponential moments of sʳ,
sequential refinement and integer square roots.
The checker uses dyadic intervals, arctangents of
1/2 and 1/3, series after subtracting full turns,
a reciprocal exponential, endpoint derivatives of
the polynomials, direct stopping inequalities and
integer bisection. Certify all decisions and floors
including scalar bounds. Check both files by default
with extra reporting under `--details`. Keep any
forecast misses. Leave disagreements or insufficient
precision open.
