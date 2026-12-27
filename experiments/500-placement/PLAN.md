# 500 · Can we use fewer cameras by reading the spacing?

[495](../495-opposite/) uses the heights on
either side of a golden brightness mark. Its
averaging rule cancels all angular frequencies
through L with L+1 equally spaced cameras.
Can we keep the **same two heights per camera**
and dispense with the frequency limit?

Use the [457 wave](../457-nodes/PLAN.md) with
the [495 observation](../495-opposite/PLAN.md#reading-four-heights).
Require positive n≥10⁷ but no upper bound.
Keep R=5/2, k=n/R, a real periodic angle ripple
ψ and the first four physical derivatives of
exp(iψ) bounded in magnitude by 1/4. There is
no symmetry condition. Use

    α=(3−√5)/2,   β=πα,   T=Rβ,   F=exp(−T/2).

At each fixed camera observe raw brightness
with continuous additive errors ≤.1/n². Clock
changes may be independent, continuous and
strictly increasing. Wait for .05, then .15,
then .05. Keep the largest reading between
the last two events. Repeat from waiting for
.15. At the first such maximum l below F
retain l and the preceding maximum h. Only
these two numbers per site reach the reader.

Predict that **two cameras recover the integer**
for all permitted ripples. One suffices when
ψ has frequencies at most two cycles per lap.
With three cycles allowed we predict a pair
of different counts, one Fibonacci, with
identical possible reports at any one fixed
site. Thus the camera counts are sharp for
both tasks with these retained readings.

## Two estimates from two heights

At each site compute

    v(b) = w−w²/2,    w=b/F−1,
    d=v(h)−v(l),      f=v(h)/d−d/2.

Use the first site's spacing d to list all
integers N≥10⁷ with

    |N/R − π/(2d)| ≤ .371.                                   (1)

For a single camera put g=f. For two at least
75 degrees apart by the shorter arc, set

    p=nearest integer to f₁−f₂,    g=(f₁+f₂+p)/2.

Of the candidates from (1) keep those with

    π dist(Nα−g, integers) < .584.                            (2)

Output the unique remaining integer. A
Fibonacci decision can then use the ordinary
list. We use exact arithmetic, including
products with the potentially large N. The
height precision, time spent watching about
.382n returns and integer size all depend on n.
This costs more arithmetic than 495's direct
test of the label.

### Why the spacing matters

Write Δ(t)=[ψ(x+t)−ψ(x−t)]/2 at physical site
x. In [495's proof](../495-opposite/PLAN.md#from-heights-to-a-fraction-of-one-return)
the estimates through (4) are local. They
hold at any one site. For high return j put
ρ=(tⱼ₊₁−tⱼ)/2 where ktᵢ+Δ(tᵢ)=iπ. Then

    ρ,d > 1.57/k,    |d−ρ| < .188/k²,
    |πf−π(nα−j)−Δ(T)| < .35/k.

Since |Δ′|≤.25 the mean value theorem gives
|π/(2ρ)−k|≤.25. Replacing ρ by d adds less
than .188π/(2·1.57²)<.121. Thus n passes
(1). Its interval has length 2R·.371<2.
There is at most one other candidate and
it differs by exactly one. Compute the two
endpoints and round inward. No search over
a growing list of counts is required.

### Why an adjacent count cannot also pass

For a single site use angular coordinate θ
from that site. If ψ has degree at most two,
write its sine terms as a₁ sin θ+a₂ sin(2θ).
The derivative in θ at 0 and π shows
|a₁|+2|a₂|≤R/4=.625. Constant and cosine
terms contribute nothing to Δ(T). Hence

    |Δ(T)| ≤ .625 sin β < .583.

For two sites use 0 and ξ with 5π/12≤ξ≤π.
At each, |Δ(T)|≤T/4<.75. Since 1.5+.7/k<π/2,
p equals j₂−j₁. The phase error of g is
therefore governed by (Δ₁+Δ₂)/2. Compare the
value of ψ at β with that at ξ−β, and at ξ+β
with that at 2π−β. Periodicity and the angular
derivative bound give

    |(Δ₁+Δ₂)/2| ≤ R(|ξ−2β|+|2π−ξ−2β|)/16
                 = R max(π−ξ, π−2β)/8 < .573.

In either case adding .35/k keeps the total
below .584. Adjacent candidates differ modulo
π by β>2·.584, so (2) singles out n. We do
not claim a sharp minimum separation.

## How to hide one extra turn

For the rest of the plan use **k=n/R as a
common scale** for two counts n+s, s=0,1.
Let n be the ith Fibonacci term with i≥45,
m the (i−2)th, and e=nα−m. The [Fibonacci
error formula](../455-onlytime/) gives
|e|<.45/n. Only the lower count is Fibonacci.
Put the single camera at angular zero by
rotation. Choose the two angle errors

    a₀=(β/2+sin(3β)/30)/sin β,    a=a₀+.07/(k sin β),
    ψₛ(θ)=(−1)ˢ [a sin θ−sin(3θ)/30],
    D=(a₀ cos β−cos(3β)/10)/R.

These are allowed ripples. Indeed .627<a₀≤a<.629
and .126<D<.128. Writing c=cos θ, the angular
derivative up to sign is (a+.3)c−.4c³. Its
absolute maximum is below .55 by taking the
critical points and endpoints. The first four
physical derivatives of ψ thus have magnitude
at most .25, .15, .099, .086 respectively.
These bounds give the first three derivatives
of exp(iψ) by the triangle inequality. For
the fourth take the real and imaginary parts
after removing exp(iψ). Their magnitudes are
at most

    .25⁴+4·.25·.099+3·.15²,    .086+6·.25²·.15.

Their Euclidean norm is below .25.

The shifts Δₛ(T)=(−1)ˢ(β/2+.07/k) compensate
for the extra turn modulo the marker. Their
slopes also move the two spacings closer. We
must match **both actual heights**, including
the allowed sensor error.

### Predicting heights with a uniform error bound

Consider the sites 0, π/2, π with r=1,0,−1
respectively. At these sites set

    u=r(−1)ˢ,    A=uβ/2,    C=.07u,    P=uD.

Then Δₛ(T)=A+C/k and |Δₛ′(T)−P|<.02/k.
We also use plain single-site tests at zero
with ψₛ=(−1)ˢ[b₁ sin θ+b₂ sin(2θ)], where
(b₁,b₂) is (.625,0) or (.624,.0005).
These satisfy the same derivative bounds above
by direct sums. For those tests set

    A=(−1)ˢ [b₁ sin β+b₂ sin(2β)],    C=0,
    P=(−1)ˢ [b₁ cos β+2b₂ cos(2β)]/R.

For a return j write

    X=π((n+s)α−j)+A,    q=s/R+P,
    κ=1+5(1−F)/16−(−1+17T/32−3(1−F)/4)/2+1/16,
    Bⱼ=1+X/(2k)+[κ+X²/8+(C−Xq)/2]/k².                       (3)

For j=m−1,m,m+1 with |X|≤3.2 the true peak
Hⱼ satisfies

    k² |Hⱼ/F−Bⱼ| < .0003.                                    (4)

To see this put y=T−tⱼ. Here k>4·10⁸ and the
nearest integer to (n+s)α is m. The speed
bound gives |y|<3.21/k. Taylor expansion at T
with |Δₛ″|≤.25 yields

    |(k+q)y−X−C/k| ≤ (.02·3.21+3.21²/8)/k².

Since |q|≤.65, substitution gives
|y−X/k−(C−Xq)/k²|<4/k³. Hence exp(y/2)
differs from 1+X/(2k)+[(C−Xq)/2+X²/8]/k² by
less than 6/k³. Apply [495's true peak bound (2)](../495-opposite/PLAN.md#the-peak-moves-a-little-from-the-phase-center)
with k+s/R. Use |κ′|≤.43, |κ|≤1.875 and
|exp(y/2)−1|<1.61/k. Replacing the frequency,
peak center and exponential in the correction
term costs less than 8/k³. The remaining error
is at most (1+1.61/k)81005/k³. Together these
give (4).

### Common reports

At zero both counts have X=πe+β/2 for j=m
and that value minus π for j=m+1. For each j,
let B* be the mean of their two Bⱼ values.
Equivalently

    B* = 1+X/(2k)+(κ+X²/8−X/10)/k².

For b=−1,1 define common reported heights

    h=F(B* + .002b/k²) at m,
    l=F(B* − .002b/k²) at m+1.

Here k²|B*−Bⱼ|=|.035+X(.4−2D)/4|<.060.
Thus the required change in a true height is
at most F(.060+.002+.0003)/k², strictly less
than .1/(n+s)². We have h>F>l. Earlier peaks
are above F by 495. Use a constant additive
offset through each reported peak and join the
offsets continuously at low brightness, as in
495. The gates and the selected pair persist.

So an identical pair (h,l) is possible on
two different counts, even with the same high
return index. This rules out any guaranteed
decision from one such pair on this class.
The two launches may have different ripples.
The argument needs the allowed report error.
It does not cover exact observations, moving
cameras or using more of the history.

## Checks before scoring

Use i=45,46,50,60,70 in order. For each i and
b=−1,1 record one row in `controls.csv`,
ten rows in all, with columns

    i,b,n,h,l,spacing,rounded,cost0,cost1

Give the common h,l rounded down in units of
10⁻⁴² for the table only. Give Rπ/(2d)−n as
spacing and the result of rounding Rπ/(2d)
to the nearest integer as rounded. For s=0,1
give the larger of the two bounds

    (n+s)² [|report−F Bⱼ| + .0003 F/k²]

as cost. Give spacing and costs rounded down
in units of 10⁻⁹. Use unrounded readings for
all calculations.

* Predict both costs in (.073,.090). Check
  that both common reports fit the continuous
  wave using (4).
* Predict spacing in (.506,.507) for b=−1
  and (.493,.494) for b=1. Thus rounding alone
  can select either count.

At each i,b take s=0,1 and case a=1,2,3,4
in order. Record 80 rows in `tests.csv`

    i,b,s,a,ntrue,j1,j2,p,first,last,distance,other,answer

* Cases 1 and 2 use the single-site tests
  with (b₁,b₂) as above in the stated order.
  Use h,l from F times (3) at m,m+1 with
  +.002b/k² and −.002b/k² respectively added
  **inside** the factor F. Set j2 and p to zero.
* Cases 3 and 4 use the common pair at zero
  and F times (3) without offsets at π/2
  and π respectively. Take m,m+1 there except
  at π with s=0, where we take m−1,m.

Give the true count, offsets of selected
high returns from m, the alignment p, and
first and last candidates in (1). Give the
left side of (2) for the true and other
candidate rounded down in units of 10⁻⁹,
then the answer.

* Predict admissible peaks h>F>l as specified.
  For the high peak at π/2 with s=0 use
  κ>1.29 and |πke/2|<.29. Predict p=−1
  exactly at a=4 with s=0, otherwise zero.
* Predict candidates n,n+1 in all rows and
  only the true answer passing (2). Predict
  distance in (.581,.583) and other in
  (.616,.620) at a=1,2. At a=3 predict
  (.299,.301) and (.899,.901). At a=4
  predict distance below .001 and other in
  (1.199,1.201).

Use standard Python. The driver uses rational
fixed point, recurrence, direct heights and
Machin's formula. The checker uses binary
intervals, Fibonacci doubling, another π
identity and scaled differences. Independently
check height feasibility by solving the peak
center equations and applying 495's true peak
bounds. Compare every row by default and
give extra reporting with `--details`.
Leave insufficient precision open and retain
failed forecasts.
